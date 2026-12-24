// rgatk: this file is new. `Record::md_and_nm` is a port of
// htsjdk 5.0.0 src/main/java/htsjdk/samtools/cram/structure/CRAMRecordReadFeatures.java:535-868
// (`restoreBasesAndTags`, the MD/NM part) with src/main/java/htsjdk/samtools/util/SequenceUtil.java
// (`basesEqual`, `bamReadBaseLookup`); htsjdk is MIT-licensed, Copyright (c) 2009 The Broad
// Institute and others. Changes: translated to Rust, bases and CIGAR left to noodles.

use super::{Feature, Record, ReferenceSequence};

/// The reference bases a slice's reads are decoded against: htsjdk's `CRAMReferenceRegion`, which
/// ends where the slice (or, in a multi-reference slice, the read) ends.
struct Region<'c> {
    bases: &'c [u8],
    /// The 0-based contig position of `bases[0]`.
    start: usize,
    /// The 0-based contig position after the region's last base.
    end: usize,
}

impl Region<'_> {
    /// The base at a 0-based contig position, or `N` outside the region (`getByteOrDefault`).
    fn at(&self, position: usize) -> u8 {
        if position < self.end {
            position
                .checked_sub(self.start)
                .and_then(|i| self.bases.get(i))
                .copied()
                .unwrap_or(b'N')
        } else {
            b'N'
        }
    }
}

/// The MD string and NM count being built.
struct MdNm {
    md: String,
    run: usize,
    nm: usize,
    /// Within the region: past its end nothing is counted any more.
    active: bool,
}

impl MdNm {
    fn flush(&mut self) {
        self.md.push_str(&self.run.to_string());
        self.run = 0;
    }

    fn mismatch(&mut self, reference_base: u8) {
        self.flush();
        self.md.push(char::from(reference_base));
        self.nm += 1;
    }

    fn compare(&mut self, read_base: u8, reference_base: u8) {
        if bases_equal(read_base, reference_base) {
            self.run += 1;
        } else {
            self.mismatch(reference_base);
        }
    }
}

impl Record<'_> {
    /// The `MD` and `NM` values htsjdk 5 gives this record when it stores none: None for an
    /// unmapped record, one without bases (`SEQ *`), and one decoded without a reference.
    pub fn md_and_nm(&self) -> Option<(String, usize)> {
        if self.bam_flags.is_unmapped()
            || self.cram_flags.sequence_is_missing()
            || self.read_length == 0
        {
            return None;
        }

        let alignment_start = usize::from(self.alignment_start?) - 1;

        let region = match self.reference_sequence? {
            ReferenceSequence::Embedded {
                reference_start,
                sequence,
            } => {
                let start = usize::from(reference_start) - 1;
                Region {
                    bases: sequence,
                    start,
                    end: start + sequence.len(),
                }
            }
            ReferenceSequence::External { sequence } => Region {
                bases: sequence,
                start: 0,
                end: self
                    .reference_region_end
                    .unwrap_or(sequence.len())
                    .min(sequence.len()),
            },
        };

        let mut out = MdNm {
            md: String::new(),
            run: 0,
            nm: 0,
            active: true,
        };
        // 0-based, in the read and on the contig.
        let mut read_position = 0;
        let mut position = alignment_start;

        for feature in self.features {
            let feature_position = usize::from(feature.position()) - 1;

            while read_position < feature_position {
                if position >= region.end {
                    // As htsjdk: the run is dropped here, not written.
                    out.active = false;
                }
                if out.active {
                    let base = region.at(position);
                    out.compare(normalize(base), base);
                }
                read_position += 1;
                position += 1;
            }

            if out.active && position >= region.end {
                out.flush();
                out.active = false;
            }

            match feature {
                Feature::Substitution { .. } => {
                    if out.active {
                        out.mismatch(region.at(position));
                    }
                    read_position += 1;
                    position += 1;
                }
                Feature::ReadBase { base, .. } => {
                    if out.active {
                        out.compare(normalize(*base), region.at(position));
                    }
                    read_position += 1;
                    position += 1;
                }
                Feature::Bases { bases, .. } => {
                    if out.active {
                        for (i, base) in bases.iter().enumerate() {
                            out.compare(normalize(*base), region.at(position + i));
                        }
                    }
                    read_position += bases.len();
                    position += bases.len();
                }
                Feature::Insertion { bases, .. } => {
                    if out.active {
                        out.nm += bases.len();
                    }
                    read_position += bases.len();
                }
                Feature::InsertBase { .. } => {
                    if out.active {
                        out.nm += 1;
                    }
                    read_position += 1;
                }
                Feature::SoftClip { bases, .. } => read_position += bases.len(),
                Feature::Deletion { len, .. } => {
                    if out.active {
                        out.flush();
                        out.md.push('^');
                        for i in 0..*len {
                            out.md.push(char::from(region.at(position + i)));
                        }
                        out.nm += len;
                    }
                    position += len;
                }
                Feature::ReferenceSkip { len, .. } => position += len,
                Feature::HardClip { .. }
                | Feature::Padding { .. }
                | Feature::Scores { .. }
                | Feature::QualityScore { .. } => {}
            }
        }

        while read_position < self.read_length && out.active {
            if position >= region.end {
                out.flush();
                out.active = false;
            } else {
                let base = region.at(position);
                out.compare(normalize(base), base);
            }
            read_position += 1;
            position += 1;
        }

        if out.active {
            out.flush();
        }

        Some((out.md, out.nm))
    }
}

/// `SequenceUtil.bamReadBaseLookup`: a base BAM can hold, upper-cased, or `N`.
fn normalize(base: u8) -> u8 {
    match (base & 0x7f).to_ascii_uppercase() {
        b @ (b'=' | b'A' | b'B' | b'C' | b'D' | b'G' | b'H' | b'K' | b'M' | b'N' | b'R' | b'S'
        | b'T' | b'V' | b'W' | b'Y') => b,
        _ => b'N',
    }
}

/// `SequenceUtil.bases`: the set of bases an IUPAC code stands for (0: not a code).
fn mask(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'M' => 3,
        b'R' => 5,
        b'W' => 9,
        b'S' => 6,
        b'Y' => 10,
        b'K' => 12,
        b'V' => 7,
        b'H' => 11,
        b'D' => 13,
        b'B' => 14,
        b'N' | b'.' => 15,
        _ => 0,
    }
}

/// `SequenceUtil.basesEqual`.
fn bases_equal(a: u8, b: u8) -> bool {
    a < 127 && b < 127 && mask(a) == mask(b)
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use noodles_core::Position;
    use noodles_sam::alignment::record::Flags as BamFlags;

    use super::*;
    use crate::record::Flags;

    const REFERENCE: &[u8] = b"ACGTNACGTACGTACG";

    fn md_nm(
        start: usize,
        read_length: usize,
        features: &[Feature<'_>],
        region_end: usize,
    ) -> Option<(String, usize)> {
        Record {
            bam_flags: BamFlags::empty(),
            reference_sequence: Some(ReferenceSequence::External {
                sequence: REFERENCE,
            }),
            reference_region_end: Some(region_end),
            alignment_start: Position::new(start),
            read_length,
            features,
            ..Default::default()
        }
        .md_and_nm()
    }

    fn at(position: usize) -> Position {
        Position::new(position).unwrap()
    }

    fn some(md: &str, nm: usize) -> Option<(String, usize)> {
        Some((md.into(), nm))
    }

    #[test]
    fn matches_mismatches_and_indels() {
        // N against N is a match.
        assert_eq!(md_nm(1, 8, &[], 16), some("8", 0));

        let substitution = Feature::Substitution {
            position: at(3),
            code: 0,
        };
        assert_eq!(md_nm(1, 8, &[substitution], 16), some("2G5", 1));

        // 2S2M2I2M3D2M: the clip counts nowhere, the insertion only in NM.
        let features = [
            Feature::SoftClip {
                position: at(1),
                bases: Cow::from(b"TT"),
            },
            Feature::Insertion {
                position: at(5),
                bases: Cow::from(b"GG"),
            },
            Feature::Deletion {
                position: at(9),
                len: 3,
            },
        ];
        assert_eq!(md_nm(1, 10, &features, 16), some("4^NAC2", 5));
    }

    #[test]
    fn stored_bases_are_compared() {
        let features = [
            Feature::ReadBase {
                position: at(1),
                base: b'A',
                quality_score: 30,
            },
            Feature::Bases {
                position: at(2),
                bases: Cow::from(b"CT"),
            },
        ];
        assert_eq!(md_nm(1, 4, &features, 16), some("2G1", 1));
    }

    #[test]
    fn nothing_is_counted_past_the_end_of_the_region() {
        assert_eq!(md_nm(15, 4, &[], 16), some("2", 0));

        // htsjdk does not count an insertion after the region's last base.
        let insertion = [Feature::InsertBase {
            position: at(5),
            base: b'T',
        }];
        assert_eq!(md_nm(1, 5, &insertion, 4), some("4", 0));
        assert_eq!(md_nm(1, 5, &insertion, 5), some("4", 1));
    }

    #[test]
    fn embedded_reference() {
        let record = Record {
            bam_flags: BamFlags::empty(),
            reference_sequence: Some(ReferenceSequence::Embedded {
                reference_start: at(101),
                sequence: b"ACGT",
            }),
            alignment_start: Position::new(102),
            read_length: 3,
            ..Default::default()
        };
        assert_eq!(record.md_and_nm(), some("3", 0));
    }

    #[test]
    fn no_values_without_mapping_bases_or_reference() {
        let record = Record {
            bam_flags: BamFlags::empty(),
            alignment_start: Position::new(1),
            read_length: 4,
            ..Default::default()
        };
        assert_eq!(record.md_and_nm(), None);

        let reference_sequence = Some(ReferenceSequence::External {
            sequence: REFERENCE,
        });
        let unmapped = Record {
            bam_flags: BamFlags::UNMAPPED,
            reference_sequence,
            ..record.clone()
        };
        assert_eq!(unmapped.md_and_nm(), None);

        let no_bases = Record {
            cram_flags: Flags::SEQUENCE_IS_MISSING,
            reference_sequence,
            ..record
        };
        assert_eq!(no_bases.md_and_nm(), None);
    }
}
