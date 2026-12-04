//! Flow-mode end coordinates, duplicate scores and clipping-tag helpers.
use crate::args::{FlowArgs, FlowDupStrategy};
use crate::error::MarkDupError;

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:54
pub const END_INSIGNIFICANT_VALUE: i32 = 0;
// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:63
const DIST_FROM_END: i32 = 10;

/// Borrowed view of the fields of a record the flow helper needs.
/// `alignment_end` must be 0 for unmapped reads (htsjdk getAlignmentEnd).
#[derive(Debug, Clone)]
pub struct FlowRead<'a> {
    pub name: &'a [u8],
    pub reverse: bool,
    pub qc_fail: bool,
    pub unmapped: bool,
    pub paired: bool,
    pub bases: &'a [u8],
    pub quals: &'a [u8],
    pub alignment_start: i32,
    pub alignment_end: i32,
    pub unclipped_start: i32,
    pub unclipped_end: i32,
    /// The `tm` tag: absent, a `Z` string, or some other type. A non-string value is only an
    /// error where Java reads it (`getStringAttribute` throws), see [`FlowRead::tm_value`].
    pub tm: TmTag<'a>,
    /// Resolved flow order (read group FO, else first @RG with FO).
    pub flow_order: Option<&'a [u8]>,
}

/// Raw state of a record's `tm` tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TmTag<'a> {
    Absent,
    String(&'a [u8]),
    /// Present with a type other than `Z` (including `A`).
    NonString,
}

impl<'a> FlowRead<'a> {
    fn name_str(&self) -> String {
        String::from_utf8_lossy(self.name).into_owned()
    }

    /// htsjdk SAMRecord.getStringAttribute("tm"): throws SAMException for a non-string value.
    pub fn tm_value(&self) -> Result<Option<&'a [u8]>, MarkDupError> {
        match self.tm {
            TmTag::Absent => Ok(None),
            TmTag::String(v) => Ok(Some(v)),
            TmTag::NonString => Err(MarkDupError::NonStringClippingTag {
                read: self.name_str(),
            }),
        }
    }
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:447
fn clipping_tag_contains_any(tm: Option<&[u8]>, chars: &[u8]) -> bool {
    match tm {
        None => false,
        Some(v) => chars.iter().any(|c| v.contains(c)),
    }
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:435
pub fn is_adapter_clipped(tm: Option<&[u8]>) -> bool {
    clipping_tag_contains_any(tm, b"A")
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:439
pub fn is_adapter_clipped_with_q(tm: Option<&[u8]>) -> bool {
    clipping_tag_contains_any(tm, b"AQ")
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:443
pub fn is_quality_clipped(tm: Option<&[u8]>) -> bool {
    clipping_tag_contains_any(tm, b"QZ")
}

// Port of picard/src/main/java/picard/sam/markduplicates/util/ReadEndsForMarkDuplicates.java:97
// Errors (NonStringClippingTag) only for mapped unpaired reads, where Java reads `tm`.
pub fn is_single_end_read_known_fragment(r: &FlowRead) -> Result<bool, MarkDupError> {
    Ok(if r.unmapped || r.paired {
        false
    } else if is_adapter_clipped(r.tm_value()?) {
        true
    } else if !r.reverse {
        r.alignment_end != r.unclipped_end
    } else {
        r.alignment_start != r.unclipped_start
    })
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:268
// Divergence: Java throws ArrayIndexOutOfBounds on short qualities; we return MissingQualities.
fn flow_sum_of_base_qualities(r: &FlowRead, threshold: i32) -> Result<i32, MarkDupError> {
    let mut score: i32 = 0;
    let bases = r.bases;
    let n = bases.len() as i64;
    let (start, end, incr): (i64, i64, i64) = if !r.reverse {
        (0, n, 1)
    } else {
        (n - 1, -1, -1)
    };
    let mut last_base: u8 = 0;
    let mut effective_qual: i32 = 0;
    let mut i = start;
    while i != end {
        let base = bases[i as usize];
        if base != last_base {
            // Java bytes are signed.
            effective_qual = *r
                .quals
                .get(i as usize)
                .ok_or_else(|| MarkDupError::MissingQualities { read: r.name_str() })?
                as i8 as i32;
        }
        if effective_qual >= threshold {
            score = score.wrapping_add(effective_qual);
        }
        last_base = base;
        i += incr;
    }
    Ok(score)
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:307
// Divergence: Java throws ArrayIndexOutOfBounds when a loop runs past the array or quals is
// short; we return an error (MissingQualities for quals, Bam for bases).
fn flow_sum_of_base_qualities_near_ends(r: &FlowRead, mut dist: i32) -> Result<i32, MarkDupError> {
    let mut score: i32 = 100;
    let bases = r.bases;
    let len = bases.len() as i64;
    let oob = || {
        MarkDupError::Bam(format!(
            "flow end-quality scan past end of read {}",
            r.name_str()
        ))
    };
    let q = |i: i64| -> Result<i32, MarkDupError> {
        if i < 0 {
            return Err(oob());
        }
        r.quals
            .get(i as usize)
            .map(|&b| b as i8 as i32)
            .ok_or_else(|| MarkDupError::MissingQualities { read: r.name_str() })
    };
    let base_at = |i: i64| -> Result<u8, MarkDupError> {
        if i < 0 {
            return Err(oob());
        }
        bases.get(i as usize).copied().ok_or_else(oob)
    };
    let mut inside_hpol = false;
    if dist as i64 > len {
        dist = len as i32;
    }
    let dist = dist as i64;

    let mut i: i64 = 0;
    while i < dist || inside_hpol {
        let base = base_at(i)?;
        // i == len-1 short-circuits before bases[i+1] is touched.
        inside_hpol = !(i == len - 1 || base != base_at(i + 1)?);
        let qv = q(i)?;
        if qv < score {
            score = qv;
        }
        i += 1;
    }

    let mut i: i64 = len - 1;
    while i > len - 1 - dist || inside_hpol {
        let base = base_at(i)?;
        inside_hpol = !(i == 0 || base != base_at(i - 1)?);
        let qv = q(i)?;
        if qv < score {
            score = qv;
        }
        i -= 1;
    }
    Ok(score)
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:346
pub fn flow_duplicate_score(r: &FlowRead, end: i32, a: &FlowArgs) -> Result<i16, MarkDupError> {
    if end == END_INSIGNIFICANT_VALUE {
        return Ok(-1);
    }
    let mut score: i16 = 0;
    let cap = (i16::MAX / 2) as i32;
    let sum = match a.dup_strategy {
        FlowDupStrategy::FlowQualitySum => {
            flow_sum_of_base_qualities(r, a.effective_quality_threshold)?
        }
        FlowDupStrategy::FlowEndQuality => flow_sum_of_base_qualities_near_ends(r, DIST_FROM_END)?,
    };
    // `score += (short) min(...)`: compound assignment narrows back to short.
    score = score.wrapping_add(sum.min(cap) as i16);
    let penalty: i16 = if r.qc_fail { i16::MIN / 2 } else { 0 };
    score = score.wrapping_add(penalty);
    Ok(score)
}

// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:371
// Divergence: the skip-flows loops spin forever in Java if a base is absent from the flow
// order; we return FlowOrderLoop.
pub fn read_end_coordinate(
    r: &FlowRead,
    start_end: bool,
    certain: bool,
    a: &FlowArgs,
) -> Result<i32, MarkDupError> {
    let unclipped_coor = if start_end {
        r.unclipped_start
    } else {
        r.unclipped_end
    };
    let alignment_coor = if start_end {
        r.alignment_start
    } else {
        r.alignment_end
    };

    if let Some(fo) = r.flow_order {
        if a.use_unpaired_clipped_end {
            return Ok(alignment_coor);
        }

        if certain && a.skip_first_n_flows != 0 {
            let bases = r.bases;
            let n = bases.len();
            if n == 0 {
                return Err(MarkDupError::Bam(format!(
                    "read {} has no bases for flow skipping",
                    r.name_str()
                )));
            }
            let looped = || MarkDupError::FlowOrderLoop { read: r.name_str() };
            if fo.is_empty() {
                return Err(looped());
            }
            let at = |k: usize| {
                if start_end {
                    bases[k]
                } else {
                    bases[n - 1 - k]
                }
            };
            let mut fidx: usize = 0;
            let mut hmer_base = at(0);
            let mut hmers_left: i32 = a.skip_first_n_flows;

            // advance flow order to `hmer_base`, counting down hmers_left
            let advance_to =
                |fidx: &mut usize, hmers_left: &mut i32, base: u8| -> Result<(), MarkDupError> {
                    let mut steps = 0usize;
                    while fo[*fidx] != base {
                        *fidx += 1;
                        if *fidx >= fo.len() {
                            *fidx = 0;
                        }
                        *hmers_left = hmers_left.wrapping_sub(1);
                        steps += 1;
                        if steps > fo.len() {
                            return Err(looped());
                        }
                    }
                    Ok(())
                };
            advance_to(&mut fidx, &mut hmers_left, hmer_base)?;

            let mut hmer_size: usize = 1;
            while hmer_size < n {
                if at(hmer_size) != hmer_base {
                    hmers_left -= 1;
                    if hmers_left <= 0 {
                        break;
                    } else {
                        hmer_base = at(hmer_size);
                        fidx += 1;
                        if fidx >= fo.len() {
                            fidx = 0;
                        }
                        advance_to(&mut fidx, &mut hmers_left, hmer_base)?;
                        if hmers_left <= 0 {
                            break;
                        }
                    }
                }
                hmer_size += 1;
            }
            let hs = hmer_size as i32;
            let coor = unclipped_coor.wrapping_add(if start_end { hs } else { hs.wrapping_neg() });
            // Dead code in Java (use_unpaired_clipped_end already returned above); kept faithful.
            return Ok(if a.use_unpaired_clipped_end {
                if start_end {
                    coor.max(alignment_coor)
                } else {
                    coor.min(alignment_coor)
                }
            } else {
                coor
            });
        }

        // First read of `tm` (getStringAttribute): a non-string value throws here in Java.
        let tm = r.tm_value()?;
        let known_end = if a.q_is_known_end {
            is_adapter_clipped(tm)
        } else {
            is_adapter_clipped_with_q(tm)
        };
        if known_end {
            return Ok(unclipped_coor);
        }

        if !certain && is_quality_clipped(tm) {
            return Ok(END_INSIGNIFICANT_VALUE);
        }
    }
    Ok(unclipped_coor)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read<'a>(bases: &'a [u8], quals: &'a [u8]) -> FlowRead<'a> {
        FlowRead {
            name: b"r1",
            reverse: false,
            qc_fail: false,
            unmapped: false,
            paired: false,
            bases,
            quals,
            alignment_start: 100,
            alignment_end: 149,
            unclipped_start: 95,
            unclipped_end: 154,
            tm: TmTag::Absent,
            flow_order: Some(b"TGCA"),
        }
    }

    fn wgse() -> FlowArgs {
        FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            ..Default::default()
        }
    }

    #[test]
    fn forward_read_wgse_args_uses_alignment_start_and_end() {
        let r = read(b"ACGT", b"IIII");
        assert_eq!(read_end_coordinate(&r, true, true, &wgse()).unwrap(), 100);
        assert_eq!(read_end_coordinate(&r, false, false, &wgse()).unwrap(), 149);
    }

    #[test]
    fn reverse_read_wgse_args_uses_alignment_end_then_start() {
        let mut r = read(b"ACGT", b"IIII");
        r.reverse = true;
        // caller passes start_end=false for read1 of a reverse read, then true
        assert_eq!(read_end_coordinate(&r, false, true, &wgse()).unwrap(), 149);
        assert_eq!(read_end_coordinate(&r, true, false, &wgse()).unwrap(), 100);
    }

    #[test]
    fn no_flow_order_falls_back_to_unclipped() {
        let mut r = read(b"ACGT", b"IIII");
        r.flow_order = None;
        r.tm = TmTag::String(b"Z");
        assert_eq!(read_end_coordinate(&r, true, true, &wgse()).unwrap(), 95);
        assert_eq!(read_end_coordinate(&r, false, false, &wgse()).unwrap(), 154);
    }

    #[test]
    fn known_end_via_tm_a_or_q() {
        let a = FlowArgs::default();
        let mut r = read(b"ACGT", b"IIII");
        r.tm = TmTag::String(b"A");
        assert_eq!(read_end_coordinate(&r, false, false, &a).unwrap(), 154);
        r.tm = TmTag::String(b"Q");
        assert_eq!(read_end_coordinate(&r, false, false, &a).unwrap(), 154);
    }

    #[test]
    fn quality_clipped_end_is_insignificant() {
        let a = FlowArgs::default();
        let mut r = read(b"ACGT", b"IIII");
        r.tm = TmTag::String(b"Z");
        assert_eq!(
            read_end_coordinate(&r, false, false, &a).unwrap(),
            END_INSIGNIFICANT_VALUE
        );
        // certain: falls through to unclipped
        assert_eq!(read_end_coordinate(&r, false, true, &a).unwrap(), 154);
    }

    #[test]
    fn q_is_known_end_switches_to_a_only() {
        let a = FlowArgs {
            q_is_known_end: true,
            ..Default::default()
        };
        let mut r = read(b"ACGT", b"IIII");
        r.tm = TmTag::String(b"Q");
        // Q alone is not a known end now; Q counts as quality clipped.
        assert_eq!(
            read_end_coordinate(&r, false, false, &a).unwrap(),
            END_INSIGNIFICANT_VALUE
        );
        r.tm = TmTag::String(b"A");
        assert_eq!(read_end_coordinate(&r, false, false, &a).unwrap(), 154);
    }

    #[test]
    fn skip_first_two_flows() {
        let a = FlowArgs {
            skip_first_n_flows: 2,
            ..Default::default()
        };
        let r = read(b"TTGCCA", b"IIIIII");
        assert_eq!(read_end_coordinate(&r, true, true, &a).unwrap(), 95 + 3);
    }

    #[test]
    fn skip_flows_base_not_in_flow_order_errors() {
        let a = FlowArgs {
            skip_first_n_flows: 2,
            ..Default::default()
        };
        let r = read(b"NNGC", b"IIII");
        assert!(matches!(
            read_end_coordinate(&r, true, true, &a),
            Err(MarkDupError::FlowOrderLoop { .. })
        ));
    }

    #[test]
    fn quality_sum_uses_homopolymer_start_quality() {
        let r = read(b"AAAC", &[30, 10, 10, 20]);
        assert_eq!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()).unwrap(),
            110
        );
    }

    #[test]
    fn reverse_strand_sums_from_end() {
        let mut r = read(b"AAAC", &[30, 10, 10, 20]);
        r.reverse = true;
        // C(20), then A hmer starts at index 2 (qual 10) -> 10,10,10; only >= 15 counts
        assert_eq!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()).unwrap(),
            20
        );
    }

    #[test]
    fn threshold_boundary() {
        let r = read(b"A", &[14]);
        assert_eq!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()).unwrap(),
            0
        );
        let r = read(b"A", &[15]);
        assert_eq!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()).unwrap(),
            15
        );
    }

    #[test]
    fn qc_fail_adds_min_short_half() {
        let mut r = read(b"AAAAAAAAAA", &[10; 10]);
        r.qc_fail = true;
        let a = FlowArgs {
            effective_quality_threshold: 0,
            ..Default::default()
        };
        // 10 bases * 10 = 100
        assert_eq!(flow_duplicate_score(&r, 5, &a).unwrap(), 100 - 16384);
    }

    #[test]
    fn insignificant_end_scores_minus_one() {
        let r = read(b"A", &[30]);
        assert_eq!(
            flow_duplicate_score(&r, END_INSIGNIFICANT_VALUE, &FlowArgs::default()).unwrap(),
            -1
        );
    }

    #[test]
    fn score_capped_at_short_max_half() {
        // 2000 alternating bases of quality 20 -> 40,000
        let b: Vec<u8> = (0..2000)
            .map(|i| if i % 2 == 0 { b'A' } else { b'C' })
            .collect();
        let q = vec![20u8; 2000];
        let r = read(&b, &q);
        assert_eq!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()).unwrap(),
            16383
        );
    }

    #[test]
    fn missing_qualities_is_error() {
        let r = read(b"ACGT", b"");
        assert!(matches!(
            flow_duplicate_score(&r, 5, &FlowArgs::default()),
            Err(MarkDupError::MissingQualities { .. })
        ));
        let a = FlowArgs {
            dup_strategy: FlowDupStrategy::FlowEndQuality,
            ..Default::default()
        };
        assert!(matches!(
            flow_duplicate_score(&r, 5, &a),
            Err(MarkDupError::MissingQualities { .. })
        ));
    }

    #[test]
    fn end_quality_strategy_min_near_ends() {
        let a = FlowArgs {
            dup_strategy: FlowDupStrategy::FlowEndQuality,
            ..Default::default()
        };
        // 4 bases, dist clamped to 4; min qual 7
        let r = read(b"ACGT", &[30, 7, 20, 40]);
        assert_eq!(flow_duplicate_score(&r, 5, &a).unwrap(), 7);
    }

    #[test]
    fn end_quality_hpol_runs_past_end_errors() {
        let a = FlowArgs {
            dup_strategy: FlowDupStrategy::FlowEndQuality,
            ..Default::default()
        };
        // all-same bases: first loop stops at i == len-1 (insideHpol false) so fine
        let r = read(b"AAAA", &[30, 30, 30, 30]);
        assert_eq!(flow_duplicate_score(&r, 5, &a).unwrap(), 30);
    }

    #[test]
    fn known_fragment_rules() {
        let mut r = read(b"ACGT", b"IIII");
        r.unmapped = true;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
        r.unmapped = false;
        r.paired = true;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
        r.paired = false;
        r.tm = TmTag::String(b"A");
        assert!(is_single_end_read_known_fragment(&r).unwrap());
        r.tm = TmTag::Absent;
        assert!(is_single_end_read_known_fragment(&r).unwrap()); // forward, trailing clip (149 != 154)
        r.alignment_end = 154;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
        r.reverse = true;
        assert!(is_single_end_read_known_fragment(&r).unwrap()); // leading clip (100 != 95)
        r.alignment_start = 95;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
    }

    #[test]
    fn non_string_tm_errors_only_where_java_reads_it() {
        let mut r = read(b"ACGT", b"IIII");
        r.tm = TmTag::NonString;
        // CLIPPED_END returns before tm is read
        assert_eq!(read_end_coordinate(&r, true, true, &wgse()).unwrap(), 100);
        // skip-flows branch (certain) returns before tm is read
        let skip = FlowArgs {
            skip_first_n_flows: 2,
            ..Default::default()
        };
        assert!(read_end_coordinate(&r, true, true, &skip).is_ok());
        // ... but the uncertain end with skip-flows reads tm
        assert!(matches!(
            read_end_coordinate(&r, false, false, &skip),
            Err(MarkDupError::NonStringClippingTag { .. })
        ));
        // no flow order: tm never read
        let mut nofo = r.clone();
        nofo.flow_order = None;
        assert_eq!(
            read_end_coordinate(&nofo, true, true, &FlowArgs::default()).unwrap(),
            95
        );
        // default args with a flow order: tm read
        assert!(matches!(
            read_end_coordinate(&r, true, true, &FlowArgs::default()),
            Err(MarkDupError::NonStringClippingTag { .. })
        ));
        // known fragment: unmapped / paired short-circuit before tm
        r.unmapped = true;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
        r.unmapped = false;
        r.paired = true;
        assert!(!is_single_end_read_known_fragment(&r).unwrap());
        r.paired = false;
        assert!(matches!(
            is_single_end_read_known_fragment(&r),
            Err(MarkDupError::NonStringClippingTag { .. })
        ));
    }

    #[test]
    fn end_uncertainty_without_use_end_is_rejected() {
        let a = FlowArgs {
            unpaired_end_uncertainty: 1,
            ..Default::default()
        };
        assert!(matches!(
            a.validate(),
            Err(MarkDupError::InvalidFlowArgs(_))
        ));
        let ok = FlowArgs {
            unpaired_end_uncertainty: 1,
            use_end_in_unpaired_reads: true,
            ..Default::default()
        };
        assert!(ok.validate().is_ok());
    }
}
