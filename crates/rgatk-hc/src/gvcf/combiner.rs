// Ported from GATK 4.6.2.0 GVCFBlockCombiner.java, GVCFBlock.java, HomRefBlock.java, GVCFWriter.java
// and GATKVariantContextUtils.java (calculateGQFromPLs) (Copyright Broad Institute, Inc.; Apache
// License 2.0, see LICENSE-APACHE-2.0 and NOTICE), with htsjdk 4.2.0 Genotype.java
// (determineType), Locatable.java (withinDistanceOf) and CoordMath.java (overlaps) (Copyright The
// Broad Institute; MIT License). Changes: translated to Rust by rgatk contributors, 2026; a
// block's DP values are kept as a histogram instead of a list (the same median and minimum).
//! GATK's GVCF block combiner: reference sites (and reference-like records) are merged into
//! `<NON_REF>` blocks by GQ band; every other record is passed through.

use std::collections::BTreeMap;

use rgatk_java::jmath;

use super::bands::MAX_GENOTYPE_QUAL;
use super::{GvcfItem, RefSite};
use crate::error::HcError;
use crate::gatk_math::commons_median_select;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// `Allele.NON_REF_STRING`.
const NON_REF: &[u8] = b"<NON_REF>";

fn err(msg: impl Into<String>) -> HcError {
    HcError::Gvcf(msg.into())
}

/// `GATKVariantContextUtils.calculateGQFromPLs`: the second-smallest PL minus the smallest.
pub(crate) fn gq_from_pls(pl: &[i32]) -> Result<i32, HcError> {
    if pl.len() < 2 {
        return Err(err(
            "Array of PL values must contain at least two elements.",
        ));
    }
    let (mut first, mut second) = (pl[0], pl[1]);
    if first > second {
        second = first;
        first = pl[1];
    }
    for &candidate in &pl[2..] {
        if candidate >= second {
            continue;
        }
        if candidate <= first {
            second = first;
            first = candidate;
        } else {
            second = candidate;
        }
    }
    Ok(second - first)
}

/// Dense counts below this DP; larger DPs go to a map.
const DENSE_DP: usize = 1 << 16;

/// The DP values of a block (`GVCFBlock.DPs`, each `max(DP, 0)`) as counts per value: the same
/// minimum and Commons Math median as the list, in memory bounded by the distinct values.
#[derive(Default)]
struct DpHistogram {
    dense: Vec<u64>,
    /// `dense[..used]` may be non-zero.
    used: usize,
    sparse: BTreeMap<i32, u64>,
    n: u64,
}

impl DpHistogram {
    fn clear(&mut self) {
        self.dense[..self.used].fill(0);
        self.used = 0;
        self.sparse.clear();
        self.n = 0;
    }

    fn add(&mut self, dp: i32) {
        let dp = dp.max(0);
        let i = dp as usize;
        if i < DENSE_DP {
            if i >= self.dense.len() {
                self.dense
                    .resize((i + 1).next_power_of_two().min(DENSE_DP), 0);
            }
            self.dense[i] += 1;
            self.used = self.used.max(i + 1);
        } else {
            *self.sparse.entry(dp).or_insert(0) += 1;
        }
        self.n += 1;
    }

    fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// The value of 0-based rank `k` in ascending order (`k < n`).
    fn kth(&self, k: u64) -> i32 {
        let mut seen = 0u64;
        for (v, &c) in self.dense[..self.used].iter().enumerate() {
            seen += c;
            if k < seen {
                return v as i32;
            }
        }
        for (&v, &c) in &self.sparse {
            seen += c;
            if k < seen {
                return v;
            }
        }
        unreachable!("rank {k} of {} DP values", self.n)
    }

    /// `Collections.min(DPs)`.
    fn min(&self) -> i32 {
        self.kth(0)
    }

    /// `GVCFBlock.getMedianDP`: `(int) Math.round(MathUtils.median(DPs))`.
    fn median(&self) -> i32 {
        let m = commons_median_select(self.n, |k| f64::from(self.kth(k)));
        jmath::round(m) as i32
    }
}

/// The record a block starts from (`GVCFBlock.startingVC`), which its output copies.
enum Start {
    /// A reference-confidence site: `[ref_base, <NON_REF>]`, no QUAL, no filters.
    Site { ref_base: u8 },
    /// A record that passed the reference-site test: its alleles, QUAL and filters.
    Record {
        alleles: Vec<Allele>,
        qual: Option<f64>,
        filters: Option<Vec<String>>,
    },
}

/// `HomRefBlock` (its DP values and min-PLs live in the combiner, reused across blocks).
struct Block {
    contig: usize,
    start: i32,
    end: i32,
    first: Start,
    min_gq_bound: i32,
    max_gq_bound: i32,
    ploidy: usize,
    /// `minGQ`: the GQ of the min-PLs, else of the genotypes; -1 when none had one.
    min_gq: i32,
}

/// The parts of a genotype the combiner reads, for a site or a record.
struct SiteGenotype<'a> {
    ploidy: usize,
    pl: Option<&'a [i32]>,
    /// `Genotype.getGQ()`: -1 when missing.
    gq: i32,
    /// `None` when missing (`hasDP()` false).
    dp: Option<i32>,
}

/// One item as the combiner sees it: its span, the END the block takes from it, and its
/// genotype.
struct SiteView<'a> {
    contig: usize,
    start: i32,
    /// `vc.getEnd()`.
    end: i32,
    /// `vc.getAttributeAsInt(END, vc.getStart())`.
    block_end: i32,
    g: SiteGenotype<'a>,
}

/// GATK's `GVCFBlockCombiner` (as driven by `GVCFWriter`): [`submit`] takes the items in output
/// order and appends the records to write, [`finish`] flushes the open block.
///
/// - A block is broken by a gap or contig change (`GVCFBlock.isContiguous`: the item must overlap
///   `[blockStart - 1, blockEnd + 1]` on the same contig), by a GQ band change (the band of
///   `min(GQ, 99)`; a missing GQ never merges and opens the band of 0), by a ploidy or PL-length
///   change, and by every variant record.
/// - A variant record sets the deletion marker to its end: later reference items on its contig
///   that end at or before it are dropped; the first one that does not resets it.
/// - A block's GQ is the GQ of its element-wise minimum PLs (`HomRefBlock`), which can fall below
///   its band; its DP is the Commons Math median of the DPs rounded half up, `MIN_DP` their
///   minimum. With `--floor-blocks` the GQ is the band's lower bound and there is no PL or
///   `MIN_DP`.
/// - Block records keep the first item's REF (which may span several bases), QUAL and filters,
///   with `end` = INFO `END` and no other INFO.
///
/// [`submit`]: GvcfBlockCombiner::submit
/// [`finish`]: GvcfBlockCombiner::finish
pub struct GvcfBlockCombiner {
    partitions: Vec<(i32, i32)>,
    floor_blocks: bool,
    next_available_start: i32,
    contig_of_next_available_start: Option<usize>,
    block: Option<Block>,
    /// The open block's min-PLs (`None` until a genotype with PLs is seen).
    min_pls: Option<Vec<i32>>,
    /// The open block's DP values.
    dps: DpHistogram,
}

impl GvcfBlockCombiner {
    /// A combiner over `partitions` (from [`super::parse_partitions`]), with `--floor-blocks`
    /// when `floor_blocks`.
    pub fn new(partitions: Vec<(i32, i32)>, floor_blocks: bool) -> GvcfBlockCombiner {
        GvcfBlockCombiner {
            partitions,
            floor_blocks,
            next_available_start: -1,
            contig_of_next_available_start: None,
            block: None,
            min_pls: None,
            dps: DpHistogram::default(),
        }
    }

    /// `GVCFBlockCombiner.submit` for one item; the records it finalises are appended to `out`.
    /// Errors are GATK's: a record without a genotype, a reference item overlapping the open
    /// block's end (`HomRefBlock.add`), PLs of fewer than two values.
    pub fn submit(&mut self, item: GvcfItem, out: &mut Vec<VariantContext>) -> Result<(), HcError> {
        match item {
            GvcfItem::Site(s) => self.submit_site(&s, out),
            GvcfItem::Record(vc) => self.submit_record(*vc, out),
        }
    }

    /// `signalEndOfInput`: writes the open block.
    pub fn finish(&mut self, out: &mut Vec<VariantContext>) {
        self.emit_block(out);
    }

    fn submit_site(&mut self, s: &RefSite, out: &mut Vec<VariantContext>) -> Result<(), HcError> {
        let view = SiteView {
            contig: s.contig,
            start: s.pos,
            end: s.pos,
            block_end: s.pos,
            g: SiteGenotype {
                ploidy: usize::from(s.ploidy),
                pl: Some(s.pl.as_slice()),
                gq: s.gq,
                dp: (s.dp != -1).then_some(s.dp),
            },
        };
        // Allele.create(refBase, true) of the reference-confidence record.
        if !matches!(
            s.ref_base.to_ascii_uppercase(),
            b'A' | b'C' | b'G' | b'T' | b'N'
        ) {
            return Err(HcError::Variant(format!(
                "Illegal base [{}] seen in the allele",
                s.ref_base.to_ascii_uppercase() as char
            )));
        }
        self.break_if_not_contiguous(&view, out);
        // [ref, <NON_REF>] with a hom-ref genotype: always a reference site (ploidy >= 1).
        self.add_hom_ref_site(
            &view,
            || Start::Site {
                ref_base: s.ref_base,
            },
            out,
        )
    }

    fn submit_record(
        &mut self,
        vc: VariantContext,
        out: &mut Vec<VariantContext>,
    ) -> Result<(), HcError> {
        let Some(g) = vc.genotype.as_ref() else {
            return Err(err("GVCF assumes that the VariantContext has genotypes"));
        };
        let block_end = match vc.info.get("END") {
            Some(InfoValue::Int(e)) => *e,
            Some(InfoValue::Str(e)) => e
                .trim()
                .parse()
                .map_err(|_| err(format!("the END attribute {e:?} is not an integer")))?,
            _ => vc.start,
        };
        let view = SiteView {
            contig: vc.contig,
            start: vc.start,
            end: vc.end,
            block_end,
            g: SiteGenotype {
                ploidy: g.alleles.len(),
                pl: g.pl.as_deref().filter(|p| !p.is_empty()),
                gq: g.gq.unwrap_or(-1),
                dp: g.dp.filter(|&d| d != -1),
            },
        };
        self.break_if_not_contiguous(&view, out);
        if is_ref_site(&vc, g) {
            let alleles = &vc.alleles;
            return self.add_hom_ref_site(
                &view,
                || Start::Record {
                    alleles: alleles.clone(),
                    qual: vc.qual,
                    filters: vc.filters.clone(),
                },
                out,
            );
        }
        // A variant: flush the block and emit the record.
        self.emit_block(out);
        self.next_available_start = vc.end;
        self.contig_of_next_available_start = Some(vc.contig);
        out.push(vc);
        Ok(())
    }

    /// `if (currentBlock != null && !currentBlock.isContiguous(vc)) emitCurrentBlock()`.
    fn break_if_not_contiguous(&mut self, v: &SiteView<'_>, out: &mut Vec<VariantContext>) {
        if let Some(b) = &self.block {
            // vc.withinDistanceOf(block, 1): same contig and CoordMath.overlaps(vc.start,
            // vc.end, block.start - 1, block.end + 1).
            let contiguous = v.contig == b.contig
                && overlaps(
                    i64::from(v.start),
                    i64::from(v.end),
                    i64::from(b.start) - 1,
                    i64::from(b.end) + 1,
                );
            if !contiguous {
                self.emit_block(out);
            }
        }
    }

    /// `addHomRefSite`.
    fn add_hom_ref_site(
        &mut self,
        v: &SiteView<'_>,
        first: impl FnOnce() -> Start,
        out: &mut Vec<VariantContext>,
    ) -> Result<(), HcError> {
        if self.next_available_start != -1 {
            if v.start <= self.next_available_start
                && Some(v.contig) == self.contig_of_next_available_start
                && v.end <= self.next_available_start
            {
                return Ok(());
            }
            self.next_available_start = -1;
            self.contig_of_next_available_start = None;
        }
        if self.can_merge(&v.g) {
            self.add_to_block(v)
        } else {
            self.emit_block(out);
            self.new_block(v, first())
        }
    }

    /// `genotypeCanBeMergedInCurrentBlock`.
    fn can_merge(&self, g: &SiteGenotype<'_>) -> bool {
        let Some(b) = &self.block else {
            return false;
        };
        let gq = g.gq.min(MAX_GENOTYPE_QUAL);
        gq >= b.min_gq_bound
            && gq < b.max_gq_bound
            && b.ploidy == g.ploidy
            && match (&self.min_pls, g.pl) {
                (Some(m), Some(p)) => m.len() == p.len(),
                _ => true,
            }
    }

    /// `createNewBlock` and the `HomRefBlock` constructor.
    fn new_block(&mut self, v: &SiteView<'_>, first: Start) -> Result<(), HcError> {
        let g = &v.g;
        let gq = if g.gq != -1 {
            g.gq.min(MAX_GENOTYPE_QUAL)
        } else {
            0
        };
        let Some(&(lo, hi)) = self
            .partitions
            .iter()
            .find(|&&(lo, hi)| lo <= gq && gq < hi)
        else {
            return Err(err(format!("GQ {gq} didn't fit into any partition")));
        };
        self.dps.clear();
        if let Some(dp) = g.dp {
            self.dps.add(dp);
        }
        let min_gq = match g.pl {
            Some(pl) => {
                let buf = self.min_pls.get_or_insert_with(Vec::new);
                buf.clear();
                buf.extend_from_slice(pl);
                gq_from_pls(pl)?
            }
            None => {
                self.min_pls = None;
                g.gq
            }
        };
        self.block = Some(Block {
            contig: v.contig,
            start: v.start,
            end: v.block_end,
            first,
            min_gq_bound: lo,
            max_gq_bound: hi,
            ploidy: g.ploidy,
            min_gq,
        });
        Ok(())
    }

    /// `HomRefBlock.add(pos, newEnd, genotype)` (the ploidy and GQ-bound checks cannot fail after
    /// `genotypeCanBeMergedInCurrentBlock`).
    fn add_to_block(&mut self, v: &SiteView<'_>) -> Result<(), HcError> {
        let Some(b) = self.block.as_mut() else {
            return Err(HcError::Internal("no open GVCF block to add to".to_owned()));
        };
        if v.start > b.end + 1 {
            return Err(err(format!(
                "adding genotype at pos {} isn't contiguous with previous end {}",
                v.start, b.end
            )));
        }
        if v.start < b.end + 1 {
            return Err(err(format!(
                "adding genotype at pos {} overlaps previous end {}",
                v.start, b.end
            )));
        }
        let g = &v.g;
        if let Some(pl) = g.pl {
            if let Some(m) = self.min_pls.as_mut() {
                for (m, &p) in m.iter_mut().zip(pl) {
                    *m = (*m).min(p);
                }
            } else {
                self.min_pls = Some(pl.to_vec());
            }
        }
        b.min_gq = match &self.min_pls {
            Some(m) => gq_from_pls(m)?,
            None if b.min_gq == -1 => g.gq,
            None => b.min_gq.min(g.gq),
        };
        b.end = v.block_end;
        if let Some(dp) = g.dp {
            self.dps.add(dp);
        }
        Ok(())
    }

    /// `emitCurrentBlock`: `GVCFBlock.toVariantContext` with `createHomRefGenotype`.
    fn emit_block(&mut self, out: &mut Vec<VariantContext>) {
        let Some(b) = self.block.take() else {
            return;
        };
        let (alleles, qual, filters) = match b.first {
            Start::Site { ref_base } => (
                vec![
                    Allele {
                        bases: vec![ref_base.to_ascii_uppercase()],
                        is_ref: true,
                    },
                    Allele {
                        bases: NON_REF.to_vec(),
                        is_ref: false,
                    },
                ],
                None,
                None,
            ),
            Start::Record {
                alleles,
                qual,
                filters,
            } => (alleles, qual, filters),
        };
        let mut g = Genotype {
            alleles: vec![Some(0); b.ploidy],
            ..Genotype::default()
        };
        if !self.floor_blocks {
            g.pl = self.min_pls.clone();
            g.gq = Some(b.min_gq);
            if !self.dps.is_empty() {
                g.min_dp = Some(self.dps.min());
            }
        } else {
            g.gq = Some(b.min_gq_bound);
        }
        if !self.dps.is_empty() {
            g.dp = Some(self.dps.median());
        }
        let mut info = BTreeMap::new();
        info.insert("END".to_owned(), InfoValue::Int(b.end));
        out.push(VariantContext {
            contig: b.contig,
            start: b.start,
            end: b.end,
            alleles,
            genotype: Some(g),
            info,
            qual,
            filters,
        });
    }
}

/// htsjdk `CoordMath.overlaps(start, end, start2, end2)`.
fn overlaps(start: i64, end: i64, start2: i64, end2: i64) -> bool {
    (start2 >= start && start2 <= end)
        || (end2 >= start && end2 <= end)
        || (start >= start2 && end <= end2)
}

/// The reference-site test of `GVCFBlockCombiner.submit`: the genotype is hom-ref, or a no-call
/// with `PL[0] == 0`; the record has `<NON_REF>` among its alternate alleles; it is biallelic.
fn is_ref_site(vc: &VariantContext, g: &Genotype) -> bool {
    // htsjdk Genotype.determineType: no alleles is UNAVAILABLE; any no-call with a called allele
    // is MIXED.
    let hom_ref = !g.alleles.is_empty() && g.alleles.iter().all(|a| *a == Some(0));
    let no_call = !g.alleles.is_empty() && g.alleles.iter().all(Option::is_none);
    let pl0_zero = g.pl.as_deref().is_some_and(|p| !p.is_empty() && p[0] == 0);
    (hom_ref || (no_call && pl0_zero))
        && vc
            .alternate_alleles()
            .iter()
            .any(|a| !a.is_ref && a.bases == NON_REF)
        && vc.alleles.len() == 2
}
