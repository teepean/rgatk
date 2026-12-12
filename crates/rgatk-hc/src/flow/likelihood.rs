// Ported from GATK 4.6.2.0 FlowBasedAlignmentLikelihoodEngine.java, ReadLikelihoodCalculationEngine.java
// (filterPoorlyModeledEvidence, daynamicLog10MinLiklihoodModel,
// calculateLog10DynamicReadQualThreshold and its table), FlowBasedReadUtils.java
// (getReadGroupInfo, findFirstUsableFlowOrder), GATKRead.java (commonToString) and ReadUtils.java
// (getReadIndexForReferenceCoordinate) (Copyright Broad Institute, Inc.; Apache License 2.0, see
// LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.

//! GATK's flow likelihood engine, `FlowBasedAlignmentLikelihoodEngine`, as `--flow-mode ADVANCED`
//! builds it: `fbargs` at the mode's values (`flow-likelihood-optimized-comp`, trimming to the
//! haplotype, no exact matching), global mismapping −4.5, expected error rate 0.02 and dynamic
//! read disqualification with the scale 10 (or the static threshold without it).
//!
//! Per region ([`compute_flow_read_likelihoods`]): the flow order and the largest hmer class
//! come from the read group of the first read; every read becomes a [`FlowBasedRead`] (aligned),
//! every haplotype a [`FlowBasedHaplotype`]; every read is trimmed to haplotype 0's span; then
//! each (haplotype, read) cell is [`haplotype_read_matching`]. The matrix is normalised to −4.5
//! below each read's best and the poorly modelled reads are moved to the filtered evidence.
//!
//! GATK fills the matrix on a pool of 2 threads, one haplotype at a time; every cell is a pure
//! function of its read and haplotype, so the matrix does not depend on who computes it. Here it
//! is computed in units of consecutive reads ([`LikelihoodSplit`]) that the run's idle workers
//! help with; a unit builds its own flow reads and drops them with its rows, so the flow matrices
//! never outlive the fill. GATK's exceptions come in its order: a read's construction (in read
//! order), then a haplotype's, then a read's trimming (in read order).

use std::ops::Range;
use std::sync::Arc;

use noodles::sam;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_java::commons_math::precision;
use rgatk_java::jmath;

use super::haplotype::FlowBasedHaplotype;
use super::read::{has_flow_tags, FlowBasedRead};
use super::read_group::read_group_info;
use super::FlowConfig;
use crate::haplotype::Haplotype;
use crate::help::{run_chunks, Helpers};
use crate::likelihoods::AlleleLikelihoods;
use crate::read_likelihood_engine::{
    log10_global_read_mismapping_rate, matrix_units, LikelihoodSplit,
    DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
};
use crate::read_order::{read_end, read_index_for_reference_coordinate, read_start};
use crate::{HcError, HcRead};

/// `ALIGNMENT_UNCERTAINTY`: the haplotype's window is widened by 4 flows each side, and read
/// starts are tried every 4 flows.
const ALIGNMENT_UNCERTAINTY: usize = 4;
/// `COMMON_PROB_VALUE_1` and `_2`, whose `log10` the optimized score does not recompute.
const COMMON_PROB_VALUE_1: f64 = 0.988;
const COMMON_PROB_VALUE_2: f64 = 0.001;
/// `fbargs.flowOrderCycleLength`.
const FLOW_ORDER_CYCLE_LENGTH: usize = 4;
/// `fbargs.fillingValue` (`FlowBasedArgumentCollection.DEFAULT_FILLING_VALUE`).
const FILLING_VALUE: f64 = 0.001;
/// `MAX_ERRORS_FOR_READ_CAP` and `MAX_CATASTROPHIC_ERRORS_FOR_READ_CAP`.
const MAX_ERRORS_FOR_READ_CAP: f64 = 3.0;
const MAX_CATASTROPHIC_ERRORS_FOR_READ_CAP: f64 = 2.0;
/// `--dynamic-read-disqualification-threshold` under the mode (`readDisqualificationScale`).
const READ_DISQUALIFICATION_SCALE: f64 = super::DYNAMIC_DISQUALIFICATION_THRESHOLD;

/// `ReadLikelihoodCalculationEngine.MAXIMUM_DYNAMIC_QUAL_THRESHOLD_ENTRY_BASEQ`.
const MAXIMUM_DYNAMIC_QUAL_THRESHOLD_ENTRY_BASEQ: usize = 40;
/// `dynamicReadQualThreshLookupTable` (ReadLikelihoodCalculationEngine.java:163-178): per base
/// quality 1..=40, the mean and the variance.
#[rustfmt::skip]
const DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE: [(f64, f64); 40] = [
    (5.996842844, 0.196616587), (5.870018422, 1.388545569), (5.401558531, 5.641990128),
    (4.818940919, 10.33176216), (4.218758304, 14.25799688), (3.646319832, 17.02880749),
    (3.122346753, 18.64537883), (2.654731979, 19.27521677), (2.244479156, 19.13584613),
    (1.88893867,  18.43922003), (1.583645342, 17.36842261), (1.3233807, 16.07088712),
    (1.102785365, 14.65952563), (0.916703025, 13.21718577), (0.760361881, 11.80207947),
    (0.629457387, 10.45304833), (0.520175654, 9.194183767), (0.42918208,  8.038657241),
    (0.353590663, 6.991779595), (0.290923699, 6.053379213), (0.23906788,  5.219610436),
    (0.196230431, 4.484302033), (0.160897421, 3.839943445), (0.131795374, 3.27839108),
    (0.1078567,   2.791361596), (0.088189063, 2.370765375), (0.072048567, 2.008921719),
    (0.058816518, 1.698687797), (0.047979438, 1.433525748), (0.039111985, 1.207526336),
    (0.031862437, 1.015402928), (0.025940415, 0.852465956), (0.021106532, 0.714585285),
    (0.017163711, 0.598145851), (0.013949904, 0.500000349), (0.011332027, 0.41742159),
    (0.009200898, 0.348056286), (0.007467036, 0.289881373), (0.006057179, 0.241163527),
    (0.004911394, 0.200422214),
];

/// `haplotypeReadMatching(haplotype, read)` (FlowBasedAlignmentLikelihoodEngine.java:243-310):
/// the score of `read` (aligned and trimmed to the haplotypes) against `hap`. −∞ for an invalid
/// read, or when the read's span on the haplotype, widened by the read's excess length, clips
/// the haplotype away. Otherwise the haplotype's flows that the read's trimmed span covers,
/// widened by [`ALIGNMENT_UNCERTAINTY`] flows each side, go to
/// [`optimized_flow_likelihood_score`]. The excess is measured with the read's **untrimmed**
/// length ([`FlowBasedRead::length`]).
///
/// GATK's preconditions (a read in the reference direction and base-clipped) hold for every read
/// [`compute_flow_read_likelihoods`] builds; its "Negative hmer clips" check cannot fail (a flow
/// clipping of a non-negative base count is never negative).
pub fn haplotype_read_matching(hap: &FlowBasedHaplotype, read: &FlowBasedRead) -> f64 {
    if !read.is_valid() {
        return f64::NEG_INFINITY;
    }
    let index_of = |coord: i32| {
        read_index_for_reference_coordinate(hap.start(), hap.cigar(), coord).map_or(-1, |(i, _)| i)
    };
    let haplotype_start = index_of(read.trimmed_start());
    let haplotype_end = index_of(read.trimmed_end());
    let haplotype_length = haplotype_end - haplotype_start;
    let read_length = read.length();
    let hap_len = hap.length() as i32;
    let uncertainty = (read_length - haplotype_length).max(0);
    let left_clip = (haplotype_start - uncertainty).max(0);
    let right_clip = (hap_len - haplotype_end - 1 - uncertainty).max(0);
    if left_clip >= hap_len || right_clip >= hap_len {
        return f64::NEG_INFINITY;
    }
    let [clip_left, _] = hap.find_left_clipping(left_clip);
    let [clip_right, _] = hap.find_right_clipping(right_clip);
    let original_length = hap.key().len() as i32;
    if clip_left >= original_length || clip_right >= original_length {
        return f64::NEG_INFINITY;
    }
    let u = ALIGNMENT_UNCERTAINTY as i32;
    let clip_left = if clip_left - u > 0 { clip_left - u } else { 0 };
    let clip_right = if original_length - clip_right + u < original_length {
        original_length - clip_right + u
    } else {
        original_length
    };
    optimized_flow_likelihood_score(hap, read, clip_left as usize, clip_right as usize)
}

/// `optimizedFlowLikelihoodScore(haplotype, read, clipLeft, clipRight)` (:403-460): the best,
/// over the read's starts in the haplotype's flows `clip_left..clip_right` (the first flow of the
/// read's base, then every 4 flows), of `Σ log10 P(hap hmer | read flow)`. A haplotype hmer is
/// taken `& 0xff`, then capped at the read's `max_hmer + 1`. A probability within 1 ulp of 0.988
/// or 0.001 takes that value's `log10`; the sum is sequential and a window stops once below the
/// best so far. −∞ when no window fits.
pub fn optimized_flow_likelihood_score(
    hap: &FlowBasedHaplotype,
    read: &FlowBasedRead,
    clip_left: usize,
    clip_right: usize,
) -> f64 {
    let common_1_log10 = jmath::log10(COMMON_PROB_VALUE_1);
    let common_2_log10 = jmath::log10(COMMON_PROB_VALUE_2);
    let key = hap.key();
    let order = hap.flow_order();
    let window = clip_right.saturating_sub(clip_left);
    let read_flow_0 = read.flow_order()[0];
    let starting_point = (0..window)
        .find(|&i| order[clip_left + i] == read_flow_0)
        .unwrap_or(0);
    let mut best = f64::NEG_INFINITY;
    let read_maxhmer_1 = read.max_hmer() + 1;
    let read_key_len = read.n_flows();
    let mut locations = vec![0i32; read_key_len];
    let mut s = starting_point;
    while s + read_key_len <= window {
        for (i, loc) in locations.iter_mut().enumerate() {
            let h = key[clip_left + s + i] & 0xff;
            *loc = if h >= read_maxhmer_1 {
                read_maxhmer_1
            } else {
                h
            };
        }
        let mut result = 0.0;
        for (i, &loc) in locations.iter().enumerate() {
            let prob = read.prob(i, loc);
            let log10 = if precision::equals(prob, COMMON_PROB_VALUE_1) {
                common_1_log10
            } else if precision::equals(prob, COMMON_PROB_VALUE_2) {
                common_2_log10
            } else {
                jmath::log10(prob)
            };
            result += log10;
            // shortcut: the sum never rises
            if result < best {
                break;
            }
        }
        if result > best {
            best = result;
        }
        s += ALIGNMENT_UNCERTAINTY;
    }
    best
}

/// `log10MinTrueLikelihood(0.02, capLikelihoods)` of the flow engine (:133-144) for a read of
/// `read_len` bases: `ceil(len · 0.02)` "expected" errors at `log10(0.02)` and `ceil(len · 0.001)`
/// catastrophic ones at `log10(0.001)`; with `cap_likelihoods` at least 3 and 2 of them.
pub fn flow_log10_min_true_likelihood(read_len: usize, cap_likelihoods: bool) -> f64 {
    let expected_error_rate = DEFAULT_EXPECTED_ERROR_RATE_PER_BASE;
    let log10_error_rate = jmath::log10(expected_error_rate);
    let large_event_error_rate = jmath::max(FILLING_VALUE, 0.000001);
    let log10_catastrophic_error_rate = jmath::log10(large_event_error_rate);
    let len = read_len as i32 as f64;
    let errors = (len * expected_error_rate).ceil();
    let catastrophic = (len * large_event_error_rate).ceil();
    let (max_errors, max_catastrophic) = if cap_likelihoods {
        (
            jmath::max(MAX_ERRORS_FOR_READ_CAP, errors),
            jmath::max(MAX_CATASTROPHIC_ERRORS_FOR_READ_CAP, catastrophic),
        )
    } else {
        (errors, catastrophic)
    };
    max_errors * log10_error_rate + max_catastrophic * log10_catastrophic_error_rate
}

/// `ReadLikelihoodCalculationEngine.calculateLog10DynamicReadQualThreshold(read, threshold)`
/// (:137-161) over the read's base qualities (flow mode sets no HMM qualities): per quality
/// (`& 0xff`, 0 and 1 as 1, above 40 as 40) the table's mean and variance summed in order, then
/// `(Σ mean + threshold · sqrt(Σ variance)) · −0.1`.
pub fn dynamic_log10_min_likelihood(quals: &[u8], threshold: f64) -> f64 {
    let mut sum_mean = 0.0;
    let mut sum_variance = 0.0;
    for &q in quals {
        let bq = usize::from(q);
        let entry = if bq <= 1 {
            0
        } else {
            bq.min(MAXIMUM_DYNAMIC_QUAL_THRESHOLD_ENTRY_BASEQ) - 1
        };
        let (mean, variance) = DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE[entry];
        sum_mean += mean;
        sum_variance += variance;
    }
    let threshold = sum_mean + threshold * sum_variance.sqrt();
    // QualityUtils.qualToErrorProbLog10(double)
    threshold * -0.1
}

/// The threshold `filterPoorlyModeledEvidence` applies to a read of the matrix (the region's
/// read, whose length is its base count). With dynamic disqualification
/// (`daynamicLog10MinLiklihoodModel(10, log10MinTrueLikelihood(0.02, false))`) the dynamic
/// threshold when it is below the uncapped static one (`dynamic < static ? dynamic : static`, so
/// a NaN goes to static); without it the capped static threshold.
pub fn disqualification_threshold(read: &HcRead, dynamic: bool) -> f64 {
    if dynamic {
        let dynamic_threshold =
            dynamic_log10_min_likelihood(&read.quals, READ_DISQUALIFICATION_SCALE);
        let static_threshold = flow_log10_min_true_likelihood(read.bases.len(), false);
        if dynamic_threshold < static_threshold {
            dynamic_threshold
        } else {
            static_threshold
        }
    } else {
        flow_log10_min_true_likelihood(read.bases.len(), true)
    }
}

/// `GATKRead.toString` (`commonToString`): the name, then `UNMAPPED` or `contig:start-end`.
fn gatk_read_text(read: &HcRead, header: &sam::Header) -> String {
    if read.is_unmapped() || read.cigar.is_empty() {
        format!("{} UNMAPPED", read.name_str())
    } else {
        format!(
            "{} {}:{}-{}",
            read.name_str(),
            contig_name(header, read.contig),
            read_start(read),
            read_end(read)
        )
    }
}

/// The reference name of contig index `contig` in the reads header.
pub(crate) fn contig_name(header: &sam::Header, contig: usize) -> String {
    header
        .reference_sequences()
        .get_index(contig)
        .map(|(name, _)| String::from_utf8_lossy(name.as_ref()).into_owned())
        .unwrap_or_default()
}

/// `read.getReadGroup()`: the `RG` tag's String value.
fn read_group_of(read: &HcRead) -> Option<&[u8]> {
    match read.data.get(b"RG") {
        Some(Value::String(id)) => Some(id.as_ref()),
        _ => None,
    }
}

/// `flowOrder.substring(0, 4)` as the flow order bytes: Java's exception for an order shorter
/// than 4 (its length in UTF-16 units). A non-ASCII character in the first 4 is refused (GATK
/// would key on the UTF-8 bytes of a 4-character order; no flow order has one).
fn flow_order_cycle(flow_order: &str) -> Result<[u8; FLOW_ORDER_CYCLE_LENGTH], HcError> {
    let units = flow_order.encode_utf16().count();
    if units < FLOW_ORDER_CYCLE_LENGTH {
        return Err(HcError::Flow(format!(
            "java.lang.StringIndexOutOfBoundsException: begin 0, end {FLOW_ORDER_CYCLE_LENGTH}, length {units}"
        )));
    }
    let head: Vec<char> = flow_order.chars().take(FLOW_ORDER_CYCLE_LENGTH).collect();
    if !head.iter().all(char::is_ascii) {
        return Err(HcError::Flow(format!(
            "rgatk does not support a flow order whose first {FLOW_ORDER_CYCLE_LENGTH} characters are not ASCII: {flow_order}"
        )));
    }
    let mut order = [0u8; FLOW_ORDER_CYCLE_LENGTH];
    for (o, c) in order.iter_mut().zip(head) {
        *o = c as u8;
    }
    Ok(order)
}

/// `FlowBasedReadUtils.findFirstUsableFlowOrder(hdr, fbargs)`: the first 4 characters of the
/// first read group's `FO` that has at least 4 (the engine's flow order for a sample without
/// reads).
fn first_usable_flow_order(header: &sam::Header) -> Result<[u8; FLOW_ORDER_CYCLE_LENGTH], HcError> {
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    for rg in header.read_groups().values() {
        if let Some(fo) = rg.other_fields().get(&rg_tag::FLOW_ORDER) {
            let fo = String::from_utf8_lossy(fo.as_ref());
            if fo.encode_utf16().count() >= FLOW_ORDER_CYCLE_LENGTH {
                return flow_order_cycle(&fo);
            }
        }
    }
    Err(HcError::Flow(
        "Unable to perform flow based operations without the flow order".to_owned(),
    ))
}

/// The engine's flow order and largest hmer class (FlowBasedAlignmentLikelihoodEngine.java:
/// 159-164): from the first read's read group (`getReadGroupInfo`: the read must have flow tags,
/// its read group must be in the header and a flow one, with an `FO` of at least 4 characters);
/// without reads, the first usable flow order of the header.
fn flow_order_of(
    reads: &[Arc<HcRead>],
    header: &sam::Header,
) -> Result<([u8; FLOW_ORDER_CYCLE_LENGTH], i32), HcError> {
    let Some(first) = reads.first() else {
        return Ok((first_usable_flow_order(header)?, 0));
    };
    if !has_flow_tags(first) {
        return Err(HcError::Flow(format!(
            "read must be flow based: {}",
            gatk_read_text(first, header)
        )));
    }
    let info = read_group_info(header, read_group_of(first))?;
    let Some(flow_order) = info.flow_order else {
        return Err(HcError::Flow(
            "java.lang.NullPointerException: Cannot invoke \"String.substring(int, int)\" because \
             \"rgInfo.flowOrder\" is null"
                .to_owned(),
        ));
    };
    Ok((flow_order_cycle(&flow_order)?, info.max_class))
}

/// What a unit of the fill gives: its rows, or the first error of its reads in GATK's order.
enum UnitOutcome {
    /// `new FlowBasedRead` or `applyAlignment` failed for a read of the unit (the unit's first).
    ReadFailed(HcError),
    /// The haplotypes failed (or there are none): the unit's reads were only built.
    Built,
    /// `trimToHaplotype` failed for a read of the unit (the unit's first).
    TrimFailed(HcError),
    /// The unit's likelihoods, read by read: `rows[i * haplotypes + h]`.
    Rows(Vec<f64>),
}

/// `FlowBasedAlignmentLikelihoodEngine.computeReadLikelihoods(haplotypes, hdr, samples, reads,
/// true)` (:97-220) for the one sample: the flow likelihood of every read given every haplotype
/// (alleles are the haplotypes' indexes; the reference index is the first reference haplotype),
/// normalised (`normalizeLikelihoods(-4.5, true)`) and with the poorly modelled reads moved to
/// the filtered evidence ([`disqualification_threshold`] with `cfg`'s dynamic disqualification).
///
/// In GATK's order:
/// 1. the flow order and the largest hmer class from the first read (`getReadGroupInfo`, with
///    GATK's texts for a read without flow tags, a read group missing from the header, a non-flow
///    `PL` and an `FO` shorter than 4);
/// 2. each read, in order, as a [`FlowBasedRead`], aligned;
/// 3. each haplotype as a [`FlowBasedHaplotype`];
/// 4. each read trimmed to haplotype 0's span (`applyBaseClipping(max(0, hapStart - start),
///    max(0, end - hapEnd), true)`), even with nothing to trim;
/// 5. every cell ([`haplotype_read_matching`]);
/// 6. the normalisation and the filter.
///
/// Steps 2, 4 and 5 run per unit of `split` (one unit with no helpers) through [`run_chunks`];
/// the first error of step 2 in read order wins, then step 3's, then step 4's in read order.
pub fn compute_flow_read_likelihoods(
    haplotypes: &[Haplotype],
    reads: &[Arc<HcRead>],
    header: &sam::Header,
    cfg: &FlowConfig,
    helpers: &Helpers<'_>,
    split: LikelihoodSplit,
) -> Result<AlleleLikelihoods<usize>, HcError> {
    let reference_index = haplotypes.iter().position(|h| h.is_ref);
    let mut result = AlleleLikelihoods::new(
        (0..haplotypes.len()).collect(),
        reference_index,
        reads.iter().cloned(),
    );
    let (order, max_class) = flow_order_of(reads, header)?;
    // The haplotypes are keyed here; their error is raised after the reads' (GATK builds the
    // reads first).
    let fhs: Result<Vec<FlowBasedHaplotype>, HcError> = haplotypes
        .iter()
        .map(|h| FlowBasedHaplotype::new(h, &order))
        .collect();
    let (fhs, haplotype_error) = match fhs {
        // processedHaplotypes.get(0) on an empty list (with or without reads)
        Ok(v) if v.is_empty() => (
            None,
            Some(HcError::Flow(
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                    .to_owned(),
            )),
        ),
        Ok(v) => (Some(v), None),
        Err(e) => (None, Some(e)),
    };
    let fhs = Arc::new(fhs);
    // The read's contig names, for the text of a read without flow tags.
    let mut contigs: Vec<(usize, String)> = Vec::new();
    for r in reads {
        if !contigs.iter().any(|(c, _)| *c == r.contig) {
            contigs.push((r.contig, contig_name(header, r.contig)));
        }
    }
    let units: Arc<Vec<Range<usize>>> = Arc::new(matrix_units(
        helpers,
        split,
        reads.iter().map(|r| r.bases.len()),
        haplotypes.iter().map(|h| h.bases.len()).sum(),
    ));
    let outcomes = {
        let reads: Arc<[Arc<HcRead>]> = reads.iter().cloned().collect();
        let contigs = Arc::new(contigs);
        let fhs = Arc::clone(&fhs);
        let units = Arc::clone(&units);
        run_chunks(helpers, units.len(), move |u| {
            Ok(fill_unit(
                &reads[units[u].clone()],
                &contigs,
                &order,
                max_class,
                fhs.as_ref().as_deref(),
            ))
        })?
    };
    let mut rows = Vec::with_capacity(outcomes.len());
    let mut trim_error = None;
    for outcome in outcomes {
        match outcome {
            UnitOutcome::ReadFailed(e) => return Err(e),
            UnitOutcome::Built => {}
            UnitOutcome::TrimFailed(e) => {
                trim_error.get_or_insert(e);
            }
            UnitOutcome::Rows(r) => rows.push(r),
        }
    }
    if let Some(e) = haplotype_error {
        return Err(e);
    }
    if let Some(e) = trim_error {
        return Err(e);
    }
    let h = haplotypes.len();
    for (unit, out) in units.iter().zip(&rows) {
        for (i, r) in unit.clone().enumerate() {
            for a in 0..h {
                result.set(a, r, out[i * h + a]);
            }
        }
    }
    result.normalize_likelihoods(log10_global_read_mismapping_rate(), true)?;
    let dynamic = cfg.dynamic_disqualification;
    result.filter_poorly_modeled_evidence(|read| disqualification_threshold(read, dynamic))?;
    Ok(result)
}

/// One unit of reads: each built and aligned; with the haplotypes, each trimmed to haplotype 0
/// and scored against every haplotype. The flow reads are dropped with the unit.
fn fill_unit(
    reads: &[Arc<HcRead>],
    contigs: &[(usize, String)],
    order: &[u8; FLOW_ORDER_CYCLE_LENGTH],
    max_class: i32,
    fhs: Option<&[FlowBasedHaplotype]>,
) -> UnitOutcome {
    let mut built = Vec::with_capacity(reads.len());
    for read in reads {
        let contig = contigs
            .iter()
            .find(|(c, _)| *c == read.contig)
            .map_or("", |(_, name)| name.as_str());
        let fr = FlowBasedRead::new(read, contig, order, max_class).and_then(|mut fr| {
            fr.apply_alignment()?;
            Ok(fr)
        });
        match fr {
            Ok(fr) => built.push(fr),
            Err(e) => return UnitOutcome::ReadFailed(e),
        }
    }
    let Some(fhs) = fhs else {
        return UnitOutcome::Built;
    };
    // trimToHaplotype: "we assume all haplotypes start and end on the same place"
    let (hap_start, hap_end) = (fhs[0].start(), fhs[0].end());
    for fr in &mut built {
        let diff_left = hap_start - fr.start();
        let diff_right = fr.end() - hap_end;
        if let Err(e) = fr.apply_base_clipping(diff_left.max(0), diff_right.max(0), true) {
            return UnitOutcome::TrimFailed(e);
        }
    }
    let mut rows = Vec::with_capacity(built.len() * fhs.len());
    for fr in &built {
        for fh in fhs {
            rows.push(haplotype_read_matching(fh, fr));
        }
    }
    UnitOutcome::Rows(rows)
}
