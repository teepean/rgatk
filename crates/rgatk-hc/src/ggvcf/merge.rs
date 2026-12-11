// Ported from GATK 4.6.2.0 ReferenceConfidenceVariantContextMerger.java (merge, collectTargetAlleles, mergeRefConfidenceGenotypes, generatePL, calculateVCDepth, getBestDepthValue, addReferenceConfidenceAttributes, parseNumericInfoAttributeValue, mergeAttributes, removeStaleAttributesAfterMerge), AlleleSubsettingUtils.java (getIndexesOfRelevantAllelesForGVCF, generateAD, remapRLengthList), GenotypeUtils.java (shouldBeCalled), RMSMappingQuality.java (combineRawData) and Utils.java (getMedianValue) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE), and from htsjdk 4.2.0 VariantContext.java (determineType), Genotype.java (isNonInformative) and CommonInfo.java (getAttributeAsInt, getAttributeAsList) (MIT licence, Copyright (c) The Broad Institute). Changes: translated to Rust by rgatk contributors, 2026.

//! GenotypeGVCFs' merge of one gVCF record (`ReferenceConfidenceVariantContextMerger.merge` with
//! the record alone, `removeNonRefSymbolicAllele` true; recon §5.1–5.2).
//!
//! In by-variant traversal the record always starts at the merge location, so its alleles are
//! not remapped (`remapAlleles` with no extra bases is the identity) and the reference allele is
//! the record's own.

use std::collections::BTreeMap;

use rgatk_java::jcompare::double_compare;
use rgatk_java::jparse::{parse_double, parse_int};

use super::header::{InfoType, InputHeader};
use super::reader::{GvcfRecord, InfoText};
use crate::annotate::mapping_quality::{parse_raw_mq, RAW_RMS_MAPPING_QUALITY_KEY};
use crate::calling::{make_genotype_call, GenotypeAssignmentMethod};
use crate::error::HcError;
use crate::genotype_counts::new_to_old_genotype_map;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// `VCFConstants.DEPTH_KEY`.
pub const DEPTH_KEY: &str = "DP";

/// The keys `removeStaleAttributesAfterMerge` removes: AC, AF, AN, MLEAC, MLEAF, END, ECNT and
/// ECNTH.
const STALE_KEYS: [&str; 8] = ["AC", "AF", "AN", "MLEAC", "MLEAF", "END", "ECNT", "ECNTH"];

/// `GATKVCFConstants.SPANNING_DELETION_SYMBOLIC_ALLELE_DEPRECATED`.
const SPAN_DEL_SYMBOLIC_DEPRECATED: &[u8] = b"<*:DEL>";

fn merge_err(msg: impl Into<String>) -> HcError {
    HcError::GvcfMerge(msg.into())
}

/// htsjdk `VariantContext.Type`, as `determineType` assigns it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VcType {
    NoVariation,
    Snp,
    Mnp,
    Indel,
    Symbolic,
    Mixed,
}

/// `determineType(false)`: one allele is `NO_VARIATION`; otherwise every alternate's type against
/// the reference (symbolic, SNP or MNP for equal lengths, else INDEL), `MIXED` when they differ.
fn vc_type(alleles: &[Allele]) -> VcType {
    if alleles.len() < 2 {
        return VcType::NoVariation;
    }
    let reference = &alleles[0];
    let mut t: Option<VcType> = None;
    for a in &alleles[1..] {
        let bt = if a.is_symbolic() {
            VcType::Symbolic
        } else if reference.length() == a.length() {
            if a.length() == 1 {
                VcType::Snp
            } else {
                VcType::Mnp
            }
        } else {
            VcType::Indel
        };
        match t {
            None => t = Some(bt),
            Some(prev) if prev != bt => return VcType::Mixed,
            Some(_) => {}
        }
    }
    t.unwrap_or(VcType::NoVariation)
}

/// `collectTargetAlleles` for the one record: the reference, then the alternates other than
/// `<NON_REF>` in order (without duplicates; symbolic ones only when the record is not
/// symbolic), then `*` when the record has a spanning deletion and is mixed.
fn target_alleles(alleles: &[Allele]) -> Vec<Allele> {
    let t = vc_type(alleles);
    let mut out: Vec<Allele> = vec![alleles[0].clone()];
    for a in &alleles[1..] {
        if a.is_non_ref() || a.is_reference() || (a.is_symbolic() && t == VcType::Symbolic) {
            continue;
        }
        if !out.contains(a) {
            out.push(a.clone());
        }
    }
    let saw_spanning_deletion = alleles
        .iter()
        .any(|a| a.is_span_del() || (!a.is_ref && a.bases == SPAN_DEL_SYMBOLIC_DEPRECATED));
    if saw_spanning_deletion && t == VcType::Mixed && !out.contains(&Allele::span_del()) {
        out.push(Allele::span_del());
    }
    out
}

/// `getIndexesOfRelevantAllelesForGVCF(alleles, target, position, g, false)`: per target allele,
/// its index among the record's alleles, else `<NON_REF>`'s. A record without `<NON_REF>` is
/// GATK's `UserException`.
fn indexes_of_relevant_alleles(
    alleles: &[Allele],
    target: &[Allele],
    position: i32,
) -> Result<Vec<usize>, HcError> {
    let Some(non_ref) = alleles.iter().position(Allele::is_non_ref) else {
        return Err(merge_err(format!(
            "The list of input alleles must contain <NON_REF> as an allele but that is not the \
             case at position {position}; please use the Haplotype Caller with gVCF output to \
             generate appropriate records"
        )));
    };
    // The best-deletion choice for more than one `*` cannot happen: the alleles are distinct.
    let mut map = vec![0usize; target.len()];
    for (i, t) in target.iter().enumerate().skip(1) {
        map[i] = alleles.iter().position(|a| a == t).unwrap_or(non_ref);
    }
    Ok(map)
}

/// htsjdk `Genotype.isNonInformative()`: no PL, or every PL 0.
fn is_non_informative(g: &Genotype) -> bool {
    g.pl.as_ref().is_none_or(|pl| pl.iter().all(|&p| p == 0))
}

/// `GenotypeUtils.shouldBeCalled(g)`.
fn should_be_called(g: &Genotype) -> bool {
    !is_non_informative(g) || g.gq.is_some_and(|gq| gq > 0)
}

/// `mergeRefConfidenceGenotypes` for the record's genotype (no somatic merge, the merger built
/// with `callGTAlleles`): PL through `newToOldGenotypeMap`, AD remapped (`<NON_REF>`'s entry
/// dropped), then the GT by `BEST_MATCH_TO_ORIGINAL` when `shouldBeCalled`, else
/// `SET_TO_NO_CALL`, against the original genotype. Every other field (phasing, GQ, DP, SB,
/// PGT, PID, PS, MIN_DP) is copied. `excludeFromAnnotations`' no-call is overwritten by either
/// method, so it is not applied.
fn merge_genotype(
    g: &Genotype,
    alleles: &[Allele],
    target: &[Allele],
    position: i32,
) -> Result<Genotype, HcError> {
    let ploidy = g.alleles.len();
    let mut gb = g.clone();
    if g.pl.is_some() || g.ad.is_some() {
        let relevant = indexes_of_relevant_alleles(alleles, target, position)?;
        if let Some(pl) = &g.pl {
            let map = new_to_old_genotype_map(ploidy, &relevant)?;
            let new_pl = map
                .iter()
                .map(|&i| {
                    pl.get(i).copied().ok_or_else(|| {
                        merge_err(format!(
                            "the PL of the genotype at position {position} has {} values, too \
                             few for its alleles (GATK: ArrayIndexOutOfBoundsException: Index \
                             {i} out of bounds for length {})",
                            pl.len(),
                            pl.len()
                        ))
                    })
                })
                .collect::<Result<Vec<i32>, HcError>>()?;
            gb.pl = Some(new_pl);
        }
        if let Some(ad) = &g.ad {
            // remapRLengthList(ad, relevant, 0)
            gb.ad = Some(
                relevant
                    .iter()
                    .map(|&old| ad.get(old).copied().unwrap_or(0))
                    .collect(),
            );
        }
    }
    let method = if should_be_called(g) {
        GenotypeAssignmentMethod::BestMatchToOriginal
    } else {
        GenotypeAssignmentMethod::SetToNoCall
    };
    // GATK passes the original likelihoods, which neither method reads.
    make_genotype_call(ploidy, &mut gb, method, None, target, g, alleles)?;
    Ok(gb)
}

/// `calculateVCDepth`: INFO DP when the record has it (`getAttributeAsInt(DP, 0)`), else the
/// genotype's `getBestDepthValue` (`MIN_DP`, else DP, else 0).
fn vc_depth(info: &[(String, InfoText)], g: &Genotype) -> Result<i32, HcError> {
    match info.iter().find(|(k, _)| k == DEPTH_KEY).map(|(_, v)| v) {
        // htsjdk's missing value (`DP=` or a bare `DP` of a non-Flag key): the default 0
        Some(InfoText::Value(v)) if v == "." => Ok(0),
        Some(InfoText::Value(v)) => parse_int(v).ok_or_else(|| {
            merge_err(format!(
                "INFO DP value {v} is not an integer (GATK: NumberFormatException: For input \
                 string: \"{v}\")"
            ))
        }),
        Some(_) => Err(merge_err(
            "INFO DP is a list or a flag, not one integer (GATK: ClassCastException)",
        )),
        None => Ok(g.min_dp.or(g.dp).unwrap_or(0)),
    }
}

/// A numeric INFO value as the merger boxes it.
#[derive(Clone, Copy, Debug)]
enum Num {
    Int(i32),
    Double(f64),
}

/// `parseNumericInfoAttributeValue(header, key, text)`: by the INFO header type, `Integer` →
/// `Integer.parseInt`, `Float` → `Double.parseDouble`, any other type fails; without a header
/// line, `Double` when the text has a `.`, else `Integer`. `None` where Java throws
/// `NumberFormatException`.
fn parse_numeric(header: &InputHeader, key: &str, text: &str) -> Option<Num> {
    match header.info_types.get(key) {
        None if text.contains('.') => parse_double(text).map(Num::Double),
        None | Some(InfoType::Integer) => parse_int(text).map(Num::Int),
        Some(InfoType::Float) => parse_double(text).map(Num::Double),
        Some(_) => None,
    }
}

/// htsjdk's attribute object's `toString()`: a value as is, a list as `[a, b]`, a flag `true`.
fn info_to_string(v: &InfoText) -> String {
    match v {
        InfoText::Value(s) => s.clone(),
        InfoText::List(l) => format!("[{}]", l.join(", ")),
        InfoText::Flag => "true".to_owned(),
    }
}

/// `addReferenceConfidenceAttributes`' numeric path for one key: the value parsed whole, or a
/// list's `toString()` split at `[`, `,` and `]` and each non-empty piece parsed. The first piece
/// that fails ends the key (the values before it are kept; GATK logs a warning).
fn numeric_values(header: &InputHeader, key: &str, v: &InfoText) -> Vec<Num> {
    let text = info_to_string(v);
    let mut values = Vec::new();
    if !text.contains(',') {
        if let Some(n) = parse_numeric(header, key, &text) {
            values.push(n);
        }
    } else {
        for piece in text.split(['[', ',', ']']).filter(|p| !p.is_empty()) {
            match parse_numeric(header, key, piece) {
                Some(n) => values.push(n),
                None => break,
            }
        }
    }
    values
}

/// `Utils.getMedianValue`: the element at `size / 2` of the values sorted by their natural
/// order (`Integer.compareTo` / `Double.compareTo`, a stable sort). Integers and doubles in one
/// list cannot be compared (GATK fails with a `ClassCastException`).
fn median(key: &str, values: &[Num]) -> Result<InfoValue, HcError> {
    if values.iter().all(|n| matches!(n, Num::Int(_))) {
        let mut v: Vec<i32> = values
            .iter()
            .map(|n| match n {
                Num::Int(i) => *i,
                Num::Double(_) => unreachable!(),
            })
            .collect();
        v.sort();
        Ok(InfoValue::Int(v[v.len() / 2]))
    } else if values.iter().all(|n| matches!(n, Num::Double(_))) {
        let mut v: Vec<f64> = values
            .iter()
            .map(|n| match n {
                Num::Double(d) => *d,
                Num::Int(_) => unreachable!(),
            })
            .collect();
        v.sort_by(|a, b| double_compare(*a, *b));
        Ok(InfoValue::Double(v[v.len() / 2]))
    } else {
        Err(merge_err(format!(
            "the INFO {key} list mixes integers and decimals, which GATK cannot sort for its \
             median (ClassCastException)"
        )))
    }
}

/// `mergeAttributes` for the one record: RAW_MQandDP re-printed `%d,%d` (`combineRawData`), every
/// other key typed by [`numeric_values`] (one value as is, more the median, none dropped), then
/// `DP` as a string when the depth is above 0, and the stale keys removed. A `TreeMap`.
fn merge_info(
    info: &[(String, InfoText)],
    header: &InputHeader,
    depth: i32,
) -> Result<BTreeMap<String, InfoValue>, HcError> {
    let mut raw_mq: Option<String> = None;
    let mut numeric: Vec<(&str, Vec<Num>)> = Vec::with_capacity(info.len());
    for (key, v) in info {
        if key == RAW_RMS_MAPPING_QUALITY_KEY {
            // getAttributeAsList(key), joined with ","
            raw_mq = Some(match v {
                InfoText::List(l) => l.join(","),
                other => info_to_string(other),
            });
        } else {
            numeric.push((key, numeric_values(header, key, v)));
        }
    }
    let mut attributes = BTreeMap::new();
    if let Some(raw) = raw_mq {
        let (square_sum, total_dp) = parse_raw_mq(&raw)?;
        attributes.insert(
            RAW_RMS_MAPPING_QUALITY_KEY.to_owned(),
            InfoValue::Str(format!("{square_sum},{total_dp}")),
        );
    }
    for (key, values) in numeric {
        let value = match values.len() {
            0 => continue,
            1 => match values[0] {
                Num::Int(i) => InfoValue::Int(i),
                Num::Double(d) => InfoValue::Double(d),
            },
            _ => median(key, &values)?,
        };
        attributes.insert(key.to_owned(), value);
    }
    if depth > 0 {
        attributes.insert(DEPTH_KEY.to_owned(), InfoValue::Str(depth.to_string()));
    }
    for key in STALE_KEYS {
        attributes.remove(key);
    }
    Ok(attributes)
}

/// `ReferenceConfidenceVariantContextMerger.merge([record], record start, …, true, false)`
/// (recon §5.1–5.2):
/// - the alleles are the record's without `<NON_REF>`, in order; the end is
///   `start + len(REF) - 1`;
/// - the genotype's PL and AD are cut to them (`<NON_REF>` absent: GATK's `UserException`) and
///   its GT set by the merger's rules (see [`merge_genotype`]);
/// - QUAL and FILTER are cleared; ID is not kept;
/// - INFO is re-typed (see [`merge_info`]).
///
/// The record's alleles must be distinct (htsjdk's `VariantContext` check).
pub fn merge_record(record: GvcfRecord, header: &InputHeader) -> Result<VariantContext, HcError> {
    let GvcfRecord {
        contig,
        start,
        alleles,
        info,
        genotype,
    } = record;
    // htsjdk builds the record's VariantContext: distinct alleles, one reference
    let ref_len = alleles.first().map_or(1, Allele::length) as i32;
    VariantContext::new(contig, start, start + ref_len - 1, alleles.clone())?;

    let target = target_alleles(&alleles);
    let merged_genotype = merge_genotype(&genotype, &alleles, &target, start)?;
    let depth = vc_depth(&info, &genotype)?;
    let attributes = merge_info(&info, header, depth)?;

    // computeEndFromAlleles(nonSymbolicAlleles(target), start, start): the reference length
    let end = start + target[0].length() as i32 - 1;
    let mut vc = VariantContext::new(contig, start, end, target)?;
    vc.genotype = Some(merged_genotype);
    vc.info = attributes;
    Ok(vc)
}

/// htsjdk `getAttributeAsInt(key, 0)` on a merged record: absent is 0, an `Integer` its value, a
/// `String` `Integer.parseInt`; any other value fails as GATK fails (a `ClassCastException`).
pub fn attribute_as_int(vc: &VariantContext, key: &str) -> Result<i32, HcError> {
    match vc.info.get(key) {
        None => Ok(0),
        Some(InfoValue::Int(i)) => Ok(*i),
        Some(InfoValue::Str(s)) => parse_int(s).ok_or_else(|| {
            merge_err(format!(
                "INFO {key} value {s} is not an integer (GATK: NumberFormatException)"
            ))
        }),
        Some(other) => Err(merge_err(format!(
            "INFO {key} is {other:?}, not an integer (GATK: ClassCastException)"
        ))),
    }
}
