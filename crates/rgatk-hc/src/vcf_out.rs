// Ported from htsjdk 4.2.0 VCFEncoder.java, VCFWriter.java, VCFHeader.java,
// IntGenotypeFieldAccessors.java, VariantContextWriterBuilder.java (determineOutputTypeFromFile),
// IOUtil.java / FileExtensions.java (hasBlockCompressedExtension) and VCFHeaderLine.java
// (escapeQuotes) (MIT licence, Copyright (c) The Broad Institute) and, for the header lines and
// the writer set-up, GATK 4.6.2.0 HaplotypeCaller.java (onTraversalStart: the reads dictionary
// and sample), HaplotypeCallerEngine.java, GATKVCFHeaderLines.java,
// GATKTool.java, GATKVariantContextUtils.java (createVCFWriter), GVCFWriter.java and
// GVCFBlockCombiner.java (addRangesToHeader) (Copyright Broad Institute,
// Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by
// rgatk contributors, 2026.

//! VCF 4.2 output as GATK writes it for a normal-mode HaplotypeCaller run: the header lines,
//! htsjdk's `VCFEncoder` record text, and a writer for plain `.vcf` and BGZF `.vcf.gz` (with the
//! `.tbi` tabix index GATK's `--create-output-variant-index` writes).
//!
//! The header's FILTER, FORMAT and INFO lines are the constant set GATK 4.6.2.0 emits for
//! `HaplotypeCaller` without `-ERC`, captured from a real run (htsjdk keeps the lines sorted:
//! FILTER, FORMAT by ID, the command line, INFO by ID, contigs in dictionary order, `##source`);
//! [`VcfHeader::haplotype_caller_gvcf`] is the `-ERC GVCF` set, captured the same way.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc, Mutex, PoisonError};

use noodles::bgzf::{self, VirtualPosition};
use noodles::core::Position;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::sam;
use noodles::tabix;
use rgatk_java::jformat::{vcf_format_double, vcf_format_qual};
use tempfile::NamedTempFile;

use crate::bgzf_pipeline::Pipeline;
use crate::error::HcError;
use crate::flow::FlowConfig;
use crate::regions::samples_from_header;
use crate::variant::{InfoValue, VariantContext};

const FILTER_LINES: &[&str] = &[r#"##FILTER=<ID=LowQual,Description="Low quality">"#];

const FORMAT_LINES: &[&str] = &[
    r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"#,
    r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">"#,
    r#"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">"#,
    r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#,
    r#"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">"#,
];

const INFO_LINES: &[&str] = &[
    r#"##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes, for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">"#,
    r#"##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities">"#,
    r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">"#,
    r#"##INFO=<ID=ExcessHet,Number=1,Type=Float,Description="Phred-scaled p-value for exact test of excess heterozygosity">"#,
    r#"##INFO=<ID=FS,Number=1,Type=Float,Description="Phred-scaled p-value using Fisher's exact test to detect strand bias">"#,
    r#"##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description="Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">"#,
    r#"##INFO=<ID=MLEAC,Number=A,Type=Integer,Description="Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=MLEAF,Number=A,Type=Float,Description="Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS Mapping Quality">"#,
    r#"##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities">"#,
    r#"##INFO=<ID=QD,Number=1,Type=Float,Description="Variant Confidence/Quality by Depth">"#,
    r#"##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias">"#,
    r#"##INFO=<ID=SOR,Number=1,Type=Float,Description="Symmetric Odds Ratio of 2x2 contingency table to detect strand bias">"#,
];

/// The INFO lines `--flow-mode ADVANCED` adds (`HaplotypeCallerEngine.makeVCFHeader`): `XC` always
/// (the collapse size is always -1 under the mode); the allele-filtering three only with
/// `--flow-filter-alleles`. Flagged true for the latter.
const FLOW_INFO_LINES: &[(&str, bool)] = &[
    (
        r#"##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">"#,
        true,
    ),
    (
        r#"##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">"#,
        true,
    ),
    (
        r#"##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description="Indicates a locus where false positive allele might be affecting a true positive allele">"#,
        true,
    ),
    (
        r#"##INFO=<ID=XC,Number=1,Type=Integer,Description="Indicates longer hmer collapsing took place (this is a flow-based specific tag)">"#,
        false,
    ),
];

/// What rgatk says about `--flow-mode ADVANCED` at `--sample-ploidy 1` with allele filtering,
/// where GATK 4.6.2.0 has no answer: the header note's description and the run's warning.
pub const FLOW_PLOIDY1_NOTE_TEXT: &str = "--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.";

/// Whether a flow-mode run at `ploidy` with `cfg` gets the ploidy-1 note and warning: ploidy 1
/// with allele filtering.
pub fn flow_ploidy1_note_applies(cfg: &FlowConfig, ploidy: usize) -> bool {
    cfg.filter_alleles && ploidy == 1
}

/// `##ALT=<ID=NON_REF,...>` (`GATKVCFHeaderLines`, added by the reference-confidence model).
const GVCF_ALT_LINE: &str = r#"##ALT=<ID=NON_REF,Description="Represents any possible alternative allele not already represented at this location by REF and ALT">"#;

/// The FORMAT lines of a `-ERC GVCF` run, in header order. The phasing lines (`PGT`, `PID`,
/// `PS`) are only written at ploidy 2 (`HaplotypeCallerEngine.validateAndInitializeArgs` turns
/// physical phasing off for any other ploidy); the flag marks them.
const GVCF_FORMAT_LINES: &[(&str, bool)] = &[
    (
        r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles">"#,
        true,
    ),
    (
        r#"##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group">"#,
        true,
    ),
    (
        r#"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">"#,
        false,
    ),
    (
        r#"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phasing set (typically the position of the first variant in the set)">"#,
        true,
    ),
    (
        r#"##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.">"#,
        false,
    ),
];

/// The INFO lines of a `-ERC GVCF` run: the VCF-mode set without AC, AF, AN, FS, MQ, QD and SOR,
/// with END and RAW_MQandDP.
const GVCF_INFO_LINES: &[&str] = &[
    r#"##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities">"#,
    r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">"#,
    r#"##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">"#,
    r#"##INFO=<ID=ExcessHet,Number=1,Type=Float,Description="Phred-scaled p-value for exact test of excess heterozygosity">"#,
    r#"##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description="Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">"#,
    r#"##INFO=<ID=MLEAC,Number=A,Type=Integer,Description="Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=MLEAF,Number=A,Type=Float,Description="Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities">"#,
    r#"##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description="Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.">"#,
    r#"##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias">"#,
];

/// The `#CHROM` line's fixed columns.
const CHROM_PREFIX: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

/// htsjdk's `##contig` line for a sequence record: `ID`, `length`, then `assembly` when the
/// record has one (`VCFContigHeaderLine(SAMSequenceRecord, String)`,
/// `VCFContigHeaderLine.java:64-71`; `VCFHeaderLine.toStringEncoding`, `VCFHeaderLine.java:148-175`).
/// A value holding `,` or a space is wrapped in `"`, with its inner quotes escaped as
/// `replaceAll("([^\\\\])\"", "$1\\\\\"")` does: matches do not overlap, so a `"` that is the
/// first character or directly follows a just-matched `"` stays as it is.
pub fn contig_header_line(name: &str, length: u64, assembly: Option<&str>) -> String {
    let mut s = format!("##contig=<ID={name},length={length}");
    if let Some(a) = assembly {
        s.push_str(",assembly=");
        if a.contains(',') || a.contains(' ') {
            s.push('"');
            let chars: Vec<char> = a.chars().collect();
            let mut i = 0;
            while i < chars.len() {
                if chars[i] != '\\' && chars.get(i + 1) == Some(&'"') {
                    s.push(chars[i]);
                    s.push_str("\\\"");
                    i += 2;
                } else {
                    s.push(chars[i]);
                    i += 1;
                }
            }
            s.push('"');
        } else {
            s.push_str(a);
        }
    }
    s.push('>');
    s
}

/// A VCF header: the meta lines in output order, the `#CHROM` line, and the contig names (record
/// contigs are indexes into them) with the sets of declared INFO, FILTER and FORMAT IDs
/// (htsjdk's `VCFEncoder` rejects an undeclared key).
#[derive(Clone, Debug, PartialEq)]
pub struct VcfHeader {
    lines: Vec<String>,
    contigs: Vec<String>,
    info_ids: BTreeSet<String>,
    filter_ids: BTreeSet<String>,
    format_ids: BTreeSet<String>,
}

fn declared_id(line: &str, kind: &str) -> Option<String> {
    let rest = line
        .strip_prefix("##")?
        .strip_prefix(kind)?
        .strip_prefix("=<ID=")?;
    Some(rest.split(',').next()?.trim_end_matches('>').to_owned())
}

impl VcfHeader {
    /// The header GATK 4.6.2.0 writes for a normal-mode `HaplotypeCaller` run
    /// (`HaplotypeCallerEngine.makeVCFHeader` plus the tool's `##GATKCommandLine` and contig
    /// lines): `##fileformat=VCFv4.2`, the `LowQual` FILTER, the FORMAT lines (AD, DP, GQ, GT,
    /// PL), `command_line`, the INFO lines, one `##contig` per dictionary entry, `##source`, and
    /// the `#CHROM` line naming `sample`.
    ///
    /// `command_line` is the complete `##GATKCommandLine=<...>` line (it carries the run's date
    /// and arguments); an empty string leaves it out (`--add-output-vcf-command-line false`).
    /// `reference_path` is accepted for the caller's convenience: GATK writes no `##reference`
    /// line for this tool, so nothing is emitted for it.
    pub fn haplotype_caller(
        dict: &[(String, u64)],
        sample: &str,
        reference_path: &str,
        command_line: &str,
    ) -> VcfHeader {
        let _ = reference_path;
        let mut lines = vec!["##fileformat=VCFv4.2".to_owned()];
        lines.extend(FILTER_LINES.iter().map(|l| (*l).to_owned()));
        lines.extend(FORMAT_LINES.iter().map(|l| (*l).to_owned()));
        if !command_line.is_empty() {
            lines.push(command_line.to_owned());
        }
        lines.extend(INFO_LINES.iter().map(|l| (*l).to_owned()));
        VcfHeader::finish(lines, dict, sample)
    }

    /// The header GATK 4.6.2.0 writes for `HaplotypeCaller -ERC GVCF` (`makeVCFHeader` with the
    /// reference-confidence lines, then `GVCFWriter.writeHeader` →
    /// `GVCFBlockCombiner.addRangesToHeader`), in htsjdk's sorted order: `##fileformat`,
    /// `##ALT=<ID=NON_REF>`, the `LowQual` FILTER, the FORMAT lines (with `PGT`/`PID`/`PS` only
    /// at `ploidy` 2), `command_line`, one `##GVCFBlock<lo>-<hi>` line per GQ partition
    /// `[lo, hi)` of `partitions` (the bands' partitions, [`crate::gvcf::parse_partitions`],
    /// which GATK builds the writer from first) sorted as strings, the GVCF INFO lines, the
    /// contigs, `##source` and the `#CHROM` line naming `sample`.
    ///
    /// `command_line` is as for [`VcfHeader::haplotype_caller`] (empty: no line).
    pub fn haplotype_caller_gvcf(
        dict: &[(String, u64)],
        sample: &str,
        command_line: &str,
        ploidy: usize,
        partitions: &[(i32, i32)],
    ) -> VcfHeader {
        let mut lines = vec!["##fileformat=VCFv4.2".to_owned(), GVCF_ALT_LINE.to_owned()];
        lines.extend(FILTER_LINES.iter().map(|l| (*l).to_owned()));
        lines.extend(
            GVCF_FORMAT_LINES
                .iter()
                .filter(|(_, phasing)| !phasing || ploidy == 2)
                .map(|(l, _)| (*l).to_owned()),
        );
        if !command_line.is_empty() {
            lines.push(command_line.to_owned());
        }
        let mut blocks: Vec<String> = partitions
            .iter()
            .map(|&(lo, hi)| crate::gvcf::gvcf_block_header_line(lo, hi))
            .collect();
        blocks.sort();
        lines.extend(blocks);
        lines.extend(GVCF_INFO_LINES.iter().map(|l| (*l).to_owned()));
        VcfHeader::finish(lines, dict, sample)
    }

    fn finish(mut lines: Vec<String>, dict: &[(String, u64)], sample: &str) -> VcfHeader {
        for (name, len) in dict {
            lines.push(contig_header_line(name, *len, None));
        }
        lines.push("##source=HaplotypeCaller".to_owned());
        lines.push(format!("{CHROM_PREFIX}{sample}"));
        VcfHeader::from_lines(lines, dict.iter().map(|(n, _)| n.clone()).collect())
    }

    /// A header written exactly as `lines`, the whole header in output order (`##fileformat`
    /// first, `#CHROM` last), whose records name `contigs` (record contigs are indexes into it).
    /// The declared INFO, FILTER and FORMAT IDs are those of `lines`.
    pub fn from_lines(lines: Vec<String>, contigs: Vec<String>) -> VcfHeader {
        let ids = |kind: &str| -> BTreeSet<String> {
            lines.iter().filter_map(|l| declared_id(l, kind)).collect()
        };
        VcfHeader {
            info_ids: ids("INFO"),
            filter_ids: ids("FILTER"),
            format_ids: ids("FORMAT"),
            contigs,
            lines,
        }
    }

    /// The header with the i-th `##contig` line rewritten as
    /// `contig_header_line(name_i, len_i, assemblies[i])`: GATK builds the contig lines from the
    /// reads header's sequence dictionary, so a record's `@SQ AS` becomes `assembly=`
    /// (`HaplotypeCaller.java:269`, htsjdk `VCFHeader.setSequenceDictionary`,
    /// `VCFHeader.java:285-298`). A contig past the end of `assemblies` keeps its line.
    pub fn with_contig_assemblies(mut self, assemblies: &[Option<String>]) -> VcfHeader {
        let mut i = 0;
        for line in self.lines.iter_mut() {
            if !line.starts_with("##contig=") {
                continue;
            }
            if let (Some(Some(assembly)), Some(name)) = (assemblies.get(i), self.contigs.get(i)) {
                let len = line
                    .split(",length=")
                    .nth(1)
                    .and_then(|r| r.split([',', '>']).next())
                    .and_then(|n| n.parse::<u64>().ok());
                if let Some(len) = len {
                    *line = contig_header_line(name, len, Some(assembly));
                }
            }
            i += 1;
        }
        self
    }

    /// The header without the INFO line of `id`, as GATK writes it when the annotation that
    /// declares it is excluded (`-AX`).
    pub fn without_info(mut self, id: &str) -> VcfHeader {
        self.lines
            .retain(|l| declared_id(l, "INFO").as_deref() != Some(id));
        self.info_ids.remove(id);
        self
    }

    /// The header of a `--flow-mode ADVANCED` run with `cfg` at `ploidy`: the flow INFO lines
    /// ([`FLOW_INFO_LINES`]: `XC`, and with `cfg.filter_alleles` `ASSEMBLED_HAPS`, `FILTERED_HAPS`
    /// and `SUSP_NOISY_ADJACENT_TP_VARIANT`) put into the INFO block in htsjdk's sorted order
    /// (by ID, `String.compareTo`), and at ploidy 1 with filtering rgatk's
    /// `##rgatkNote=<ID=FlowModePloidy1,...>` ([`FLOW_PLOIDY1_NOTE_TEXT`]) where the sort puts it:
    /// after the contigs, before `##source` (or the `#CHROM` line).
    pub fn with_flow_lines(mut self, cfg: &FlowConfig, ploidy: usize) -> VcfHeader {
        let info_id = |l: &String| declared_id(l, "INFO");
        let first = self.lines.iter().position(|l| info_id(l).is_some());
        let end = self.lines.iter().rposition(|l| info_id(l).is_some());
        let (first, end) = match (first, end) {
            (Some(a), Some(b)) => (a, b + 1),
            // no INFO block: the lines go where it would be, before the contigs
            _ => {
                let at = self
                    .lines
                    .iter()
                    .position(|l| l.starts_with("##contig=") || l.starts_with("##source="))
                    .unwrap_or(self.lines.len() - 1);
                (at, at)
            }
        };
        let mut block: Vec<String> = self.lines.drain(first..end).collect();
        for (line, filtering) in FLOW_INFO_LINES {
            if !filtering || cfg.filter_alleles {
                block.push((*line).to_owned());
            }
        }
        block.sort_by_key(|l| info_id(l).unwrap_or_default());
        for l in &block {
            if let Some(id) = info_id(l) {
                self.info_ids.insert(id);
            }
        }
        self.lines.splice(first..first, block);
        if flow_ploidy1_note_applies(cfg, ploidy) {
            let at = self
                .lines
                .iter()
                .position(|l| l.starts_with("##source=") || l.starts_with("#CHROM"))
                .unwrap_or(self.lines.len());
            self.lines.insert(
                at,
                format!(
                    "##rgatkNote=<ID=FlowModePloidy1,Description=\"{FLOW_PLOIDY1_NOTE_TEXT}\">"
                ),
            );
        }
        self
    }

    /// The header without the tool's default lines, `##GATKCommandLine` and `##source`, as GATK
    /// writes it with `--add-output-vcf-command-line false`
    /// (`GATKTool.getDefaultToolVCFHeaderLines`).
    pub fn without_tool_lines(mut self) -> VcfHeader {
        self.lines
            .retain(|l| !l.starts_with("##GATKCommandLine=") && !l.starts_with("##source="));
        self
    }

    /// The header as written: every line followed by `\n`.
    pub fn text(&self) -> String {
        let mut s = String::new();
        for l in &self.lines {
            s.push_str(l);
            s.push('\n');
        }
        s
    }

    /// The contig names, in dictionary order.
    pub fn contigs(&self) -> &[String] {
        &self.contigs
    }
}

/// `VCFEncoder.formatVCFField` for one INFO value; `None` is htsjdk's `null` (a false flag, never
/// written). `Flag` is the empty string: the key is written bare.
fn format_info(v: &InfoValue) -> String {
    fn join<T>(items: &[T], f: impl Fn(&T) -> String) -> String {
        if items.is_empty() {
            return ".".to_owned();
        }
        items.iter().map(f).collect::<Vec<_>>().join(",")
    }
    match v {
        InfoValue::Int(i) => i.to_string(),
        InfoValue::IntList(l) => join(l, |i| i.to_string()),
        InfoValue::Str(s) => s.clone(),
        InfoValue::StrList(l) => join(l, Clone::clone),
        InfoValue::Flag => String::new(),
        InfoValue::Double(d) => vcf_format_double(*d),
        InfoValue::DoubleList(l) => join(l, |d| vcf_format_double(*d)),
    }
}

/// `VCFEncoder.isMissingValue`: only `.` and `,`.
fn is_missing_value(s: &str) -> bool {
    s.bytes().all(|b| b == b'.' || b == b',')
}

fn int_list(v: &[i32]) -> String {
    v.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
}

/// htsjdk's `VCFEncoder.encode` for one record (no trailing newline). `contig_name` is the
/// record's contig as the header spells it.
///
/// QUAL is `%.2f` with a trailing `.00` removed (`.` when missing); the ID is `.`; FILTER is `.`
/// when filters were not applied, `PASS`, or the sorted failed filters; INFO is in key order
/// with flags bare; FORMAT is `GT` then the present keys among AD, DP, GQ, MIN_DP, PGT, PID,
/// PL, PS, SB in alphabetical order, GQ capped at 99, trailing missing values stripped, GT
/// joined by `|` when phased, else `/`. A
/// record without a genotype gets htsjdk's missing genotype for ploidy 2 (`GT` = `./.`).
///
/// Errors (htsjdk's `RuntimeException`) when a genotype allele index is not an allele of the
/// record.
pub fn encode_record(vc: &VariantContext, contig_name: &str) -> Result<String, HcError> {
    let mut s = String::with_capacity(256);
    s.push_str(contig_name);
    s.push('\t');
    s.push_str(&vc.start.to_string());
    s.push_str("\t.\t");
    s.push_str(&vc.reference().display_string());
    s.push('\t');
    if vc.alleles.len() > 1 {
        let alts: Vec<String> = vc
            .alternate_alleles()
            .iter()
            .map(|a| a.display_string())
            .collect();
        s.push_str(&alts.join(","));
    } else {
        s.push('.');
    }
    s.push('\t');
    match vc.qual {
        Some(q) => s.push_str(&vcf_format_qual(q)),
        None => s.push('.'),
    }
    s.push('\t');
    match &vc.filters {
        None => s.push('.'),
        Some(f) if f.is_empty() => s.push_str("PASS"),
        Some(f) => {
            let mut sorted = f.clone();
            sorted.sort();
            s.push_str(&sorted.join(";"));
        }
    }
    s.push('\t');
    if vc.info.is_empty() {
        s.push('.');
    } else {
        let mut first = true;
        for (k, v) in &vc.info {
            if !first {
                s.push(';');
            }
            first = false;
            s.push_str(k);
            let value = format_info(v);
            if !value.is_empty() {
                s.push('=');
                s.push_str(&value);
            }
        }
    }
    encode_genotype(vc, &mut s)?;
    Ok(s)
}

fn encode_genotype(vc: &VariantContext, s: &mut String) -> Result<(), HcError> {
    let missing = crate::variant::Genotype::no_call(2, None);
    let g = vc.genotype.as_ref().unwrap_or(&missing);
    let ad = g.ad.as_deref().filter(|v| !v.is_empty());
    let pl = g.pl.as_deref().filter(|v| !v.is_empty());
    let dp = g.dp.filter(|&d| d != -1);
    let gq = g.gq.filter(|&q| q != -1);
    let min_dp = g.min_dp;
    let sb = g.sb.as_deref().filter(|v| !v.is_empty());
    // calcVCFGenotypeKeys: GT (the genotype has alleles), then the present keys sorted.
    let mut keys = vec!["GT"];
    if ad.is_some() {
        keys.push("AD");
    }
    if dp.is_some() {
        keys.push("DP");
    }
    if gq.is_some() {
        keys.push("GQ");
    }
    if min_dp.is_some() {
        keys.push("MIN_DP");
    }
    if g.pgt.is_some() {
        keys.push("PGT");
    }
    if g.pid.is_some() {
        keys.push("PID");
    }
    if pl.is_some() {
        keys.push("PL");
    }
    if g.ps.is_some() {
        keys.push("PS");
    }
    if sb.is_some() {
        keys.push("SB");
    }
    s.push('\t');
    s.push_str(&keys.join(":"));
    s.push('\t');
    for (i, a) in g.alleles.iter().enumerate() {
        if i > 0 {
            s.push(if g.phased { '|' } else { '/' });
        }
        match a {
            None => s.push('.'),
            Some(ix) if *ix < vc.alleles.len() => s.push_str(&ix.to_string()),
            Some(ix) => {
                return Err(HcError::Variant(format!(
                    "Allele {} is not an allele in the variant context",
                    ix
                )))
            }
        }
    }
    let mut attrs: Vec<String> = Vec::new();
    if let Some(v) = ad {
        attrs.push(int_list(v));
    }
    if let Some(v) = dp {
        attrs.push(v.to_string());
    }
    if let Some(v) = gq {
        attrs.push(v.min(99).to_string());
    }
    if let Some(v) = min_dp {
        attrs.push(v.to_string());
    }
    if let Some(v) = &g.pgt {
        attrs.push(v.clone());
    }
    if let Some(v) = &g.pid {
        attrs.push(v.clone());
    }
    if let Some(v) = pl {
        attrs.push(int_list(v));
    }
    if let Some(v) = g.ps {
        attrs.push(v.to_string());
    }
    if let Some(v) = sb {
        attrs.push(int_list(v));
    }
    while attrs.last().is_some_and(|a| is_missing_value(a)) {
        attrs.pop();
    }
    for a in &attrs {
        s.push(':');
        s.push_str(a);
    }
    Ok(())
}

/// How the output is written, by the `-O` file name (see [`output_kind`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputKind {
    /// Plain VCF text.
    Vcf,
    /// BGZF-compressed VCF (with a `.tbi` unless the index is turned off).
    Bgzf,
}

/// The output type for an `-O` path as htsjdk and GATK decide it. Port of htsjdk
/// `VariantContextWriterBuilder.determineOutputTypeFromFile` (lines 527-534: a name ending in
/// `.bcf` is BCF, checked first and case-sensitively; then a block-compressed extension,
/// `IOUtil.hasBlockCompressedExtension`, which compares the lower-cased name with
/// `FileExtensions.BLOCK_COMPRESSED` = `.gz`, `.gzip`, `.bgz`, `.bgzf`; then `.vcf`) and of
/// GATK `GATKVariantContextUtils.createVCFWriter` (lines 106-114: any other name is written as
/// plain VCF, with a warning). BCF is not written by rgatk.
pub fn output_kind(path: &Path) -> Result<OutputKind, HcError> {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if name.ends_with(".bcf") {
        return Err(HcError::Usage(
            "BCF output is not supported by rgatk; use .vcf or .vcf.gz".to_owned(),
        ));
    }
    if has_block_compressed_extension(path) {
        Ok(OutputKind::Bgzf)
    } else {
        Ok(OutputKind::Vcf)
    }
}

/// htsjdk `IOUtil.hasBlockCompressedExtension`: the lower-cased file name ends with one of
/// `FileExtensions.BLOCK_COMPRESSED` (`.gz`, `.gzip`, `.bgz`, `.bgzf`).
pub fn has_block_compressed_extension(path: &Path) -> bool {
    let lower = path
        .file_name()
        .map(|n| n.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|e| lower.ends_with(e))
}

/// `java.util.Date.toString()` (`EEE MMM dd HH:mm:ss zzz yyyy`, English names, the zone's
/// abbreviation) for `unix_seconds` in the process's default time zone (`TZ`, else the system
/// zone, as the JVM picks it; UTC when neither is usable), as `rgatk-markdup` does for `@RG DT`.
pub fn java_date_string(unix_seconds: i64) -> String {
    let tz = jiff::tz::TimeZone::system();
    java_date_string_in(unix_seconds, tz)
}

/// [`java_date_string`] in `tz`.
pub fn java_date_string_in(unix_seconds: i64, tz: jiff::tz::TimeZone) -> String {
    let Ok(ts) = jiff::Timestamp::from_second(unix_seconds) else {
        return String::new();
    };
    let dt = tz.to_datetime(ts);
    let info = tz.to_offset_info(ts);
    format!(
        "{} {} {}",
        dt.strftime("%a %b %d %H:%M:%S"),
        info.abbreviation(),
        dt.strftime("%Y")
    )
}

/// The `##GATKCommandLine` header line of `tool` for `command_line`, dated `date` (a
/// [`java_date_string`]): `##GATKCommandLine=<ID=<tool>,CommandLine="<command_line>",
/// Version="rgatk <version>",Date="<date>">`; empty when `command_line` is (the header then has
/// no such line). Double quotes in the command line are escaped as htsjdk's
/// `VCFHeaderLine.escapeQuotes` does.
pub fn gatk_command_line_header(tool: &str, command_line: &str, date: &str) -> String {
    if command_line.is_empty() {
        return String::new();
    }
    let mut escaped = String::with_capacity(command_line.len());
    let mut prev = ' ';
    for c in command_line.chars() {
        if c == '"' && prev != '\\' {
            escaped.push('\\');
        }
        escaped.push(c);
        prev = c;
    }
    format!(
        "##GATKCommandLine=<ID={tool},CommandLine=\"{escaped}\",Version=\"rgatk {}\",\
         Date=\"{date}\">",
        env!("CARGO_PKG_VERSION")
    )
}

/// [`gatk_command_line_header`] dated now.
pub fn gatk_command_line_header_now(tool: &str, command_line: &str) -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    gatk_command_line_header(tool, command_line, &java_date_string(now))
}

/// A new, uniquely named temporary file in `path`'s directory (`.<name>.XXXXXX.tmp`), removed
/// when dropped unless persisted (the pattern of rgatk-markdup's `temp_beside`). A user's
/// existing files are never touched. On Unix it gets the permissions a plain new file would
/// (0o666 minus the umask), not tempfile's 0o600.
fn temp_beside(path: &Path) -> Result<NamedTempFile, HcError> {
    let dir = path
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let prefix = format!(".{name}.");
    let mut builder = tempfile::Builder::new();
    builder.prefix(&prefix).suffix(".tmp");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(std::fs::Permissions::from_mode(0o666));
    }
    builder.tempfile_in(dir).map_err(|e| io_err(path, e))
}

enum Sink {
    Plain(BufWriter<File>),
    Bgzf {
        writer: Box<bgzf::io::Writer<File>>,
        indexer: Box<tabix::index::Indexer>,
        /// The final `.tbi` path and its temporary file; `None` with the index turned off.
        index: Option<(PathBuf, NamedTempFile)>,
    },
    /// BGZF output through the writer pipeline ([`crate::bgzf_pipeline`]): the records are
    /// encoded, compressed and written on its threads, and its writer thread adds them to
    /// `indexer`.
    Pipeline {
        pipeline: Box<RecordPipeline>,
        indexer: Arc<Mutex<tabix::index::Indexer>>,
        /// As for [`Sink::Bgzf`].
        index: Option<(PathBuf, NamedTempFile)>,
        /// The records the encoder is done with, handed back to be dropped on the calling
        /// thread, which made them ([`record_pipeline`]).
        spent: Spent,
    },
}

/// The records the writer pipeline's encoder is done with, in batches of [`SPENT_BATCH`].
type Spent = mpsc::Receiver<Vec<VariantContext>>;

/// How many records the encoder hands back at a time.
const SPENT_BATCH: usize = 256;

/// A record for the writer pipeline, checked against the header on the calling thread, with its
/// span as the index takes it.
struct QueuedRecord {
    vc: VariantContext,
    start: Position,
    end: Position,
}

/// A record's index entry: its contig (an index into the header's contigs) and span.
type IndexKey = (usize, Position, Position);

/// The writer pipeline's index function: an entry and its start and end virtual positions to the
/// indexer.
type AddToIndex =
    Box<dyn FnMut(IndexKey, VirtualPosition, VirtualPosition) -> std::io::Result<()> + Send>;

type RecordPipeline = Pipeline<QueuedRecord, IndexKey, File, AddToIndex>;

/// The writer pipeline for BGZF output with `header` to `file`, on `compressors` compressor
/// threads: its encoder thread writes each record's text ([`encode_record`]), its writer thread
/// adds each record to `indexer`, as [`VcfWriter::write`] does on the calling thread.
///
/// The encoder hands the records back once encoded ([`Spent`]), for the calling thread to drop:
/// a record's memory goes back to the allocator on the thread that allocated it, as it did when
/// the calling thread wrote the records itself. Freed on the encoder thread instead, every block
/// of every record would cross threads (7 per GVCF block record), and allocators serve such frees
/// more slowly than their own thread's: glibc's malloc (Linux) returns a block that the freeing
/// thread's small cache cannot hold to the allocating thread's arena, under that arena's lock
/// for all but the smallest blocks, while the calling thread, which makes a GVCF's block records
/// one after another and no longer frees them, allocates them all through the same arena.
fn record_pipeline(
    file: File,
    compressors: NonZeroUsize,
    header: &VcfHeader,
    indexer: &Arc<Mutex<tabix::index::Indexer>>,
) -> (RecordPipeline, Spent) {
    let names = header.contigs.clone();
    let (spent_tx, spent_rx) = mpsc::channel();
    let mut spent = Vec::with_capacity(SPENT_BATCH);
    let encode = move |r: QueuedRecord| {
        let name = names.get(r.vc.contig).ok_or_else(|| {
            HcError::Internal(format!("contig index {} not in the header", r.vc.contig))
        })?;
        let mut line = encode_record(&r.vc, name)?;
        line.push('\n');
        let key = (r.vc.contig, r.start, r.end);
        spent.push(r.vc);
        if spent.len() >= SPENT_BATCH {
            let records = std::mem::replace(&mut spent, Vec::with_capacity(SPENT_BATCH));
            // The receiver outlives the pipeline (drop order), so this send never fails.
            let _ = spent_tx.send(records);
        }
        Ok((line.into_bytes(), Some(key)))
    };
    let names = header.contigs.clone();
    let indexer = Arc::clone(indexer);
    let add: AddToIndex = Box::new(move |(contig, start, end), from, to| {
        let name = names.get(contig).ok_or_else(|| {
            std::io::Error::other(format!("contig index {contig} not in the header"))
        })?;
        indexer
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .add_record(name, start, end, Chunk::new(from, to))
    });
    (Pipeline::start(file, compressors, encode, add), spent_rx)
}

/// The tabix indexer of a VCF.
fn vcf_indexer() -> tabix::index::Indexer {
    let mut indexer = tabix::index::Indexer::default();
    indexer.set_header(noodles::csi::binning_index::index::header::Builder::vcf().build());
    indexer
}

/// The final `.tbi` path of BGZF output to `path` and its temporary file; `None` without an
/// index.
fn index_files(
    path: &Path,
    create_index: bool,
) -> Result<Option<(PathBuf, NamedTempFile)>, HcError> {
    if !create_index {
        return Ok(None);
    }
    let mut name = path.as_os_str().to_owned();
    name.push(".tbi");
    let index_path = PathBuf::from(name);
    let tmp_index = temp_beside(&index_path)?;
    Ok(Some((index_path, tmp_index)))
}

/// `e` with `path` when it is an I/O error without one (the writer pipeline's).
fn at_path(e: HcError, path: &Path) -> HcError {
    match e {
        HcError::Io { path: p, source } if p.as_os_str().is_empty() => io_err(path, source),
        e => e,
    }
}

/// `vc`'s contig name in `header`, once htsjdk's `VCFEncoder` checks pass
/// (`allowMissingFieldsInHeader` false: an INFO key or filter the header does not declare is an
/// error, with htsjdk's message).
fn checked_name<'h>(header: &'h VcfHeader, vc: &VariantContext) -> Result<&'h str, HcError> {
    let name = header.contigs.get(vc.contig).ok_or_else(|| {
        HcError::Variant(format!(
            "contig index {} is not in the VCF header's dictionary",
            vc.contig
        ))
    })?;
    let missing = |id: &str, field: &str| {
        HcError::Variant(format!(
            "Key {id} found in VariantContext field {field} at {name}:{} but this key isn't \
             defined in the VCFHeader.  We require all VCFs to have complete VCF headers by \
             default.",
            vc.start
        ))
    };
    if let Some(f) = &vc.filters {
        if let Some(f) = f.iter().find(|f| !header.filter_ids.contains(*f)) {
            return Err(missing(f, "FILTER"));
        }
    }
    if let Some(k) = vc.info.keys().find(|k| !header.info_ids.contains(*k)) {
        return Err(missing(k, "INFO"));
    }
    Ok(name)
}

/// `p` as a position of the tabix index.
fn indexable(p: i32) -> Result<Position, HcError> {
    usize::try_from(p)
        .ok()
        .and_then(|p| Position::try_from(p).ok())
        .ok_or_else(|| HcError::Variant(format!("record position {p} cannot be indexed")))
}

/// Writes a VCF to a hidden temporary file beside `path` (`.<name>.XXXXXX.tmp`); [`finish`]
/// moves it (and the index) into place, so an existing output is replaced only by a complete one
/// and a failed, cancelled or panicking run leaves nothing behind (dropping the writer removes
/// the temporary files). An `-O` that exists and is not a regular file (`/dev/stdout`, a named
/// pipe) cannot be replaced by a rename and is written directly.
///
/// The type follows the name ([`output_kind`]): plain text, or BGZF with the `.tbi` tabix index
/// GATK's `--create-output-variant-index` writes beside it (`<output>.tbi`). GATK's Tribble
/// `.idx` for a plain `.vcf` is not written. BGZF output may be encoded, compressed and written on
/// threads of its own ([`VcfWriter::create_with_threads`]); the files are the same.
///
/// [`finish`]: VcfWriter::finish
pub struct VcfWriter {
    path: PathBuf,
    header: VcfHeader,
    /// Declared before `tmp`: dropped first, so a pipeline's threads are joined before the
    /// temporary file goes.
    sink: Sink,
    /// The temporary file to move into place; `None` when `path` is not a regular file (a
    /// device or pipe such as `/dev/stdout`), which is written directly.
    tmp: Option<NamedTempFile>,
}

fn io_err(path: &Path, source: std::io::Error) -> HcError {
    HcError::Io {
        path: path.to_owned(),
        source,
    }
}

impl VcfWriter {
    /// Creates the temporary file and writes the header; BGZF output gets its index.
    pub fn create(path: &Path, header: VcfHeader) -> Result<VcfWriter, HcError> {
        VcfWriter::create_with(path, header, true)
    }

    /// [`VcfWriter::create`], with `create_index` false for no `.tbi`
    /// (`--create-output-variant-index false`).
    pub fn create_with(
        path: &Path,
        header: VcfHeader,
        create_index: bool,
    ) -> Result<VcfWriter, HcError> {
        VcfWriter::create_with_threads(path, header, create_index, 0)
    }

    /// [`VcfWriter::create_with`]; BGZF output with `writer_threads` of at least 1 goes through
    /// the writer pipeline ([`crate::bgzf_pipeline`]): the records are encoded on an encoder
    /// thread, compressed on `writer_threads` compressor threads and written, and indexed, on a
    /// writer thread, the same bytes as on the calling thread. With 0, and for plain VCF output
    /// always, everything is written on the calling thread.
    pub fn create_with_threads(
        path: &Path,
        header: VcfHeader,
        create_index: bool,
        writer_threads: usize,
    ) -> Result<VcfWriter, HcError> {
        let kind = output_kind(path)?;
        let direct = std::fs::metadata(path).is_ok_and(|m| !m.is_file());
        let (tmp, file) = if direct {
            let file = File::options()
                .write(true)
                .open(path)
                .map_err(|e| io_err(path, e))?;
            (None, file)
        } else {
            let tmp = temp_beside(path)?;
            let file = tmp.reopen().map_err(|e| io_err(path, e))?;
            (Some(tmp), file)
        };
        let text = header.text();
        let sink = match (kind, NonZeroUsize::new(writer_threads)) {
            (OutputKind::Bgzf, None) => {
                let mut writer = Box::new(bgzf::io::Writer::new(file));
                writer
                    .write_all(text.as_bytes())
                    .map_err(|e| io_err(path, e))?;
                Sink::Bgzf {
                    writer,
                    indexer: Box::new(vcf_indexer()),
                    index: index_files(path, create_index)?,
                }
            }
            (OutputKind::Bgzf, Some(compressors)) => {
                let indexer = Arc::new(Mutex::new(vcf_indexer()));
                let (pipeline, spent) = record_pipeline(file, compressors, &header, &indexer);
                let mut pipeline = Box::new(pipeline);
                pipeline
                    .push_bytes(text.into_bytes())
                    .map_err(|e| at_path(e, path))?;
                Sink::Pipeline {
                    pipeline,
                    indexer,
                    index: index_files(path, create_index)?,
                    spent,
                }
            }
            (OutputKind::Vcf, _) => {
                let mut w = BufWriter::new(file);
                w.write_all(text.as_bytes()).map_err(|e| io_err(path, e))?;
                Sink::Plain(w)
            }
        };
        Ok(VcfWriter {
            path: path.to_owned(),
            header,
            sink,
            tmp,
        })
    }

    /// Encodes and writes one record (`VCFEncoder` with `allowMissingFieldsInHeader` false: an
    /// INFO key or filter the header does not declare is an error, with htsjdk's message). The
    /// `.tbi` indexes it over `vc.start..=vc.end`, as htsjdk's on-the-fly index uses
    /// `getEnd()`: for a GVCF block record `end` is its INFO `END`. Through the writer pipeline
    /// the record is cloned ([`VcfWriter::write_owned`]).
    pub fn write(&mut self, vc: &VariantContext) -> Result<(), HcError> {
        if matches!(self.sink, Sink::Pipeline { .. }) {
            return self.write_owned(vc.clone());
        }
        self.write_now(vc)
    }

    /// [`VcfWriter::write`] for a record the writer may keep. Through the writer pipeline the
    /// header checks (contig, FILTER and INFO keys) and the index's check of the positions run
    /// here, and the record is encoded, written and indexed on the pipeline's threads: an error
    /// there (an allele the record lacks, an I/O error, the indexer's) is returned by a later
    /// write, by [`VcfWriter::finish`] or by [`VcfWriter::abort`].
    pub fn write_owned(&mut self, vc: VariantContext) -> Result<(), HcError> {
        let Sink::Pipeline {
            pipeline, spent, ..
        } = &mut self.sink
        else {
            return self.write_now(&vc);
        };
        // The records encoded so far are dropped here, where they were made.
        while let Ok(records) = spent.try_recv() {
            drop(records);
        }
        let name = checked_name(&self.header, &vc)?;
        let (start, end) = match (indexable(vc.start), indexable(vc.end)) {
            (Ok(start), Ok(end)) => (start, end),
            (Err(e), _) | (_, Err(e)) => {
                // On the calling thread the record is encoded first: its error comes first.
                encode_record(&vc, name)?;
                return Err(e);
            }
        };
        pipeline
            .push(QueuedRecord { vc, start, end })
            .map_err(|e| at_path(e, &self.path))
    }

    /// [`VcfWriter::write`] on the calling thread.
    fn write_now(&mut self, vc: &VariantContext) -> Result<(), HcError> {
        let name = checked_name(&self.header, vc)?;
        let mut line = encode_record(vc, name)?;
        line.push('\n');
        match &mut self.sink {
            Sink::Plain(w) => w
                .write_all(line.as_bytes())
                .map_err(|e| io_err(&self.path, e)),
            Sink::Bgzf {
                writer, indexer, ..
            } => {
                let start = writer.virtual_position();
                writer
                    .write_all(line.as_bytes())
                    .map_err(|e| io_err(&self.path, e))?;
                let end = writer.virtual_position();
                indexer
                    .add_record(
                        name,
                        indexable(vc.start)?,
                        indexable(vc.end)?,
                        Chunk::new(start, end),
                    )
                    .map_err(|e| io_err(&self.path, e))
            }
            Sink::Pipeline { .. } => Err(HcError::Internal(
                "a record for the writer pipeline was written on the calling thread".into(),
            )),
        }
    }

    /// Completes the file (for BGZF the EOF block and the `.tbi`) and moves it into place: the
    /// index first, the VCF last. Through the writer pipeline, the pipeline's first error (in
    /// record order) is returned instead, and nothing is moved.
    pub fn finish(self) -> Result<(), HcError> {
        let VcfWriter {
            path, sink, tmp, ..
        } = self;
        let index = match sink {
            Sink::Plain(mut w) => {
                w.flush().map_err(|e| io_err(&path, e))?;
                None
            }
            Sink::Bgzf {
                writer,
                indexer,
                index,
            } => {
                (*writer).finish().map_err(|e| io_err(&path, e))?;
                match index {
                    Some((index_path, tmp_index)) => {
                        tabix::fs::write(tmp_index.path(), &indexer.build())
                            .map_err(|e| io_err(&index_path, e))?;
                        Some((index_path, tmp_index))
                    }
                    None => None,
                }
            }
            Sink::Pipeline {
                pipeline,
                indexer,
                index,
                ..
            } => {
                // The file is complete and every record indexed once the threads are joined.
                drop((*pipeline).finish().map_err(|e| at_path(e, &path))?);
                match index {
                    Some((index_path, tmp_index)) => {
                        let indexer = std::mem::take(
                            &mut *indexer.lock().unwrap_or_else(PoisonError::into_inner),
                        );
                        tabix::fs::write(tmp_index.path(), &indexer.build())
                            .map_err(|e| io_err(&index_path, e))?;
                        Some((index_path, tmp_index))
                    }
                    None => None,
                }
            }
        };
        let mut moved_index = None;
        if let Some((index_path, tmp_index)) = index {
            tmp_index
                .persist(&index_path)
                .map_err(|e| io_err(&index_path, e.error))?;
            moved_index = Some(index_path);
        }
        if let Some(tmp) = tmp {
            if let Err(e) = tmp.persist(&path) {
                if let Some(p) = moved_index {
                    let _ = std::fs::remove_file(p);
                }
                return Err(io_err(&path, e.error));
            }
        }
        Ok(())
    }

    /// Gives up the output: the temporary files are removed and nothing is moved into place.
    /// Through the writer pipeline, the records written so far are still encoded, written and
    /// indexed first (to the temporary file) and the pipeline's first error among them is
    /// returned; None on the calling thread, whose errors were all returned already.
    pub fn abort(self) -> Option<HcError> {
        let VcfWriter {
            path, sink, tmp, ..
        } = self;
        let error = match sink {
            Sink::Pipeline { pipeline, .. } => (*pipeline).abort().map(|e| at_path(e, &path)),
            sink => {
                drop(sink);
                None
            }
        };
        drop(tmp);
        error
    }
}

/// A HaplotypeCaller run's output file, VCF or GVCF (`HaplotypeCaller.onTraversalStart`): the
/// header from the **reads** header's sequence dictionary (`getHeaderForReads()
/// .getSequenceDictionary()`) and sample, then records whose contig indices (into the reference
/// dictionary) are mapped to the header's.
pub struct RecordOutput {
    writer: VcfWriter,
    /// Reference-dictionary contig index → the header's (reads dictionary) index.
    contig_map: Vec<Option<usize>>,
    records: usize,
}

impl RecordOutput {
    /// Creates the output beside `path` (BGZF with a `.tbi` for a block-compressed extension
    /// unless `create_index` is false; moved into place by [`RecordOutput::finish`]) and writes
    /// the header `header(dict, sample, command_line_line)` builds from the reads dictionary, the
    /// first sample and the `##GATKCommandLine` line (dated now; empty for an empty
    /// `command_line`). `reference_names` are the reference dictionary's contig names, in order.
    /// `command_line` None (`--add-output-vcf-command-line false`) leaves out the `##source` and
    /// `##GATKCommandLine` lines. BGZF output with `writer_threads` of at least 1 is written
    /// through the writer pipeline with that many compressor threads
    /// ([`VcfWriter::create_with_threads`]).
    pub fn create(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        command_line: Option<&str>,
        create_index: bool,
        writer_threads: usize,
        header: impl FnOnce(&[(String, u64)], &str, &str) -> VcfHeader,
    ) -> Result<RecordOutput, HcError> {
        let samples = samples_from_header(reads_header);
        let sample = samples
            .first()
            .ok_or_else(|| HcError::Variant("the reads header names no sample".into()))?;
        let dict: Vec<(String, u64)> = reads_header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| {
                (
                    String::from_utf8_lossy(name).into_owned(),
                    usize::from(rs.length()) as u64,
                )
            })
            .collect();
        let contig_map = reference_names
            .iter()
            .map(|n| dict.iter().position(|(d, _)| d == n))
            .collect();
        let mut vcf_header = header(
            &dict,
            sample,
            &gatk_command_line_header_now("HaplotypeCaller", command_line.unwrap_or("")),
        );
        use sam::header::record::value::map::reference_sequence::tag::ASSEMBLY_ID;
        let assemblies: Vec<Option<String>> = reads_header
            .reference_sequences()
            .values()
            .map(|rs| {
                rs.other_fields()
                    .get(&ASSEMBLY_ID)
                    .map(|v| String::from_utf8_lossy(v.as_ref()).into_owned())
            })
            .collect();
        vcf_header = vcf_header.with_contig_assemblies(&assemblies);
        if command_line.is_none() {
            vcf_header = vcf_header.without_tool_lines();
        }
        Ok(RecordOutput {
            writer: VcfWriter::create_with_threads(path, vcf_header, create_index, writer_threads)?,
            contig_map,
            records: 0,
        })
    }

    /// Writes `records`, in order. Through the writer pipeline an error of an earlier record may
    /// come from here, or from [`RecordOutput::finish`] or [`RecordOutput::abort`].
    pub fn write(&mut self, records: Vec<VariantContext>) -> Result<(), HcError> {
        for mut vc in records {
            vc.contig = self
                .contig_map
                .get(vc.contig)
                .copied()
                .flatten()
                .ok_or_else(|| {
                    HcError::Variant(format!(
                        "contig index {} of a record is not in the reads dictionary",
                        vc.contig
                    ))
                })?;
            self.writer.write_owned(vc)?;
            self.records += 1;
        }
        Ok(())
    }

    /// Flushes the file (and writes the `.tbi` of a `.gz`); the number of records written.
    pub fn finish(self) -> Result<usize, HcError> {
        self.writer.finish()?;
        Ok(self.records)
    }

    /// Gives up the output after a failed run ([`VcfWriter::abort`]): the writer pipeline's first
    /// error, if any. It concerns a record written before whatever ended the run, so it is the
    /// run's error.
    pub fn abort(self) -> Option<HcError> {
        self.writer.abort()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::{Allele, Genotype};

    #[test]
    fn contig_line_quotes_like_htsjdk() {
        assert_eq!(
            contig_header_line("chr1", 3000, None),
            "##contig=<ID=chr1,length=3000>"
        );
        assert_eq!(
            contig_header_line("17", 4200, Some("NCBI37")),
            "##contig=<ID=17,length=4200,assembly=NCBI37>"
        );
        assert_eq!(
            contig_header_line("chr2", 1500, Some("GRCh37 alt, v2")),
            "##contig=<ID=chr2,length=1500,assembly=\"GRCh37 alt, v2\">"
        );
        assert_eq!(
            contig_header_line("c", 1, Some("a \"b\"")),
            "##contig=<ID=c,length=1,assembly=\"a \\\"b\\\"\">"
        );
        assert_eq!(
            contig_header_line("c", 1, Some("\"x y")),
            "##contig=<ID=c,length=1,assembly=\"\"x y\">"
        );
    }

    /// The writer pipeline's encoder hands the records back to be dropped by the calling thread,
    /// in order, in batches of [`SPENT_BATCH`]; the records of a last, partial batch are dropped
    /// with the encoder.
    #[test]
    fn the_encoder_hands_the_records_back() {
        let dict = vec![("c1".to_owned(), 1_000_000)];
        let header = VcfHeader::haplotype_caller(&dict, "s1", "", "");
        let dir = tempfile::tempdir().unwrap();
        let file = File::create(dir.path().join("o.vcf.gz")).unwrap();
        let indexer = Arc::new(Mutex::new(vcf_indexer()));
        let one = NonZeroUsize::new(1).unwrap();
        let (mut pipeline, spent) = record_pipeline(file, one, &header, &indexer);
        let records = 2 * SPENT_BATCH as i32 + 10;
        for pos in 1..=records {
            let alleles = vec![
                Allele::create(b"A", true).unwrap(),
                Allele::create(b"G", false).unwrap(),
            ];
            let mut vc = VariantContext::new(0, pos, pos, alleles).unwrap();
            vc.genotype = Some(Genotype {
                alleles: vec![Some(0), Some(1)],
                ..Genotype::default()
            });
            let at = indexable(pos).unwrap();
            let queued = QueuedRecord {
                vc,
                start: at,
                end: at,
            };
            pipeline.push(queued).unwrap();
        }
        let (_file, _index) = pipeline.finish().unwrap();
        let batches: Vec<Vec<VariantContext>> = spent.try_iter().collect();
        let sizes: Vec<usize> = batches.iter().map(Vec::len).collect();
        assert_eq!(sizes, [SPENT_BATCH, SPENT_BATCH]);
        let starts: Vec<i32> = batches.iter().flatten().map(|vc| vc.start).collect();
        assert_eq!(starts, (1..=2 * SPENT_BATCH as i32).collect::<Vec<_>>());
    }
}
