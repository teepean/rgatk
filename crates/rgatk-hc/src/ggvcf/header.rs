// Ported from GATK 4.6.2.0 GenotypeGVCFsEngine.java (setupVCFWriter), GATKTool.java
// (getDefaultToolVCFHeaderLines) and GATKVCFHeaderLines.java (Copyright Broad Institute, Inc.;
// Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE), and from htsjdk 4.2.0 VCFHeader.java,
// VCFHeaderLine.java, VCFContigHeaderLine.java, VCFCompoundHeaderLine.java and
// AbstractVCFCodec.java (parseHeaderFromLines) (MIT licence, Copyright (c) The Broad Institute).
// Changes: translated to Rust by rgatk contributors, 2026.

//! The gVCF's header as GenotypeGVCFs reads it ([`InputHeader`]) and the header GATK writes from
//! it ([`output_header`], recon §10).

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use crate::error::HcError;
use crate::vcf_out::VcfHeader;

/// The `Type` of an `##INFO` line (`VCFHeaderLineType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InfoType {
    Integer,
    Float,
    Flag,
    Character,
    String,
}

impl InfoType {
    fn parse(s: &str) -> Option<InfoType> {
        Some(match s {
            "Integer" => InfoType::Integer,
            "Float" => InfoType::Float,
            "Flag" => InfoType::Flag,
            "Character" => InfoType::Character,
            "String" => InfoType::String,
            _ => return None,
        })
    }
}

/// The input gVCF's header.
#[derive(Clone, Debug, PartialEq)]
pub struct InputHeader {
    /// The gVCF's path (named in decoding errors).
    pub path: PathBuf,
    /// Every `##` line that has an `=`, except `##fileformat`, in input order
    /// (`VCFHeader.getMetaDataInInputOrder` without the version line): verbatim, but for the
    /// standard FORMAT and INFO lines htsjdk repairs ([`repaired`]).
    pub meta: Vec<String>,
    /// The `##contig` lines' IDs and lengths in input order (0: no `length`); the first line of a
    /// duplicated ID wins, as in htsjdk's `contigMetaData`. Record contigs index this list.
    pub contigs: Vec<(String, u64)>,
    /// The `##INFO` lines' types by ID; the first line of a duplicated ID wins.
    pub info_types: HashMap<String, InfoType>,
    /// The one sample of the `#CHROM` line.
    pub sample: String,
}

/// The texts of the lines GATK's `setupVCFWriter` adds to the input's
/// (`GenotypeGVCFsEngine.java:394-421`): the non-raw descriptions of the standard annotations, the
/// genotyping engine's INFO lines, `MLEAC`, `MLEAF`, FORMAT `RGQ`, INFO `DP` and FILTER `LowQual`.
/// Captured from GATK's output on a gVCF with no other header lines (`header_bare`), in its
/// sorted order.
pub const GGVCF_ADDED_LINES: &[&str] = &[
    r#"##FILTER=<ID=LowQual,Description="Low quality">"#,
    r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"#,
    r#"##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description="Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)">"#,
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

/// htsjdk's `VCFStandardHeaderLines`: the FORMAT and INFO lines a codec puts in place of the input's
/// line for the same ID.
const STANDARD_LINES: &[&str] = &[
    r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#,
    r#"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">"#,
    r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">"#,
    r#"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">"#,
    r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"#,
    r#"##FORMAT=<ID=FT,Number=.,Type=String,Description="Genotype-level filter">"#,
    r#"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phasing set (typically the position of the first variant in the set)">"#,
    r#"##FORMAT=<ID=PQ,Number=1,Type=Float,Description="Read-backed phasing quality">"#,
    r#"##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">"#,
    r#"##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP Membership">"#,
    r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">"#,
    r#"##INFO=<ID=SB,Number=1,Type=Float,Description="Strand Bias">"#,
    r#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes, for each ALT allele, in the same order as listed">"#,
    r#"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">"#,
    r#"##INFO=<ID=MQ0,Number=1,Type=Integer,Description="Total Mapping Quality Zero Reads">"#,
    r#"##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS Mapping Quality">"#,
    r#"##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic event">"#,
];

/// `VCFStandardHeaderLines.Standards.repair`: the standard line for this line's ID when the
/// `Number` or the `Type` differs; a different description alone is kept.
fn repaired(line: &str) -> &str {
    let parts = |l| -> Option<(String, String, String, String)> {
        let (key, value) = str::strip_prefix(l, "##")?.split_once('=')?;
        if key != "FORMAT" && key != "INFO" {
            return None;
        }
        let fields = structured_fields(value)?;
        let get = |k| field(&fields, k).map(str::to_owned);
        Some((key.to_owned(), get("ID")?, get("Number")?, get("Type")?))
    };
    let Some((key, id, number, ty)) = parts(line) else {
        return line;
    };
    for standard in STANDARD_LINES {
        if let Some((k, i, n, t)) = parts(standard) {
            if k == key && i == id {
                return if n == number && t == ty {
                    line
                } else {
                    standard
                };
            }
        }
    }
    line
}

/// The `#CHROM` line's fixed columns.
const CHROM_COLUMNS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];

/// The `key=value` pairs inside the `<…>` of a structured header line's value, split on commas
/// outside double quotes (a `\"` inside quotes does not end them), quotes kept.
fn structured_fields(value: &str) -> Option<Vec<(&str, &str)>> {
    let body = value.strip_prefix('<')?.strip_suffix('>')?;
    let mut out = Vec::new();
    let (mut start, mut quoted, mut escaped) = (0, false, false);
    let bytes = body.as_bytes();
    for i in 0..=bytes.len() {
        let b = bytes.get(i).copied();
        if escaped {
            escaped = false;
            continue;
        }
        match b {
            Some(b'\\') if quoted => escaped = true,
            Some(b'"') => quoted = !quoted,
            Some(b',') | None if !quoted => {
                let field = &body[start..i];
                let (k, v) = field.split_once('=').unwrap_or((field, ""));
                out.push((k, v));
                start = i + 1;
            }
            _ => {}
        }
    }
    Some(out)
}

fn field<'a>(fields: &[(&str, &'a str)], key: &str) -> Option<&'a str> {
    fields.iter().find(|(k, _)| *k == key).map(|(_, v)| *v)
}

impl InputHeader {
    /// Parses the header `lines` of the gVCF at `path` (every line up to and including the
    /// `#CHROM` line, without line ends), as htsjdk's `AbstractVCFCodec.parseHeaderFromLines`
    /// reads the parts GenotypeGVCFs uses. A header naming other than one sample is
    /// [`HcError::GvcfSamples`].
    pub fn parse(path: &Path, lines: &[String]) -> Result<InputHeader, HcError> {
        let err = |line: usize, message: String| HcError::VcfInput {
            path: path.to_path_buf(),
            line: line as u64 + 1,
            message,
        };
        let Some((chrom, meta_lines)) = lines.split_last() else {
            return Err(err(0, "there is no #CHROM header line".into()));
        };
        if !chrom.starts_with("#CHROM") {
            return Err(err(
                lines.len() - 1,
                "the header ends without a #CHROM line".into(),
            ));
        }
        let mut meta = Vec::new();
        let mut contigs: Vec<(String, u64)> = Vec::new();
        let mut info_types = HashMap::new();
        for (i, line) in meta_lines.iter().enumerate() {
            let line = repaired(line);
            let Some(text) = line.strip_prefix("##") else {
                return Err(err(i, format!("a header line that is not ##: {line}")));
            };
            let Some((key, value)) = text.split_once('=') else {
                continue;
            };
            if key == "fileformat" {
                continue;
            }
            meta.push(line.to_owned());
            if key != "INFO" && key != "contig" {
                continue;
            }
            let fields = structured_fields(value)
                .ok_or_else(|| err(i, format!("a malformed {key} header line: {line}")))?;
            let id = field(&fields, "ID")
                .ok_or_else(|| err(i, format!("a {key} header line without an ID: {line}")))?;
            if key == "INFO" {
                let ty = field(&fields, "Type")
                    .and_then(InfoType::parse)
                    .ok_or_else(|| {
                        err(
                            i,
                            format!("an INFO header line without a valid Type: {line}"),
                        )
                    })?;
                info_types.entry(id.to_owned()).or_insert(ty);
            } else if !contigs.iter().any(|(c, _)| c == id) {
                let length = match field(&fields, "length") {
                    None => 0,
                    Some(l) => l.parse::<u64>().map_err(|_| {
                        err(i, format!("a contig header line with a bad length: {line}"))
                    })?,
                };
                contigs.push((id.to_owned(), length));
            }
        }
        let columns: Vec<&str> = chrom.split('\t').collect();
        if columns.len() < CHROM_COLUMNS.len() || columns[..CHROM_COLUMNS.len()] != CHROM_COLUMNS {
            return Err(err(
                lines.len() - 1,
                format!("the #CHROM line does not have the required columns: {chrom}"),
            ));
        }
        let samples: Vec<String> = match columns.get(CHROM_COLUMNS.len()) {
            None => Vec::new(),
            Some(&"FORMAT") => columns[CHROM_COLUMNS.len() + 1..]
                .iter()
                .map(|s| (*s).to_owned())
                .collect(),
            Some(other) => {
                return Err(err(
                    lines.len() - 1,
                    format!("the #CHROM line has {other} where FORMAT belongs"),
                ))
            }
        };
        if samples.len() != 1 {
            return Err(HcError::GvcfSamples { samples });
        }
        Ok(InputHeader {
            path: path.to_path_buf(),
            meta,
            contigs,
            info_types,
            sample: samples.into_iter().next().unwrap_or_default(),
        })
    }
}

/// Java's `String.compareTo`: UTF-16 code units, lexicographically.
fn java_compare(a: &str, b: &str) -> Ordering {
    if a.is_ascii() && b.is_ascii() {
        return a.cmp(b);
    }
    a.encode_utf16().cmp(b.encode_utf16())
}

/// The header GenotypeGVCFs writes for `input` (`GenotypeGVCFsEngine.setupVCFWriter`; recon §10):
/// - the input's meta lines, without `##GVCFBlock*` (lines whose key starts `GVCFBlock`);
/// - with `tool_lines` (`--add-output-vcf-command-line`, GATK's default tool lines),
///   `##source=GenotypeGVCFs` and `command_line_line` (the run's
///   `##GATKCommandLine=<ID=GenotypeGVCFs,…>`; none when empty);
/// - [`GGVCF_ADDED_LINES`];
/// - deduplicated by identical text and sorted by the text after `##` as `String.compareTo`
///   orders it (htsjdk's `TreeSet` of `VCFHeaderLine`s), except that `##contig` lines keep input
///   order among themselves at the place `contig=` sorts (`VCFContigHeaderLine.compareTo`);
/// - `##fileformat=VCFv4.2` first and the `#CHROM` line naming the sample last.
pub fn output_header(input: &InputHeader, tool_lines: bool, command_line_line: &str) -> VcfHeader {
    let mut candidates: Vec<&str> = input
        .meta
        .iter()
        .map(String::as_str)
        .filter(|l| !l.starts_with("##GVCFBlock"))
        .collect();
    if tool_lines {
        candidates.push("##source=GenotypeGVCFs");
        if !command_line_line.is_empty() {
            candidates.push(command_line_line);
        }
    }
    candidates.extend(GGVCF_ADDED_LINES.iter().copied());
    let mut seen = HashSet::with_capacity(candidates.len());
    let mut unique: Vec<&str> = candidates.into_iter().filter(|l| seen.insert(*l)).collect();
    // Contig lines share the sort text `contig=`, and keep their input (insertion) order: the
    // sort is stable. No other line's text starts `contig=`, so the block's place is well defined.
    fn sort_text(l: &str) -> &str {
        let text = &l[2..];
        if text.starts_with("contig=") {
            "contig="
        } else {
            text
        }
    }
    unique.sort_by(|a, b| java_compare(sort_text(a), sort_text(b)));
    let mut lines = Vec::with_capacity(unique.len() + 2);
    lines.push("##fileformat=VCFv4.2".to_owned());
    lines.extend(unique.into_iter().map(str::to_owned));
    lines.push(format!(
        "{}\tFORMAT\t{}",
        CHROM_COLUMNS.join("\t"),
        input.sample
    ));
    VcfHeader::from_lines(
        lines,
        input.contigs.iter().map(|(n, _)| n.clone()).collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// GATK 4.6.2.0 on its own `gvcf.basepairResolution.gvcf` (`Number=.` for AD) writes one AD
    /// line, `Number=R`; a line that differs from the standard only in its description is kept.
    #[test]
    fn standard_lines_are_repaired_on_reading() {
        let ad = "Allelic depths for the ref and alt alleles in the order listed";
        let lines = [
            "##fileformat=VCFv4.1".to_owned(),
            format!("##FORMAT=<ID=AD,Number=.,Type=Integer,Description=\"{ad}\">"),
            "##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"old\">".to_owned(),
            "##FORMAT=<ID=XX,Number=.,Type=Integer,Description=\"not standard\">".to_owned(),
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"another text\">".to_owned(),
            "##INFO=<ID=MQ,Number=1,Type=Integer,Description=\"x\">".to_owned(),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS".to_owned(),
        ];
        let header = InputHeader::parse(Path::new("x.g.vcf"), &lines).unwrap();
        assert_eq!(
            header.meta,
            [
                format!("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"{ad}\">").as_str(),
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
                "##FORMAT=<ID=XX,Number=.,Type=Integer,Description=\"not standard\">",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"another text\">",
                "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
            ]
        );
        assert_eq!(header.info_types["MQ"], InfoType::Float);
    }
}
