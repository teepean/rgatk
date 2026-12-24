// Ported from GATK 4.6.2.0 GenotypeGVCFsEngine.java (setupVCFWriter), GATKTool.java
// (getDefaultToolVCFHeaderLines) and GATKVCFHeaderLines.java (Copyright Broad Institute, Inc.;
// Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE), and from htsjdk 4.2.0 VCFHeader.java,
// VCFHeaderLine.java, VCFContigHeaderLine.java, VCFCompoundHeaderLine.java and
// AbstractVCFCodec.java (parseHeaderFromLines), VCFHeaderLineTranslator.java (VCF4Parser),
// VCFSimpleHeaderLine.java and VCFStandardHeaderLines.java (MIT licence, Copyright (c) The Broad Institute).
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
    /// (`VCFHeader.getMetaDataInInputOrder` without the version line), as htsjdk writes them
    /// ([`read_line`]).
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

/// The `key=value` pairs of a structured header line, quotes and escapes resolved.
type Fields = Vec<(String, String)>;

/// htsjdk's `VCF4Parser.parseLine` on a structured line's value (`<...>`): a character machine
/// with its quirks kept (outside quotes `<` and `>` are dropped; a comma inside unquoted brackets
/// ends the value, and a later value for the same key replaces the earlier one).
fn parse_fields(value: &str) -> Result<Fields, String> {
    fn put(out: &mut Fields, key: &str, text: &str) {
        let text = java_trim(text).to_owned();
        match out.iter_mut().find(|(k, _)| k == key) {
            Some((_, v)) => *v = text,
            None => out.push((key.to_owned(), text)),
        }
    }
    let mut out = Fields::new();
    let (mut key, mut text) = (String::new(), String::new());
    let (mut quoted, mut escaped) = (false, false);
    let last = value.chars().count().saturating_sub(1);
    for (i, c) in value.chars().enumerate() {
        if c == '"' {
            if escaped {
                text.push(c);
                escaped = false;
            } else {
                quoted = !quoted;
            }
        } else if quoted {
            if escaped {
                if c != '\\' {
                    text.push('\\');
                }
                text.push(c);
                escaped = false;
            } else if c == '\\' {
                escaped = true;
            } else {
                text.push(c);
            }
        } else {
            escaped = false;
            match c {
                '<' if i == 0 => {}
                '<' | '>' => {
                    if i == last {
                        put(&mut out, &key, &text);
                    }
                }
                '=' => {
                    key = java_trim(&text).to_owned();
                    text.clear();
                }
                ',' => {
                    put(&mut out, &key, &text);
                    text.clear();
                }
                _ => text.push(c),
            }
        }
    }
    if quoted {
        return Err("an unclosed quote".into());
    }
    Ok(out)
}

/// Java's `String.trim`.
fn java_trim(s: &str) -> &str {
    s.trim_matches(|c| c <= ' ')
}

/// `VCF4Parser`'s check of the tags against the order a line type expects.
fn check_tag_order(fields: &Fields, expected: &[&str]) -> Result<(), String> {
    if fields.is_empty() {
        return Err("no tags".into());
    }
    match fields.iter().zip(expected).find(|((k, _), e)| k != *e) {
        Some(((k, _), e)) => Err(format!("the tag {k} where {e} belongs")),
        None => Ok(()),
    }
}

/// `VCFHeaderLine.toStringEncoding`: the text htsjdk writes for the fields.
fn encode_fields(key: &str, fields: &Fields) -> String {
    let fields: Vec<String> = fields
        .iter()
        .map(|(k, v)| {
            let quote = v.contains([',', ' '])
                || matches!(k.as_str(), "Description" | "Source" | "Version");
            if quote {
                format!("{k}=\"{}\"", escape_quotes(v))
            } else {
                format!("{k}={v}")
            }
        })
        .collect();
    format!("##{key}=<{}>", fields.join(","))
}

/// `VCFHeaderLine.escapeQuotes`, Java's `replaceAll("([^\\\\])\"", "$1\\\\\"")`: a quote is
/// escaped unless a backslash, the start or a quote just escaped comes before it.
fn escape_quotes(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    let mut chars = value.chars().peekable();
    while let Some(c) = chars.next() {
        out.push(c);
        if c != '\\' && chars.next_if_eq(&'"').is_some() {
            out.push_str("\\\"");
        }
    }
    out
}

/// A FORMAT or INFO line as `VCFCompoundHeaderLine` reads it: ID, Number, Type, Description and,
/// from VCF 4.2 on, Source and Version; other tags are dropped. A Flag's fixed Number becomes 0.
fn compound_fields(key: &str, fields: &Fields, keep_source: bool) -> Result<Fields, String> {
    check_tag_order(fields, &["ID", "Number", "Type", "Description"])?;
    let get = |k: &str| field(fields, k).ok_or_else(|| format!("no {k}"));
    let (id, number, ty) = (get("ID")?, get("Number")?, get("Type")?);
    let flag = match InfoType::parse(ty) {
        None => return Err(format!("no valid Type: {ty}")),
        Some(InfoType::Flag) if key == "FORMAT" => return Err("the Type Flag in FORMAT".into()),
        Some(t) => t == InfoType::Flag,
    };
    let number = match number {
        "A" | "R" | "G" | "." => number.to_owned(),
        n => match n.parse::<i32>() {
            Ok(n) if n > 0 || (n == 0 && flag) => if flag { 0 } else { n }.to_string(),
            _ => return Err(format!("a bad Number: {n}")),
        },
    };
    check_id(id)?;
    let mut out: Fields = vec![
        ("ID".into(), id.into()),
        ("Number".into(), number),
        ("Type".into(), ty.into()),
        ("Description".into(), get("Description")?.into()),
    ];
    for k in ["Source", "Version"] {
        if let (true, Some(v)) = (keep_source, field(fields, k)) {
            out.push((k.into(), v.into()));
        }
    }
    Ok(out)
}

fn check_id(id: &str) -> Result<(), String> {
    if id.contains(['<', '>', '=']) {
        return Err(format!("a bad ID: {id}"));
    }
    Ok(())
}

/// The `##key=value` line as htsjdk's codec holds and writes it, with its fields when it is a
/// structured line (`AbstractVCFCodec.parseHeaderFromLines`, then
/// `VCFStandardHeaderLines.repairStandardHeaderLines`: a standard FORMAT or INFO line whose
/// Number or Type is not the standard one is replaced; a different description alone is kept).
/// `minor` is the file's VCF 4 minor version.
fn read_line(key: &str, value: &str, minor: u32) -> Result<(String, Fields), String> {
    // PEDIGREE is structured from VCF 4.3 on. Any other key is kept as it is.
    let structured = matches!(
        key,
        "INFO" | "FORMAT" | "FILTER" | "contig" | "ALT" | "META" | "SAMPLE"
    ) || (key == "PEDIGREE" && minor >= 3);
    // The codec tells these by their start, `##INFO=<` and so on.
    if !structured || !value.starts_with('<') {
        return Ok((format!("##{key}={value}"), Fields::new()));
    }
    let mut fields = parse_fields(value)?;
    match key {
        "INFO" | "FORMAT" => {
            fields = compound_fields(key, &fields, minor >= 2)?;
            let get = |fields: &Fields, k| field(fields, k).map(str::to_owned);
            for standard in STANDARD_LINES {
                let Some(value) = standard
                    .strip_prefix("##")
                    .and_then(|l| l.strip_prefix(key))
                    .and_then(|l| l.strip_prefix('='))
                else {
                    continue;
                };
                let standard_fields = parse_fields(value)?;
                if get(&standard_fields, "ID") == get(&fields, "ID")
                    && ["Number", "Type"]
                        .iter()
                        .any(|k| get(&standard_fields, k) != get(&fields, k))
                {
                    return Ok(((*standard).to_owned(), standard_fields));
                }
            }
        }
        _ => {
            if key == "FILTER" || key == "ALT" {
                check_tag_order(&fields, &["ID", "Description"])?;
            }
            check_id(field(&fields, "ID").ok_or("no ID")?)?;
            // VCFSimpleHeaderLine writes the ID first.
            fields.sort_by_key(|(k, _)| k != "ID");
        }
    }
    Ok((encode_fields(key, &fields), fields))
}

/// The `#CHROM` line's fixed columns.
const CHROM_COLUMNS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];

fn field<'a>(fields: &'a Fields, key: &str) -> Option<&'a str> {
    fields
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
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
        let minor = meta_lines
            .iter()
            .find_map(|l| l.strip_prefix("##fileformat=VCFv4."))
            .and_then(|v| v.trim().parse().ok())
            .unwrap_or(0);
        for (i, line) in meta_lines.iter().enumerate() {
            let Some(text) = line.strip_prefix("##") else {
                return Err(err(i, format!("a header line that is not ##: {line}")));
            };
            let Some((key, value)) = text.split_once('=') else {
                continue;
            };
            if key == "fileformat" {
                continue;
            }
            let (text, fields) = read_line(key, value, minor)
                .map_err(|m| err(i, format!("a malformed {key} header line ({m}): {line}")))?;
            meta.push(text);
            let Some(id) = field(&fields, "ID") else {
                continue;
            };
            if key == "INFO" {
                if let Some(ty) = field(&fields, "Type").and_then(InfoType::parse) {
                    info_types.entry(id.to_owned()).or_insert(ty);
                }
            } else if key == "contig" && !contigs.iter().any(|(c, _)| c == id) {
                let length = match field(&fields, "length") {
                    None => 0,
                    Some(l) => l.parse::<u64>().map_err(|_| {
                        err(i, format!("a contig header line with a bad length: {line}"))
                    })?,
                };
                contigs.push((id.to_owned(), length));
            }
        }
        // VCFHeader.checkForDeprecatedGenotypeLikelihoodsKey: a FORMAT GL without a PL adds one.
        let has_format = |id: &str| {
            let start = format!("##FORMAT=<ID={id},");
            meta.iter().any(|l| l.starts_with(&start))
        };
        if has_format("GL") && !has_format("PL") {
            let pl = STANDARD_LINES
                .iter()
                .find(|l| l.starts_with("##FORMAT=<ID=PL,"));
            meta.extend(pl.map(|l| (*l).to_owned()));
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

    fn read(line: &str, minor: u32) -> Result<String, String> {
        let (key, value) = line.strip_prefix("##").unwrap().split_once('=').unwrap();
        read_line(key, value, minor).map(|(text, _)| text)
    }

    /// Lines GATK 4.6.2.0 refuses ("Error initializing feature reader", exit 3; the first three
    /// checked with GATK), also when the line has a standard ID.
    #[test]
    fn malformed_lines_are_errors() {
        for line in [
            "##INFO=<ID=DP,Number=1,Type=integer,Description=\"d\">",
            "##FORMAT=<ID=AD,Number=-1,Type=Integer,Description=\"d\">",
            "##INFO=<ID=XX,Type=Integer,Number=1,Description=\"d\">",
            "##INFO=<ID=XX,Number=0,Type=Integer,Description=\"d\">",
            "##INFO=<ID=XX,Number=1,Type=Integer>",
            "##FORMAT=<ID=XX,Number=0,Type=Flag,Description=\"d\">",
            "##INFO=<ID=XX,Number=1,Type=Integer,Description=\"d>",
            "##FILTER=<Description=\"d\",ID=x>",
            "##contig=<length=5>",
        ] {
            assert!(read(line, 2).is_err(), "{line}");
        }
    }

    /// Source and Version are read from VCF 4.2 on, PEDIGREE as a structured line from 4.3 on
    /// (htsjdk; the golden `header_rewrite` has GATK's output for 4.2).
    #[test]
    fn header_lines_depend_on_the_version() {
        let sv = "##INFO=<ID=SV,Number=1,Type=String,Description=\"d\",Source=\"a\",Version=\"1\">";
        assert_eq!(read(sv, 2).unwrap(), sv);
        assert_eq!(
            read(sv, 1).unwrap(),
            "##INFO=<ID=SV,Number=1,Type=String,Description=\"d\">"
        );
        let pedigree = "##PEDIGREE=<Father=B, ID=A>";
        assert_eq!(read(pedigree, 2).unwrap(), pedigree);
        assert_eq!(read(pedigree, 3).unwrap(), "##PEDIGREE=<ID=A,Father=B>");
    }
}
