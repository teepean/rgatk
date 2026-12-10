// Ported from htsjdk 4.2.0 VCFEncoder.java, VCFWriter.java, VCFHeader.java,
// IntGenotypeFieldAccessors.java, VariantContextWriterBuilder.java (determineOutputTypeFromFile),
// IOUtil.java / FileExtensions.java (hasBlockCompressedExtension) and VCFHeaderLine.java
// (escapeQuotes) (MIT licence, Copyright (c) The Broad Institute) and, for the header lines and
// the writer set-up, GATK 4.6.2.0 HaplotypeCallerEngine.java, GATKVCFHeaderLines.java,
// GATKTool.java and GATKVariantContextUtils.java (createVCFWriter) (Copyright Broad Institute,
// Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by
// rgatk contributors, 2026.

//! VCF 4.2 output as GATK writes it for a normal-mode HaplotypeCaller run: the header lines,
//! htsjdk's `VCFEncoder` record text, and a writer for plain `.vcf` and BGZF `.vcf.gz` (with the
//! `.tbi` tabix index GATK's `--create-output-variant-index` writes).
//!
//! The header's FILTER, FORMAT and INFO lines are the constant set GATK 4.6.2.0 emits for
//! `HaplotypeCaller` without `-ERC`, captured from a real run (htsjdk keeps the lines sorted:
//! FILTER, FORMAT by ID, the command line, INFO by ID, contigs in dictionary order, `##source`).

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use noodles::bgzf;
use noodles::core::Position;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::tabix;
use rgatk_java::jformat::{vcf_format_double, vcf_format_qual};
use tempfile::NamedTempFile;

use crate::error::HcError;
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

/// The `#CHROM` line's fixed columns.
const CHROM_PREFIX: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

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
        for (name, len) in dict {
            lines.push(format!("##contig=<ID={name},length={len}>"));
        }
        lines.push("##source=HaplotypeCaller".to_owned());
        lines.push(format!("{CHROM_PREFIX}{sample}"));
        let ids = |kind: &str| -> BTreeSet<String> {
            lines.iter().filter_map(|l| declared_id(l, kind)).collect()
        };
        VcfHeader {
            info_ids: ids("INFO"),
            filter_ids: ids("FILTER"),
            format_ids: ids("FORMAT"),
            contigs: dict.iter().map(|(n, _)| n.clone()).collect(),
            lines,
        }
    }

    /// The header without the INFO line of `id`, as GATK writes it when the annotation that
    /// declares it is excluded (`-AX`).
    pub fn without_info(mut self, id: &str) -> VcfHeader {
        self.lines
            .retain(|l| declared_id(l, "INFO").as_deref() != Some(id));
        self.info_ids.remove(id);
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
/// with flags bare; FORMAT is `GT` then the present keys among AD, DP, GQ, PL in alphabetical
/// order, GQ capped at 99, trailing missing values stripped, GT unphased (`/`). A record without
/// a genotype gets htsjdk's missing genotype for ploidy 2 (`GT` = `./.`).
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
    if pl.is_some() {
        keys.push("PL");
    }
    s.push('\t');
    s.push_str(&keys.join(":"));
    s.push('\t');
    for (i, a) in g.alleles.iter().enumerate() {
        if i > 0 {
            s.push('/');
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
    if let Some(v) = pl {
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
    let lower = name.to_lowercase();
    if [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|e| lower.ends_with(e))
    {
        Ok(OutputKind::Bgzf)
    } else {
        Ok(OutputKind::Vcf)
    }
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

/// The `##GATKCommandLine` header line for `command_line`, dated `date` (a
/// [`java_date_string`]): `##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="<command_line>",
/// Version="rgatk <version>",Date="<date>">`; empty when `command_line` is (the header then has
/// no such line). Double quotes in the command line are escaped as htsjdk's
/// `VCFHeaderLine.escapeQuotes` does.
pub fn gatk_command_line_header(command_line: &str, date: &str) -> String {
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
        "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"{escaped}\",Version=\"rgatk {}\",\
         Date=\"{date}\">",
        env!("CARGO_PKG_VERSION")
    )
}

/// [`gatk_command_line_header`] dated now.
pub fn gatk_command_line_header_now(command_line: &str) -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    gatk_command_line_header(command_line, &java_date_string(now))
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
}

/// Writes a VCF to a hidden temporary file beside `path` (`.<name>.XXXXXX.tmp`); [`finish`]
/// moves it (and the index) into place, so an existing output is replaced only by a complete one
/// and a failed, cancelled or panicking run leaves nothing behind (dropping the writer removes
/// the temporary files). An `-O` that exists and is not a regular file (`/dev/stdout`, a named
/// pipe) cannot be replaced by a rename and is written directly.
///
/// The type follows the name ([`output_kind`]): plain text, or BGZF with the `.tbi` tabix index
/// GATK's `--create-output-variant-index` writes beside it (`<output>.tbi`). GATK's Tribble
/// `.idx` for a plain `.vcf` is not written.
///
/// [`finish`]: VcfWriter::finish
pub struct VcfWriter {
    path: PathBuf,
    header: VcfHeader,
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
        let sink = match kind {
            OutputKind::Bgzf => {
                let mut writer = Box::new(bgzf::io::Writer::new(file));
                writer
                    .write_all(text.as_bytes())
                    .map_err(|e| io_err(path, e))?;
                let mut indexer = Box::<tabix::index::Indexer>::default();
                indexer
                    .set_header(noodles::csi::binning_index::index::header::Builder::vcf().build());
                let index = if create_index {
                    let mut name = path.as_os_str().to_owned();
                    name.push(".tbi");
                    let index_path = PathBuf::from(name);
                    let tmp_index = temp_beside(&index_path)?;
                    Some((index_path, tmp_index))
                } else {
                    None
                };
                Sink::Bgzf {
                    writer,
                    indexer,
                    index,
                }
            }
            OutputKind::Vcf => {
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
    /// INFO key or filter the header does not declare is an error, with htsjdk's message).
    pub fn write(&mut self, vc: &VariantContext) -> Result<(), HcError> {
        let name = self.header.contigs.get(vc.contig).ok_or_else(|| {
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
            if let Some(f) = f.iter().find(|f| !self.header.filter_ids.contains(*f)) {
                return Err(missing(f, "FILTER"));
            }
        }
        if let Some(k) = vc.info.keys().find(|k| !self.header.info_ids.contains(*k)) {
            return Err(missing(k, "INFO"));
        }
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
                let pos = |p: i32| {
                    usize::try_from(p)
                        .ok()
                        .and_then(|p| Position::try_from(p).ok())
                        .ok_or_else(|| {
                            HcError::Variant(format!("record position {p} cannot be indexed"))
                        })
                };
                indexer
                    .add_record(name, pos(vc.start)?, pos(vc.end)?, Chunk::new(start, end))
                    .map_err(|e| io_err(&self.path, e))
            }
        }
    }

    /// Completes the file (for BGZF the EOF block and the `.tbi`) and moves it into place: the
    /// index first, the VCF last.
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
}
