//! rgatk-markdup: Picard 3.4.0 MarkDuplicates, flow mode, coordinate-sorted BAM or CRAM input.
pub mod allocator;
pub mod args;
pub mod bam_io;
pub mod cancel;
pub mod companions;
pub mod cram_container;
pub mod cram_decode;
pub mod cram_encode;
pub mod dupsets;
pub mod error;
pub mod flow;
pub mod geometry;
pub mod input;
pub mod library;
pub mod metrics;
pub mod output;
pub mod par;
pub mod pass1;
pub mod pass2;
pub mod pg;
pub mod read_ends;
pub mod read_name;
pub mod record;
pub mod reference;
pub mod run_date;
pub mod sorting;
pub mod tags;
pub mod threads;

use std::cmp::Ordering;
use std::path::{Path, PathBuf};

use tempfile::NamedTempFile;

use crate::args::{FlowArgs, ProgramRecordArgs, RecordEdits};
use crate::cancel::{CancelCheck, CancelFlag};
use crate::error::MarkDupError;
use crate::input::{open_input, InputFormat};
use crate::output::{create_sink, OutputFile, OutputFormat};
use crate::pass1::{build_read_ends, Pass1};
use crate::pass2::{HeaderChanges, ProgramInfo};
use crate::run_date::ReadGroupRunDates;
use crate::sorting::ExternalSorter;
use crate::threads::Threads;

/// One MarkDuplicates run.
#[derive(Debug, Clone)]
pub struct MarkDupArgs {
    /// BAM or CRAM 3.x (by file magic).
    pub input: PathBuf,
    /// BAM output, or CRAM when the name ends in `.cram` (`output::output_format`).
    pub output: PathBuf,
    pub metrics: PathBuf,
    /// `REFERENCE_SEQUENCE`: the FASTA a CRAM input is decoded and a CRAM output encoded with
    /// (required then, and the header's `@SQ` lines are checked against it). With BAM input and
    /// output only its name and readability are checked, as GATK does (`reference::check_path`).
    pub reference: Option<PathBuf>,
    /// Spill directories (system temp dir when empty).
    pub tmp_dirs: Vec<PathBuf>,
    pub flow: FlowArgs,
    /// Most read ends (and duplicate indexes) each external sorter holds in memory.
    pub max_read_ends_in_ram: usize,
    /// Written as the metrics file's first header and, unless `program.group_command_line` is
    /// set, the new `@PG` records' `CL`.
    pub command_line: String,
    pub program: ProgramRecordArgs,
    /// `COMMENT`: `@CO` lines appended to the output header.
    pub comments: Vec<String>,
    /// `ASSUME_SORTED` / `ASSUME_SORT_ORDER=coordinate`: the input header's sort order is not
    /// checked and the output header says `SO:coordinate`.
    pub assume_coordinate_sorted: bool,
    /// `CLEAR_DT`, `ADD_PG_TAG_TO_READS`, `TAGGING_POLICY`, `REMOVE_DUPLICATES`.
    pub records: RecordEdits,
    /// `CREATE_INDEX`: write the output's index to `companions::index_path`.
    pub create_index: bool,
    /// `CREATE_MD5_FILE`: write the MD5 of the output's bytes to `companions::md5_path`.
    pub create_md5_file: bool,
    /// `COMPRESSION_LEVEL` (0 to 9): the BGZF level of BAM output; None: noodles' default, 6.
    /// CRAM output ignores it (`output::create_sink`).
    pub compression_level: Option<u8>,
    /// `--RGATK_THREADS`: threads for BGZF (de)compression, indexing, CRAM container decoding
    /// and encoding, pass 1's per-record work, pass 2's record rewriting and the external
    /// sorters (`threads`); one runs everything on the calling thread. The output is the same
    /// for any count.
    pub threads: Threads,
    /// Polled during the run; once set, `run` stops with `Interrupted` and removes its
    /// temporary files.
    pub cancel: CancelFlag,
}

impl MarkDupArgs {
    /// A run with Picard's defaults (flow mode with default flow arguments) and rgatk's
    /// in-memory read-end limit.
    pub fn new(input: PathBuf, output: PathBuf, metrics: PathBuf) -> MarkDupArgs {
        MarkDupArgs {
            input,
            output,
            metrics,
            reference: None,
            tmp_dirs: Vec::new(),
            flow: FlowArgs::default(),
            max_read_ends_in_ram: DEFAULT_MAX_READ_ENDS_IN_RAM,
            command_line: "rgatk MarkDuplicates".to_string(),
            program: ProgramRecordArgs::default(),
            comments: Vec::new(),
            assume_coordinate_sorted: false,
            records: RecordEdits::default(),
            create_index: false,
            create_md5_file: false,
            compression_level: None,
            threads: Threads::available(),
            cancel: CancelFlag::new(),
        }
    }
}

/// `MarkDupArgs::new`'s `max_read_ends_in_ram` (`--RGATK_READ_ENDS_IN_RAM`'s default).
pub const DEFAULT_MAX_READ_ENDS_IN_RAM: usize = 16_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RunSummary {
    pub records_written: u64,
    pub duplicates: u64,
    /// Duplicates not written (`REMOVE_DUPLICATES`); counted in `duplicates` too.
    pub records_removed: u64,
}

/// `VN` of the `@PG` records rgatk adds.
pub fn program_version() -> String {
    format!("rgatk {}", env!("CARGO_PKG_VERSION"))
}

/// A new, uniquely named temporary file in `path`'s directory (`.<name>.XXXXXX.tmp`), removed
/// when dropped unless persisted. A user's existing files are never touched. On Unix it gets
/// the permissions a plain new file would (0o666 minus the umask), not tempfile's 0o600.
fn temp_beside(path: &Path) -> Result<NamedTempFile, MarkDupError> {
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
    builder
        .tempfile_in(dir)
        .map_err(path_io("cannot create a temporary file for", path))
}

fn path_io(action: &'static str, path: &Path) -> impl FnOnce(std::io::Error) -> MarkDupError {
    let path = path.to_path_buf();
    move |source| MarkDupError::PathIo {
        action,
        path,
        source,
    }
}

/// Renames each temporary file to its target, in order. If one fails, the targets already
/// renamed are removed again and the remaining temporary files are dropped (removed).
fn persist_all(files: Vec<(NamedTempFile, PathBuf, &'static str)>) -> Result<(), MarkDupError> {
    let mut done: Vec<PathBuf> = Vec::with_capacity(files.len());
    for (tmp, path, action) in files {
        if let Err(e) = tmp.persist(&path) {
            for p in &done {
                let _ = std::fs::remove_file(p);
            }
            return Err(MarkDupError::PathIo {
                action,
                path,
                source: e.error,
            });
        }
        done.push(path);
    }
    Ok(())
}

/// Picard creates missing TMP_DIRs (picard/src/main/java/picard/cmdline/CommandLineProgram.java:356)
/// and finds unusable ones only when it spills; rgatk checks each one up front.
fn prepare_tmp_dirs(dirs: &[PathBuf]) -> Result<(), MarkDupError> {
    for d in dirs {
        std::fs::create_dir_all(d).map_err(path_io("cannot create temporary directory", d))?;
        tempfile::tempfile_in(d).map_err(path_io("cannot write to temporary directory", d))?;
    }
    Ok(())
}

/// Current UTC time for the metrics `Started on:` header (its text is not compared).
fn started_on() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // Civil-from-days (H. Hinnant).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02} {:02}:{:02}:{:02} UTC",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

/// Runs MarkDuplicates (flow mode): pass 1, duplicate sets, pass 2, metrics.
///
/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:256 (`doWork`).
/// The input (BAM, or CRAM decoded with `args.reference` after its `@SQ M5` check) is read once
/// per pass. The output (BAM, or CRAM encoded with `args.reference`, which is then checked
/// against the header the same way), its index and MD5 file when asked (`companions`) and the
/// metrics are written to uniquely named temporary files beside their targets and renamed into
/// place only after everything succeeded (output, index, MD5 file, then metrics; if a rename
/// fails, the files already moved are removed again). On error the temporary files are removed
/// and no final file is left. Cancelling `args.cancel` stops the run the same way, with
/// `Interrupted`.
pub fn run(args: &MarkDupArgs) -> Result<RunSummary, MarkDupError> {
    args.flow.validate()?;
    // GATK opens REFERENCE_SEQUENCE before the input, whatever the input format
    // (`reference::check_path`); its bases are used only to decode and encode CRAM.
    if let Some(path) = &args.reference {
        reference::check_path(path)?;
    }
    let format = input::detect_input_format(&args.input)?;
    let output_format = output::output_format(&args.output)?;
    let missing_reference = match (format, output_format) {
        (InputFormat::Cram, _) => Some(input::reference_required(&args.input)),
        (_, OutputFormat::Cram) => Some(MarkDupError::ReferenceRequired {
            what: format!("CRAM output {}", args.output.display()),
        }),
        (InputFormat::Bam, OutputFormat::Bam) => None,
    };
    let reference = match missing_reference {
        None => None,
        Some(missing) => Some(reference::open(args.reference.as_deref().ok_or(missing)?)?),
    };
    let source = open_input(
        &args.input,
        format,
        reference.as_ref(),
        args.threads,
        &args.cancel,
    )?;
    if let Some(reference) = &reference {
        // A wrong reference would silently give wrong bases: refuse it before reading a record.
        reference.verify_header_md5s(&source.header)?;
    }
    // Like GATK, header problems (an unsupported @RG DT) fail the run before any record is read.
    let run_dates = ReadGroupRunDates::from_header(&source.header)?;
    prepare_tmp_dirs(&args.tmp_dirs)?;

    // IOUtil.assertFileIsWritable(OUTPUT / METRICS_FILE): fail before the long passes. The index
    // and MD5 file are checked the same way.
    let output_tmp = temp_beside(&args.output)?;
    let beside = |wanted: bool, path: PathBuf| -> Result<_, MarkDupError> {
        Ok(if wanted {
            Some((temp_beside(&path)?, path))
        } else {
            None
        })
    };
    let index = beside(
        args.create_index,
        companions::index_path(&args.output, output_format),
    )?;
    let md5 = beside(args.create_md5_file, companions::md5_path(&args.output))?;
    let metrics_tmp = temp_beside(&args.metrics)?;
    let started_on = started_on();

    let Pass1 {
        fragments,
        pg_ids_seen,
        mut libraries,
        ..
    } = build_read_ends(source, args)?;

    let mut duplicate_indexes: ExternalSorter<i64> = ExternalSorter::new(
        args.max_read_ends_in_ram,
        &args.tmp_dirs,
        i64::cmp as fn(&i64, &i64) -> Ordering,
    )
    .with_cancel(args.cancel.clone())
    .with_threads(args.threads);
    dupsets::generate_duplicate_indexes(fragments, &args.flow, &mut duplicate_indexes)?;
    let duplicate_indexes = duplicate_indexes.finish()?;

    // AbstractMarkDuplicatesCommandLineProgram.getChainedPgIds (line 137): VN and CL default to
    // the tool's version and command line.
    let version = match &args.program.group_version {
        Some(v) => v.clone(),
        None => program_version(),
    };
    let out_file = std::fs::File::create(output_tmp.path())
        .map_err(path_io("cannot create output", &args.output))?;
    // Port of htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:295 and :673: with
    // CREATE_MD5_FILE the output's bytes are hashed as they are written.
    let out_file = if md5.is_some() {
        OutputFile::with_md5(out_file)
    } else {
        OutputFile::from(out_file)
    };
    let summary = pass2::write_marked(
        open_input(
            &args.input,
            format,
            reference.as_ref(),
            args.threads,
            &args.cancel,
        )?,
        create_sink(
            out_file,
            output_format,
            reference.as_ref(),
            args.compression_level,
            args.threads,
            &args.cancel,
        )?,
        duplicate_indexes,
        &mut libraries,
        &HeaderChanges {
            run_dates: &run_dates,
            pg_ids_seen: &pg_ids_seen,
            program: &ProgramInfo {
                record_id: args.program.record_id.as_deref(),
                name: &args.program.group_name,
                version: &version,
                command_line: args
                    .program
                    .group_command_line
                    .as_deref()
                    .unwrap_or(&args.command_line),
            },
            comments: &args.comments,
            // AbstractMarkDuplicatesCommandLineProgram.openInputs (line 251): an assumed order
            // replaces the header's.
            sort_order: args.assume_coordinate_sorted.then_some("coordinate"),
        },
        &args.records,
        args.threads,
        &args.cancel,
    )?;

    // CREATE_INDEX: htsjdk builds the index while writing and writes it when the writer closes
    // (BAMFileWriter.java:111-115, SAMFileWriterFactory.java:650-660); rgatk indexes the finished
    // output, polling `args.cancel` as it reads.
    if let Some((tmp, _)) = &index {
        args.cancel.check()?;
        companions::write_index(
            output_tmp.path(),
            output_format,
            reference.as_ref(),
            tmp.path(),
            args.threads,
            &args.cancel,
        )?;
    }
    // Md5CalculatingOutputStream.close (htsjdk/src/main/java/htsjdk/samtools/util/Md5CalculatingOutputStream.java:113-122):
    // the digest alone, no newline.
    if let Some((tmp, path)) = &md5 {
        let digest = summary
            .output_md5
            .as_deref()
            .expect("the output was hashed");
        std::fs::write(tmp.path(), digest).map_err(path_io("cannot write", path))?;
    }

    // AbstractMarkDuplicatesCommandLineProgram.finalizeAndWriteMetrics (line 170).
    metrics::write_metrics_file(
        metrics_tmp.path(),
        &args.command_line,
        &started_on,
        libraries.into_metrics(),
    )?;

    // Metrics last: no output that looks complete without them.
    let mut finished = vec![(
        output_tmp,
        args.output.clone(),
        "cannot move the finished output to",
    )];
    if let Some((tmp, path)) = index {
        finished.push((tmp, path, "cannot move the index to"));
    }
    if let Some((tmp, path)) = md5 {
        finished.push((tmp, path, "cannot move the MD5 file to"));
    }
    finished.push((
        metrics_tmp,
        args.metrics.clone(),
        "cannot move the finished metrics file to",
    ));
    persist_all(finished)?;
    Ok(RunSummary {
        records_written: summary.records_written,
        duplicates: summary.duplicates,
        records_removed: summary.records_removed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn started_on_format() {
        let s = started_on();
        assert_eq!(s.len(), "2026-12-04 10:11:12 UTC".len(), "{s}");
        assert!(s.ends_with(" UTC") && s.as_bytes()[4] == b'-', "{s}");
    }

    #[test]
    fn temp_beside_is_unique_and_cleaned_up() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let t1 = temp_beside(&out).unwrap();
        let t2 = temp_beside(&out).unwrap();
        assert_ne!(t1.path(), t2.path());
        assert_eq!(t1.path().parent(), Some(dir.path()));
        let name = t1
            .path()
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        assert!(
            name.starts_with(".out.bam.") && name.ends_with(".tmp"),
            "{name}"
        );
        let p = t1.path().to_path_buf();
        drop(t1);
        assert!(!p.exists());
        assert!(temp_beside(&dir.path().join("missing/out.bam")).is_err());
    }
}
