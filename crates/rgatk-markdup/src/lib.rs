//! rgatk-markdup: Picard 3.4.0 MarkDuplicates, flow mode, coordinate-sorted BAM input.
pub mod args;
pub mod dupsets;
pub mod error;
pub mod flow;
pub mod geometry;
pub mod library;
pub mod metrics;
pub mod pass1;
pub mod pass2;
pub mod pg;
pub mod read_ends;
pub mod read_name;
pub mod record;
pub mod sorting;

use std::cmp::Ordering;
use std::ffi::OsString;
use std::fs::File;
use std::path::{Path, PathBuf};

use crate::args::FlowArgs;
use crate::error::MarkDupError;
use crate::pass1::{build_read_ends, Pass1};
use crate::pass2::ProgramInfo;
use crate::sorting::ExternalSorter;

/// One MarkDuplicates run.
#[derive(Debug, Clone)]
pub struct MarkDupArgs {
    pub input: PathBuf,
    /// BAM output.
    pub output: PathBuf,
    pub metrics: PathBuf,
    /// Spill directories (system temp dir when empty).
    pub tmp_dirs: Vec<PathBuf>,
    pub flow: FlowArgs,
    /// Most read ends (and duplicate indexes) each external sorter holds in memory.
    pub max_read_ends_in_ram: usize,
    /// Written as the metrics file's first header and the new `@PG` records' `CL`.
    pub command_line: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RunSummary {
    pub records_written: u64,
    pub duplicates: u64,
}

/// `VN` of the `@PG` records rgatk adds.
pub fn program_version() -> String {
    format!("rgatk {}", env!("CARGO_PKG_VERSION"))
}

/// `path` with `suffix` appended to its file name.
fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s: OsString = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

/// Removes the listed files on drop unless disarmed.
struct RemoveOnDrop(Vec<PathBuf>);

impl RemoveOnDrop {
    fn disarm(mut self) {
        self.0.clear();
    }
}

impl Drop for RemoveOnDrop {
    fn drop(&mut self) {
        for p in &self.0 {
            let _ = std::fs::remove_file(p);
        }
    }
}

fn path_io(action: &'static str, path: &Path) -> impl FnOnce(std::io::Error) -> MarkDupError {
    let path = path.to_path_buf();
    move |source| MarkDupError::PathIo {
        action,
        path,
        source,
    }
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
/// The BAM is written to `<output>.tmp` and the metrics to `<metrics>.tmp`; both are renamed
/// into place only after everything succeeded (output first, then metrics). On error the temp
/// files are removed and neither final file is created.
pub fn run(args: &MarkDupArgs) -> Result<RunSummary, MarkDupError> {
    args.flow.validate()?;
    File::open(&args.input).map_err(path_io("cannot open input", &args.input))?;
    prepare_tmp_dirs(&args.tmp_dirs)?;

    let output_tmp = with_suffix(&args.output, ".tmp");
    let metrics_tmp = with_suffix(&args.metrics, ".tmp");
    let cleanup = RemoveOnDrop(vec![output_tmp.clone(), metrics_tmp.clone()]);
    // IOUtil.assertFileIsWritable(OUTPUT / METRICS_FILE): fail before the long passes.
    File::create(&output_tmp).map_err(path_io("cannot create output", &output_tmp))?;
    File::create(&metrics_tmp).map_err(path_io("cannot create metrics file", &metrics_tmp))?;
    let started_on = started_on();

    let Pass1 {
        fragments,
        pg_ids_seen,
        mut libraries,
        ..
    } = build_read_ends(
        &args.input,
        &args.flow,
        args.max_read_ends_in_ram,
        &args.tmp_dirs,
    )?;

    let mut duplicate_indexes: ExternalSorter<i64> = ExternalSorter::new(
        args.max_read_ends_in_ram,
        &args.tmp_dirs,
        i64::cmp as fn(&i64, &i64) -> Ordering,
    );
    dupsets::generate_duplicate_indexes(fragments, &args.flow, &mut duplicate_indexes)?;
    let duplicate_indexes = duplicate_indexes.finish()?;

    let version = program_version();
    let summary = pass2::write_marked(
        &args.input,
        &output_tmp,
        duplicate_indexes,
        &pg_ids_seen,
        &mut libraries,
        &ProgramInfo {
            version: &version,
            command_line: &args.command_line,
        },
    )?;

    // AbstractMarkDuplicatesCommandLineProgram.finalizeAndWriteMetrics (line 170).
    metrics::write_metrics_file(
        &metrics_tmp,
        &args.command_line,
        &started_on,
        libraries.into_metrics(),
    )?;

    std::fs::rename(&output_tmp, &args.output)
        .map_err(path_io("cannot rename output to", &args.output))?;
    std::fs::rename(&metrics_tmp, &args.metrics)
        .map_err(path_io("cannot rename metrics file to", &args.metrics))?;
    cleanup.disarm();
    Ok(RunSummary {
        records_written: summary.records_written,
        duplicates: summary.duplicates,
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
    fn suffix_appends_to_file_name() {
        assert_eq!(
            with_suffix(Path::new("/a/b.bam"), ".tmp"),
            PathBuf::from("/a/b.bam.tmp")
        );
    }
}
