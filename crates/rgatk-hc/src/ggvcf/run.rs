// Ported from GATK 4.6.2.0 GenotypeGVCFs.java (onTraversalStart, apply), GenotypeGVCFsEngine.java (setupVCFWriter), GATKTool.java (createVCFWriter) and VariantLocusWalker.java (traverse) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.

//! A GenotypeGVCFs run (recon §2–§4, §8, §10): the inputs opened in GATK's order, the output
//! header written, then every gVCF record in file order through [`process_line`] and the
//! [`OrderedStage`], with the run's one random generator (`Utils.getRandomGenerator()`, seeded
//! `GATK_RANDOM_SEED`) drawing the QD fix-ups of the written records.
//!
//! The output goes to a temporary file moved into place when the run succeeds
//! ([`VcfWriter`]): a failed, cancelled or panicking run leaves no `-O` file and no `.tbi`, even
//! where GATK leaves a partial output (a record on a contig the reference lacks).
//!
//! With one thread the run is on the calling thread: the reader, the record work, the ordered
//! stage and the writer. With more ([`crate::par::run_ordered`]) a reader thread decompresses the
//! gVCF and hands out [`RecordChunk`]s of [`GgvcfTuning::chunk_records`] variant lines; the
//! workers turn each into its outcomes ([`process_chunk`]); the calling thread takes them in file
//! order through the [`OrderedStage`], draws the QD fix-ups under the generator's lock and writes.
//! Only the ordered stage draws ([`par::RngMode::Barrier`], the reader never draws), so the
//! records, the draws and rgatk's own `.vcf.gz`/`.tbi` bytes are the same at every thread count,
//! chunk size and window. The gVCF is decompressed, and BGZF output compressed, on a quarter of
//! the threads, 1 to 4.
//!
//! With `RGATK_HC_STATS=1` in the environment the run prints, on stderr when it ends, the ordered
//! stage's busy time against the run's wall time and the deferred records' share of it, and for
//! a threaded run what the threads waited for ([`crate::run::report_pool`]).

use std::path::PathBuf;
use std::time::{Duration, Instant};

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use super::header::output_header;
use super::reader::{GvcfReader, RawRecord};
use super::stage::{
    process_chunk, process_line, ChunkOutcomes, OrderedStage, RecordChunk, RecordOutcome,
};
use crate::error::HcError;
use crate::help::Helpers;
use crate::par::{self, PoolStats, RngTurn, Sink};
use crate::run::{report_pool, stats_wanted};
use crate::vcf_out::{gatk_command_line_header_now, output_kind, VcfWriter};

/// The tool name of the run's `##GATKCommandLine` line.
const TOOL: &str = "GenotypeGVCFs";

/// What a GenotypeGVCFs run reads, writes and how.
#[derive(Debug, Clone)]
pub struct GgvcfRunConfig {
    /// `-R`.
    pub reference: PathBuf,
    /// `-V`: one single-sample HaplotypeCaller gVCF.
    pub variant: PathBuf,
    /// `-O`: the type follows the name ([`output_kind`]: BGZF with a `.tbi` for a
    /// block-compressed extension, `.bcf` an error, anything else plain VCF).
    pub output: PathBuf,
    /// `--create-output-variant-index`: the `.tbi` of BGZF output.
    pub create_index: bool,
    /// The command line for the `##GATKCommandLine=<ID=GenotypeGVCFs,…>` header line, or empty
    /// for no such line.
    pub command_line: String,
    /// `--add-output-vcf-command-line`: false leaves out both `##GATKCommandLine` and
    /// `##source=GenotypeGVCFs`, whatever `command_line` is.
    pub add_output_vcf_command_line: bool,
    /// `--RGATK_THREADS`.
    pub threads: Threads,
    /// Polled between records (`HcError::Interrupted`).
    pub cancel: CancelFlag,
    /// How the threads share the work; no effect on the output.
    pub tuning: GgvcfTuning,
}

/// How a run's threads share the work. It never changes the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GgvcfTuning {
    /// The gVCF variant lines handed out together (blocks are skipped by the reader and not
    /// counted); 0 counts as 1.
    pub chunk_records: usize,
    /// How far the reader may run ahead of the ordered stage ([`par::Window`]).
    pub window: par::Window,
}

impl Default for GgvcfTuning {
    fn default() -> Self {
        GgvcfTuning {
            chunk_records: 1024,
            window: par::Window::default(),
        }
    }
}

impl GgvcfTuning {
    /// [`GgvcfTuning::chunk_records`], at least 1.
    pub fn chunk_len(&self) -> usize {
        self.chunk_records.max(1)
    }
}

/// What a run did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GgvcfRunSummary {
    /// gVCF variant lines read (block records not included).
    pub records_read: u64,
    /// Block records (ALT exactly `<NON_REF>`) skipped by the reader.
    pub blocks_skipped: u64,
    /// Records carrying `*` (past gate 1) finished in the ordered stage.
    pub deferred: u64,
    /// VCF records written.
    pub records_written: usize,
}

/// A hook run on the worker before chunk k of a run ([`run_genotype_gvcfs_with_hook`]).
pub type ChunkHook<'a> = dyn Fn(u64) -> Result<(), HcError> + Sync + 'a;

/// GenotypeGVCFs on `config`. In order: the output type is checked (`.bcf` is
/// [`HcError::Usage`]), the reference opened (its `.fai` and `.dict` required, as GATK requires
/// them), the gVCF opened and checked against the reference dictionary ([`GvcfReader::open`]),
/// and the output created with its header; then the records. On an error the output is given up
/// ([`VcfWriter::abort`]), and the writer pipeline's error, which concerns a record written
/// earlier, wins. A panic is raised again on the calling thread, the output given up as well.
pub fn run_genotype_gvcfs(config: &GgvcfRunConfig) -> Result<GgvcfRunSummary, HcError> {
    run_genotype_gvcfs_with_hook(config, &|_| Ok(()))
}

/// [`run_genotype_gvcfs`] with `hook` run before the work on chunk k (0, 1, 2, ... of
/// [`GgvcfTuning::chunk_records`] variant lines), on the worker that does it (on the calling
/// thread with one thread). An error from it is chunk k's error; a panic in it is chunk k's
/// panic. For tests: it delays workers, fails or panics at a chosen chunk.
pub fn run_genotype_gvcfs_with_hook(
    config: &GgvcfRunConfig,
    hook: &(dyn Fn(u64) -> Result<(), HcError> + Sync),
) -> Result<GgvcfRunSummary, HcError> {
    let mut times = OrderedTimes::start();
    output_kind(&config.output)?;
    let reference = reference::open_gatk(&config.reference)?;
    let threaded = config.threads.get() > 1;
    let io_threads = io_threads(config.threads, threaded);
    let mut reader = GvcfReader::open(&config.variant, &reference.dictionary(), io_threads)?;
    reader.set_cancel(config.cancel.clone());
    let header = output_header(
        reader.header(),
        config.add_output_vcf_command_line,
        &gatk_command_line_header_now(TOOL, &config.command_line),
    );
    let mut writer =
        VcfWriter::create_with_threads(&config.output, header, config.create_index, io_threads)?;
    let ran = if threaded {
        threaded_run(config, reader, &mut writer, hook, &mut times).map(|(s, p)| (s, Some(p)))
    } else {
        serial(config, reader, &mut writer, hook, &mut times).map(|s| (s, None))
    };
    let (summary, pool) = match ran {
        Ok(done) => done,
        Err(e) => return Err(writer.abort().unwrap_or(e)),
    };
    times.time(false, || writer.finish())?;
    times.report(summary.deferred);
    report_pool(pool.as_ref());
    Ok(summary)
}

/// The threads that decompress the gVCF, and those that compress BGZF output
/// ([`crate::bgzf_pipeline`]): none for a run on the calling thread, else a quarter of the
/// threads, from 1 to 4.
fn io_threads(threads: Threads, threaded: bool) -> usize {
    if threaded {
        (threads.get() / 4).clamp(1, 4)
    } else {
        0
    }
}

/// Every record on the calling thread, in file order: read, processed, taken by the ordered
/// stage, drawn and written. `hook` runs before the first record of each chunk.
fn serial(
    config: &GgvcfRunConfig,
    mut reader: GvcfReader,
    writer: &mut VcfWriter,
    hook: &ChunkHook<'_>,
    times: &mut OrderedTimes,
) -> Result<GgvcfRunSummary, HcError> {
    let mut summary = GgvcfRunSummary::default();
    let mut stage = OrderedStage::default();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let chunk_len = config.tuning.chunk_len() as u64;
    loop {
        if config.cancel.is_cancelled_every(summary.records_read) {
            return Err(HcError::Interrupted);
        }
        let Some(raw) = reader.next_line()? else {
            break;
        };
        let at = summary.records_read;
        summary.records_read += 1;
        if at.is_multiple_of(chunk_len) {
            hook(at / chunk_len)?;
        }
        let Some(outcome) = process_line(&raw, reader.header()) else {
            continue;
        };
        times.ordered(&mut stage, std::iter::once(outcome), |stage| {
            for vc in stage.draw(&mut rng) {
                writer.write_owned(vc)?;
                summary.records_written += 1;
            }
            Ok(())
        })?;
    }
    if config.cancel.is_cancelled() {
        return Err(HcError::Interrupted);
    }
    summary.blocks_skipped = reader.blocks_skipped();
    summary.deferred = stage.deferred;
    Ok(summary)
}

/// What the reader of a threaded run counted.
struct ReadCounts {
    records_read: u64,
    blocks_skipped: u64,
}

/// The run on threads ([`par::run_ordered`], see the module documentation).
fn threaded_run(
    config: &GgvcfRunConfig,
    reader: GvcfReader,
    writer: &mut VcfWriter,
    hook: &ChunkHook<'_>,
    times: &mut OrderedTimes,
) -> Result<(GgvcfRunSummary, PoolStats), HcError> {
    let header = reader.header().clone();
    let header = &header;
    let chunk_len = config.tuning.chunk_len();
    let mut stage = OrderedStage::default();
    let mut records_written = 0usize;
    let (counts, _, pool) = par::run_ordered(
        config.threads,
        &config.cancel,
        JavaRandom::new(GATK_RANDOM_SEED),
        par::RngMode::Barrier,
        config.tuning.window,
        move |_, sink| read_chunks(reader, chunk_len, sink),
        |_: &RecordChunk| None,
        |chunk: &RecordChunk, _: &Helpers<'_>| {
            hook(chunk.index)?;
            Ok(process_chunk(chunk, header))
        },
        |chunk: ChunkOutcomes, turn: RngTurn<'_>| {
            times.ordered(&mut stage, chunk.outcomes, |stage| {
                // The generator's lock is held for the draws only; the records are written after.
                let records = turn.draw(|rng| stage.draw(rng));
                for vc in records {
                    writer.write_owned(vc)?;
                    records_written += 1;
                }
                Ok(())
            })
        },
    )?;
    let summary = GgvcfRunSummary {
        records_read: counts.records_read,
        blocks_skipped: counts.blocks_skipped,
        deferred: stage.deferred,
        records_written,
    };
    Ok((summary, pool))
}

/// The reader thread: every variant line of `reader` into the sink in chunks of `chunk_len`, in
/// file order. Before returning the reader's error (a record on a contig the reference lacks,
/// malformed input, cancellation) it hands out the chunk read so far, so that the error comes
/// after every record before it.
fn read_chunks(
    mut reader: GvcfReader,
    chunk_len: usize,
    sink: &mut Sink<'_, RecordChunk>,
) -> Result<ReadCounts, HcError> {
    let mut index = 0u64;
    let mut records_read = 0u64;
    let mut lines = Vec::with_capacity(chunk_len);
    let mut hand_out = |lines: Vec<RawRecord>, index: &mut u64| -> Result<(), HcError> {
        sink(
            RecordChunk {
                index: *index,
                lines,
            },
            *index,
        )?;
        *index += 1;
        Ok(())
    };
    loop {
        match reader.next_line() {
            Ok(Some(raw)) => {
                records_read += 1;
                lines.push(raw);
                if lines.len() == chunk_len {
                    let full = std::mem::replace(&mut lines, Vec::with_capacity(chunk_len));
                    hand_out(full, &mut index)?;
                }
            }
            Ok(None) => {
                if !lines.is_empty() {
                    hand_out(lines, &mut index)?;
                }
                return Ok(ReadCounts {
                    records_read,
                    blocks_skipped: reader.blocks_skipped(),
                });
            }
            Err(e) => {
                if !lines.is_empty() {
                    hand_out(lines, &mut index)?;
                }
                return Err(e);
            }
        }
    }
}

/// The ordered stage's busy time against the run's wall time, and the part spent finishing
/// deferred records; kept only under `RGATK_HC_STATS=1` and printed by [`OrderedTimes::report`].
struct OrderedTimes {
    /// When the run started; `None` when `RGATK_HC_STATS` is not `1`.
    start: Option<Instant>,
    busy: Duration,
    deferred: Duration,
}

impl OrderedTimes {
    fn start() -> Self {
        OrderedTimes {
            start: stats_wanted().then(Instant::now),
            busy: Duration::ZERO,
            deferred: Duration::ZERO,
        }
    }

    /// `f()`, its time added to the busy time, and to the deferred records' when `deferred`.
    fn time<T>(&mut self, deferred: bool, f: impl FnOnce() -> T) -> T {
        if self.start.is_none() {
            return f();
        }
        let t = Instant::now();
        let r = f();
        let spent = t.elapsed();
        self.busy += spent;
        if deferred {
            self.deferred += spent;
        }
        r
    }

    /// The ordered stage on `outcomes`, in file order: each taken by `stage`, then `then` (the
    /// draws and the writing), all timed.
    fn ordered(
        &mut self,
        stage: &mut OrderedStage,
        outcomes: impl IntoIterator<Item = RecordOutcome>,
        then: impl FnOnce(&mut OrderedStage) -> Result<(), HcError>,
    ) -> Result<(), HcError> {
        for outcome in outcomes {
            let deferred = matches!(outcome, RecordOutcome::Deferred(_));
            self.time(deferred, || stage.take(outcome))?;
        }
        self.time(false, || then(stage))
    }

    /// One stderr line: `RGATK_HC_STATS ggvcf ordered stage busy <s>s of <s>s run (<pct>%;
    /// deferred <n> records, <s>s)`.
    fn report(&self, deferred_records: u64) {
        let Some(start) = self.start else { return };
        let run = start.elapsed().as_secs_f64();
        let (busy, deferred) = (self.busy.as_secs_f64(), self.deferred.as_secs_f64());
        let share = if run > 0.0 { 100.0 * busy / run } else { 0.0 };
        eprintln!(
            "RGATK_HC_STATS ggvcf ordered stage busy {busy:.3}s of {run:.3}s run ({share:.2}%; \
             deferred {deferred_records} records, {deferred:.3}s)"
        );
    }
}
