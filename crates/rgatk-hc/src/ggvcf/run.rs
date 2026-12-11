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
//! The run is on the calling thread: the reader, the record work, the ordered stage and the
//! writer.

use std::path::PathBuf;

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use super::header::output_header;
use super::reader::GvcfReader;
use super::stage::{process_line, OrderedStage, RecordOutcome};
use crate::error::HcError;
use crate::par;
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
    /// Records carrying `*` finished in the ordered stage.
    pub deferred: u64,
    /// VCF records written.
    pub records_written: usize,
}

/// GenotypeGVCFs on `config`. In order: the output type is checked (`.bcf` is
/// [`HcError::Usage`]), the reference opened (its `.fai` and `.dict` required, as GATK requires
/// them), the gVCF opened and checked against the reference dictionary ([`GvcfReader::open`]),
/// and the output created with its header; then the records. On an error the output is given up
/// ([`VcfWriter::abort`]), and the writer pipeline's error, which concerns a record written
/// earlier, wins.
pub fn run_genotype_gvcfs(config: &GgvcfRunConfig) -> Result<GgvcfRunSummary, HcError> {
    output_kind(&config.output)?;
    let reference = reference::open_gatk(&config.reference)?;
    let mut reader = GvcfReader::open(&config.variant, &reference.dictionary(), 0)?;
    let header = output_header(
        reader.header(),
        config.add_output_vcf_command_line,
        &gatk_command_line_header_now(TOOL, &config.command_line),
    );
    let mut writer =
        VcfWriter::create_with_threads(&config.output, header, config.create_index, 0)?;
    let mut summary = GgvcfRunSummary::default();
    if let Err(e) = serial(config, &mut reader, &mut writer, &mut summary) {
        return Err(writer.abort().unwrap_or(e));
    }
    writer.finish()?;
    summary.blocks_skipped = reader.blocks_skipped();
    Ok(summary)
}

/// Every record on the calling thread, in file order: read, processed, taken by the ordered
/// stage, drawn and written.
fn serial(
    config: &GgvcfRunConfig,
    reader: &mut GvcfReader,
    writer: &mut VcfWriter,
    summary: &mut GgvcfRunSummary,
) -> Result<(), HcError> {
    let mut stage = OrderedStage::default();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    loop {
        if config.cancel.is_cancelled_every(summary.records_read) {
            return Err(HcError::Interrupted);
        }
        let Some(raw) = reader.next_line()? else {
            break;
        };
        summary.records_read += 1;
        let Some(outcome) = process_line(&raw, reader.header()) else {
            continue;
        };
        if matches!(outcome, RecordOutcome::Deferred(_)) {
            summary.deferred += 1;
        }
        stage.take(outcome)?;
        for vc in stage.draw(&mut rng) {
            writer.write_owned(vc)?;
            summary.records_written += 1;
        }
    }
    if config.cancel.is_cancelled() {
        return Err(HcError::Interrupted);
    }
    Ok(())
}
