// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java and HaplotypeBAMWriter.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Assembly outputs of the developer tool `rgatk-hc-regions`:
//!
//! - GATK's `--debug-assembly-region-state` stream (`assemblyDebugOutStream`,
//!   HaplotypeCallerEngine.java:770-792): for every region that reaches assembly, the region's
//!   reads (before finalisation) and, after assembly, the untrimmed haplotypes;
//! - the haplotype records GATK writes to `-bamout` with `--bam-writer-type
//!   ALL_POSSIBLE_HAPLOTYPES` (`HaplotypeBAMWriter.writeHaplotype`, HaplotypeBAMWriter.java:
//!   198-260), as tab-separated rows
//!   `HC_<counter>_<index> \t contig \t pos \t cigar \t 60 \t HC \t CR \t bases`
//!   for the regions that reach genotyping.
//!
//! [`AssemblyWriter`] assembles in the run's [`EngineMode`] ([`AssemblyWriter::with_mode`]).

use std::io::{self, Write};
use std::path::PathBuf;

use noodles::sam;

use crate::assembler::AssemblyResultSet;
use crate::cigar::cigar_string;
use crate::error::HcError;
use crate::flow::EngineMode;
use crate::region_assembly::{assemble_region_with_in, RegionAssembly};
use crate::regions::AssemblyRegion;

/// `HaplotypeBAMWriter.bestHaplotypeMQ`: with `ALL_POSSIBLE_HAPLOTYPES` every haplotype is
/// among the best (`writeReadsAlignedToHaplotypes(haplotypes, loc, haplotypes, ...)`).
const BEST_HAPLOTYPE_MQ: u8 = 60;

/// The first block of a region in the state stream: `"\n\n\n\n" + span + "\nNumber of reads in
/// region: " + n + "     they are:\n"`, then `name + "   " + flags + "\n"` per region read
/// (`region.getReads()`, i.e. before `finalizeRegion`; `convertToSAMRecord(...).getFlags()`).
pub fn write_state_reads<W: Write + ?Sized>(
    w: &mut W,
    region: &AssemblyRegion,
    contig_name: &str,
) -> io::Result<()> {
    let s = &region.span;
    write!(
        w,
        "\n\n\n\n{contig_name}:{}-{}\nNumber of reads in region: {}     they are:\n",
        s.start,
        s.end,
        region.reads.len()
    )?;
    for read in &region.reads {
        w.write_all(&read.name)?;
        writeln!(w, "   {}", read.flags)?;
    }
    Ok(())
}

/// The second block: `"\nThere were " + k + " haplotypes found. Here they are:\n"`, then the
/// untrimmed haplotypes' bases (`Haplotype.toString()`, no `*` on the reference) in Java
/// `String` order, each followed by `\n`.
pub fn write_state_haplotypes<W: Write + ?Sized>(
    w: &mut W,
    set: &AssemblyResultSet,
) -> io::Result<()> {
    write!(
        w,
        "\nThere were {} haplotypes found. Here they are:\n",
        set.haplotypes.len()
    )?;
    // Haplotype bases are ASCII, so Java's UTF-16 String order is byte order.
    let mut bases: Vec<&[u8]> = set.haplotypes.iter().map(|h| h.bases.as_slice()).collect();
    bases.sort_unstable();
    for b in bases {
        w.write_all(b)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// A region's whole block of the state stream: [`write_state_reads`] then
/// [`write_state_haplotypes`] of its untrimmed assembly result. `contig_name` names
/// `region.span.contig`.
pub fn write_region_state<W: Write + ?Sized>(
    w: &mut W,
    region: &AssemblyRegion,
    contig_name: &str,
    set: &AssemblyResultSet,
) -> io::Result<()> {
    write_state_reads(w, region, contig_name)?;
    write_state_haplotypes(w, set)
}

/// The bamout haplotype records of a region that reaches genotyping, one row each, in the
/// trimmed set's order (`writeHaplotypesAsReads`): `HC_<counter>_<index>` (the counter is global
/// over the run and starts at 1), the contig, `paddedReferenceLoc.start +
/// alignmentStartHapwrtRef`, the CIGAR, MAPQ 60, `HC:i` (`Haplotype.hashCode`), `CR:Z` (the
/// trimmed span, `contig:start-end`) and the bases. Writes nothing for other regions. Returns
/// the number of rows.
pub fn write_haplotype_rows<W: Write + ?Sized>(
    w: &mut W,
    ra: &RegionAssembly,
    contig_name: &str,
    counter: &mut u64,
) -> io::Result<usize> {
    let Some(trimmed) = ra.trimmed.as_ref().filter(|t| t.reaches_genotyping) else {
        return Ok(0);
    };
    // trimTo keeps the untrimmed set's paddedReferenceLoc; alignmentStartHapwrtRef is relative
    // to it.
    let loc_start = ra.untrimmed.padded_reference_loc.0;
    let (span_start, span_end) = trimmed.span;
    for (index, h) in trimmed.haplotypes.iter().enumerate() {
        write!(
            w,
            "HC_{}_{index}\t{contig_name}\t{}\t{}\t{BEST_HAPLOTYPE_MQ}\t{}\t{contig_name}:{span_start}-{span_end}\t",
            *counter,
            loc_start + h.alignment_start_hap_wrt_ref,
            cigar_string(&h.cigar),
            h.java_hash_code(),
        )?;
        w.write_all(&h.bases)?;
        w.write_all(b"\n")?;
        *counter += 1;
    }
    Ok(trimmed.haplotypes.len())
}

/// Counts over the regions a run assembled.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AssemblyStats {
    /// Regions that reached assembly (active, with reads).
    pub assembled: u64,
    /// Untrimmed haplotypes over those regions (the reference included).
    pub haplotypes: u64,
    /// Regions assembled to the reference haplotype alone.
    pub reference_only: u64,
    /// Regions whose k-mer sizes escalated past the first round (10 and 25).
    pub escalated: u64,
    /// Regions with no assembled event in the active span (trimming stops them).
    pub no_variation: u64,
    /// Regions trimmed (some event in the active span).
    pub trimmed: u64,
    /// Trimmed regions that reach genotyping.
    pub genotyped: u64,
    /// Haplotype records written for them (bamout rows).
    pub haplotype_records: u64,
    /// Flow mode: regions where the adaptive pruner stopped at its variant cap with tied chains
    /// queued (`FlowAssembly::pruner_tied_at_cut_off`).
    pub pruner_tied_at_cut_off: u64,
}

impl AssemblyStats {
    pub fn add(&mut self, o: &AssemblyStats) {
        self.assembled += o.assembled;
        self.haplotypes += o.haplotypes;
        self.reference_only += o.reference_only;
        self.escalated += o.escalated;
        self.no_variation += o.no_variation;
        self.trimmed += o.trimmed;
        self.genotyped += o.genotyped;
        self.haplotype_records += o.haplotype_records;
        self.pruner_tied_at_cut_off += o.pruner_tied_at_cut_off;
    }
}

/// The first-round k-mer sizes; any larger size means the assembler escalated.
const LAST_FIRST_ROUND_KMER: usize = 25;

/// Runs each region through `callRegion` up to genotyping and writes the state stream and the
/// haplotype rows, in GATK's order: a region's reads before assembly, its haplotypes after it,
/// its bamout records after trimming. A GATK exception on the way is returned after the parts
/// GATK would have written.
pub struct AssemblyWriter<'a> {
    state: Option<&'a mut dyn Write>,
    haplotypes: Option<&'a mut dyn Write>,
    state_path: PathBuf,
    haplotypes_path: PathBuf,
    counter: u64,
    stats: AssemblyStats,
    mode: EngineMode,
    /// The active spans (`contig:start-end`) of the regions counted in
    /// [`AssemblyStats::pruner_tied_at_cut_off`], in order.
    pruner_tie_spans: Vec<String>,
}

impl<'a> AssemblyWriter<'a> {
    /// A writer to the given outputs (either may be absent; regions are assembled anyway).
    pub fn new(state: Option<&'a mut dyn Write>, haplotypes: Option<&'a mut dyn Write>) -> Self {
        AssemblyWriter {
            state,
            haplotypes,
            state_path: PathBuf::from("--debug-assembly-region-state"),
            haplotypes_path: PathBuf::from("--haplotypes-out"),
            counter: 1,
            stats: AssemblyStats::default(),
            mode: EngineMode::Normal,
            pruner_tie_spans: Vec::new(),
        }
    }

    /// Assembles in `mode` ([`assemble_region_with_in`]); the default is normal mode.
    pub fn with_mode(mut self, mode: EngineMode) -> Self {
        self.mode = mode;
        self
    }

    /// Names the outputs in write errors.
    pub fn with_paths(mut self, state: PathBuf, haplotypes: PathBuf) -> Self {
        self.state_path = state;
        self.haplotypes_path = haplotypes;
        self
    }

    pub fn stats(&self) -> &AssemblyStats {
        &self.stats
    }

    /// The active spans, `contig:start-end`, of the regions where flow mode's adaptive pruner
    /// stopped at its variant cap with tied chains queued, in region order.
    pub fn pruner_tie_spans(&self) -> &[String] {
        &self.pruner_tie_spans
    }

    /// One region: nothing for an inactive region or one without reads; otherwise its state
    /// block, its assembly and trimming, and its haplotype rows. `contig_name` names
    /// `region.span.contig`; `header` is the reads header.
    pub fn region(
        &mut self,
        region: &AssemblyRegion,
        header: &sam::Header,
        contig_name: &str,
    ) -> Result<(), HcError> {
        self.assemble(region, header, contig_name).map(|_| ())
    }

    /// [`AssemblyWriter::region`], returning the region's assembly.
    pub fn assemble(
        &mut self,
        region: &AssemblyRegion,
        header: &sam::Header,
        contig_name: &str,
    ) -> Result<Option<RegionAssembly>, HcError> {
        let state_path = &self.state_path;
        let state_err = |source| HcError::Io {
            path: state_path.clone(),
            source,
        };
        let state = &mut self.state;
        // GATK writes the region's reads before assembly and its haplotypes after it.
        let ra = {
            if let Some(w) = state.as_mut() {
                if region.span.active && !region.reads.is_empty() {
                    write_state_reads(*w, region, contig_name).map_err(state_err)?;
                }
            }
            assemble_region_with_in(region, header, &self.mode, &mut |_, untrimmed| {
                if let Some(w) = state.as_mut() {
                    write_state_haplotypes(*w, untrimmed).map_err(state_err)?;
                }
                Ok(())
            })?
        };
        let Some(ra) = ra else {
            return Ok(None);
        };
        if let Some(w) = self.haplotypes.as_mut() {
            write_haplotype_rows(*w, &ra, contig_name, &mut self.counter).map_err(|source| {
                HcError::Io {
                    path: self.haplotypes_path.clone(),
                    source,
                }
            })?;
        }
        if ra.flow.is_some_and(|f| f.pruner_tied_at_cut_off) {
            self.stats.pruner_tied_at_cut_off += 1;
            let span = &ra.span;
            self.pruner_tie_spans
                .push(format!("{contig_name}:{}-{}", span.start, span.end));
        }
        let s = &mut self.stats;
        s.assembled += 1;
        s.haplotypes += ra.untrimmed.haplotypes.len() as u64;
        s.reference_only += u64::from(ra.untrimmed.haplotypes.len() == 1);
        s.escalated += u64::from(
            ra.untrimmed
                .kmer_outcomes
                .iter()
                .any(|&(k, _)| k > LAST_FIRST_ROUND_KMER),
        );
        match &ra.trimmed {
            None => s.no_variation += 1,
            Some(t) => {
                s.trimmed += 1;
                if t.reaches_genotyping {
                    s.genotyped += 1;
                    s.haplotype_records += t.haplotypes.len() as u64;
                }
            }
        }
        Ok(Some(ra))
    }

    /// Flushes both outputs.
    pub fn flush(&mut self) -> Result<(), HcError> {
        if let Some(w) = self.state.as_mut() {
            w.flush().map_err(|source| HcError::Io {
                path: self.state_path.clone(),
                source,
            })?;
        }
        if let Some(w) = self.haplotypes.as_mut() {
            w.flush().map_err(|source| HcError::Io {
                path: self.haplotypes_path.clone(),
                source,
            })?;
        }
        Ok(())
    }
}
