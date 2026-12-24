// Ported from GATK 4.6.2.0 IntervalUtils.java, HaplotypeCallerEngine.java (makeVCFWriter), GVCFBlockCombiner.java, HomRefBlock.java, FeatureDataSource.java, ReferenceContext.java, BaseUtils.java, PositionalDownsampler.java, ReservoirDownsampler.java, AlignmentStateMachine.java, BaseGraph.java, SeqGraph.java, KBestHaplotypeFinder.java, Haplotype.java, ReadThreadingAssembler.java, AssemblyResultSet.java, EventMap.java, Event.java, QualityUtils.java, IntToDoubleFunctionCache.java, FlowBasedReadUtils.java, AssemblyRegion.java (getReference) and SamplePartitioner.java (error messages reproduced verbatim) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The BadArgument message reproduces Barclay 5.0.0 CommandLineException.BadArgumentValue (Copyright Broad Institute; BSD 3-Clause, see NOTICE).
// The VcfInput message follows htsjdk 4.2.0 AbstractVCFCodec.java generateException (MIT licence, Copyright (c) The Broad Institute).
// The GvcfMerge messages reproduce GATK 4.6.2.0 AlleleSubsettingUtils.java, RMSMappingQuality.java and UserException.java (Apache License 2.0, as above).
//! Error type shared by the rgatk-hc modules; later tasks add variants.

use std::path::PathBuf;

#[derive(Debug, thiserror::Error)]
pub enum HcError {
    /// A `-L` argument could not be parsed or does not fit the reference (GATK `UserException`).
    #[error("invalid interval: {0}")]
    Interval(String),
    #[error("cannot read {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    /// The reference FASTA, or its agreement with the reads' `@SQ` lines.
    #[error(transparent)]
    Reference(#[from] rgatk_common::error::RefError),
    /// The reads file is neither BAM nor CRAM.
    #[error("{}: not a BAM or CRAM file", path.display())]
    NotBamOrCram { path: PathBuf },
    /// No index beside the reads file and none given (GATK needs one to query by interval).
    #[error(
        "{}: no index found (a .bai or .csi beside a BAM, a .crai or .cram.bai beside a CRAM, or \
         --read-index); HaplotypeCaller needs an indexed input",
        path.display()
    )]
    MissingIndex { path: PathBuf },
    /// Flow mode on reads that name no sample and whose header has no flow order.
    #[error(
        "--flow-mode ADVANCED needs a read group with a flow order (@RG with SM, PL and FO), and \
         the reads header has none; if these are not flow-based (Ultima) reads, run without \
         --flow-mode"
    )]
    NoFlowOrder,
    /// A read could not be decoded from the reads file.
    #[error("{}: {message}", path.display())]
    Reads { path: PathBuf, message: String },
    /// `IntervalUtils.convertSimpleIntervalToQueryInterval`: the contig is not in the reads'
    /// sequence dictionary.
    #[error("Contig {contig} not present in reads sequence dictionary")]
    ContigNotInReads { contig: String },
    /// `BaseUtils.convertIUPACtoN` in strict mode (`IUPACReadTransformer(true)`): Java prints the
    /// offending byte as a signed number.
    #[error(
        "We encountered a non-standard non-IUPAC base in the provided input sequence: '{}' \
         (read {read})",
        *base as i8
    )]
    BadReadBase { read: String, base: u8 },
    /// `PositionalDownsampler.handlePositionalChange`: a read starts before the previous one.
    #[error("Reads must be coordinate sorted (earlier {earlier} later {later})")]
    UnsortedReads { earlier: String, later: String },
    /// `PositionalDownsampler.finalizeReservoir`: GATK's `ShouldNeverReachHereException`.
    #[error("Expected downsampled items to be present when none are")]
    DownsamplerState,
    /// `UserException.MalformedRead` (`AlignmentStateMachine.stepForwardOnGenome`: a read that
    /// starts or ends with a deletion).
    #[error("Read {read} is malformed: {message}")]
    MalformedRead { read: String, message: String },
    /// `SamplePartitioner.submitRead`'s `IllegalStateException`: `LocusIteratorByState` took in
    /// a read whose sample (its read group's `SM`; `None`, Java's `null`, when the read group is
    /// not in the header or has no `SM`) is not one of the header's samples.
    #[error(
        "Offered read with sample name {} to SamplePartitioner but this sample wasn't provided as \
         one of possible samples at construction",
        sample.as_deref().unwrap_or("null")
    )]
    UnknownReadSample { sample: Option<String> },
    /// The reads header names more than one sample (`@RG SM`); only GATK's single-sample
    /// `isActive` path is ported.
    #[error(
        "the reads header has {} samples ({}); rgatk HaplotypeCaller supports one sample",
        samples.len(),
        samples.join(", ")
    )]
    MultipleSamples { samples: Vec<String> },
    /// A contig of the reads header with reads on it is not in the reference dictionary: GATK's
    /// message when it fetches the contig (`dictionary` is the reference's names, in order).
    #[error("Contig {contig} not present in the sequence dictionary [{}]", dictionary.join(", "))]
    ContigNotInReference {
        contig: String,
        dictionary: Vec<String>,
    },
    /// A contig of the reads header is not in the reference dictionary, in GVCF mode: GATK's
    /// `UserException.MissingContigInSequenceDictionary` when it fetches the reference of the
    /// contig's first region (AssemblyRegion.java:353-366; `dictionary` is the reference's names,
    /// in order, as `ReadUtils.prettyPrintSequenceRecords` lists them).
    #[error(
        "Contig: {contig} not found in reference dictionary.\nPlease check that you are using a \
         compatible reference for your data.\nReference Contigs: [{}]",
        dictionary.join(", ")
    )]
    MissingContigInReference {
        contig: String,
        dictionary: Vec<String>,
    },
    /// A GATK `IllegalArgumentException` / `IllegalStateException` from the CIGAR utilities
    /// (`CigarBuilder`, `AlignmentUtils`, `CigarUtils`), message reproduced.
    #[error("{0}")]
    Cigar(String),
    /// A GATK exception from read clipping or overlapping-mate correction
    /// (`GATKException`, `IllegalArgumentException`, `NullPointerException`, array bounds).
    #[error("{0}")]
    ReadClipping(String),
    /// A GATK exception from `PairHMM.computeReadLikelihoodGivenHaplotypeLog10` and
    /// `PairHMMModel.qualToTransProbs` (`IllegalArgumentException` for mismatched array lengths or
    /// a negative quality, `IllegalStateException` for a result above 0), message reproduced.
    #[error("{0}")]
    PairHmm(String),
    /// A GATK `IllegalStateException` from the assembly graphs (`BaseGraph`:
    /// `removePathsNotConnectedToRef` without a reference source or sink, or with several sinks
    /// or sources left; `SeqGraph.simplifyGraph` past 100 rounds; `KBestHaplotypeFinder` when
    /// cutting cycles leaves no path), message reproduced (vertex lists print sequences, not
    /// GATK's identity-hashed names); also where GATK would loop forever
    /// (`SharedSequenceMerger` on a self-looped vertex).
    #[error("{0}")]
    Graph(String),
    /// A GATK exception from local assembly (`ReadThreadingAssembler`: a reference graph that
    /// does not spell the reference haplotype, a Smith-Waterman alignment whose reference length
    /// the indel strategy cannot fix; `AssemblyResultSet`: two reference haplotypes; the
    /// `IllegalArgumentException`s of the adaptive pruner's log-likelihood ratio,
    /// `QualityUtils.errorProbToQual` and `DigammaCache`), message reproduced.
    #[error("{0}")]
    Assembly(String),
    /// A GATK `IllegalArgumentException` / `GATKException` from the haplotype event maps
    /// (`EventMap`: an unsupported CIGAR operator or same-start combination; `Event`: identical
    /// or null alleles; htsjdk `Allele.create`: a base other than `ACGTN`), message reproduced.
    #[error("{0}")]
    Event(String),
    /// A GATK exception from the read likelihoods (`AlleleLikelihoods`: a non-negative
    /// normalisation cap, no alleles to filter against, a missing old allele in `marginalize`;
    /// `PairHMMLikelihoodCalculationEngine`: quality arrays of the wrong length), message
    /// reproduced.
    #[error("{0}")]
    Likelihoods(String),
    /// A GATK `IllegalArgumentException` / `MathArithmeticException` from the genotype
    /// machinery (`GenotypeAlleleCounts`, `GenotypeIndexCalculator`), message reproduced where
    /// GATK has one.
    #[error("{0}")]
    Genotyping(String),
    /// An htsjdk `IllegalArgumentException` / `IllegalStateException` from `Allele` or
    /// `VariantContext` (a bad allele, duplicate or missing reference alleles, a span that is not
    /// the reference length), or from GATK's merge of the events at a site
    /// (`GATKVariantContextUtils.simpleMerge`, `determineReferenceAllele`), message reproduced.
    #[error("{0}")]
    Variant(String),
    /// A GATK failure of `--flow-mode ADVANCED` on its flow inputs (the read groups' `PL`, `FO`
    /// and `mc`, the reads' flow tags), raised where GATK raises it; the text contains GATK's
    /// message (`FlowBasedReadUtils.ReadGroupInfo`'s `RuntimeException`, `Integer.parseInt`'s
    /// `NumberFormatException`, `SamplePartitioner`'s `IllegalStateException`).
    #[error("{0}")]
    Flow(String),
    /// The run was cancelled (Ctrl-C / SIGTERM, `rgatk_common::cancel`), or a thread of the run
    /// was told to stop because an earlier error or panic ended it (that error is the one
    /// returned).
    #[error("interrupted")]
    Interrupted,
    /// A bug in rgatk itself (a state that cannot happen).
    #[error("internal error: {0}")]
    Internal(String),
    /// An option or value rgatk does not support (rgatk's own message; GATK has none).
    #[error("{0}")]
    Usage(String),
    /// Barclay's `CommandLineException.BadArgumentValue(arg, value)`, rendered as its message:
    /// `Argument <name> has a bad value: <message>` (e.g. `HaplotypeCallerEngine.makeVCFWriter`
    /// wrapping a malformed `--gvcf-gq-bands` list as `GQBands`, `are malformed: ...`).
    #[error("Argument {name} has a bad value: {message}")]
    BadArgument { name: String, message: String },
    /// A GATK `IllegalArgumentException` / `GATKException` from the GVCF block writer
    /// (`GVCFBlockCombiner.submit`, `HomRefBlock.add`, `calculateGQFromPLs`) or the
    /// reference-confidence model (`calculateRefConfidence`'s argument checks), message
    /// reproduced.
    #[error("{0}")]
    Gvcf(String),
    /// GATK's `UserException.MissingIndex` for a block-compressed feature file without an index
    /// (`FeatureDataSource.java:336-340`); `path` is the `-V` value, printed as GATK prints the
    /// driving `FeatureInput` (`drivingVariantFile:<path>`).
    #[error(
        "An index is required but was not found for file drivingVariantFile:{path}. Support for \
         unindexed block-compressed files has been temporarily disabled. Try running \
         IndexFeatureFile on the input."
    )]
    MissingFeatureIndex { path: String },
    /// `IOUtils.assertFileIsReadable` (`UserException.CouldNotReadInputFile(Path, String)`): the
    /// `-V` file is missing, not a regular file or not readable; `uri` is its absolute `file:` URI.
    #[error("Couldn't read file {uri}. Error was: {reason}")]
    CouldNotReadInputFile { uri: String, reason: &'static str },
    /// `ReferenceContext.setWindow` (`ReferenceContext.java:376-393`): a gVCF record on a contig
    /// the reference lacks.
    #[error("Given reference file does not have data at the requested contig({contig})!")]
    ReferenceLacksContig { contig: String },
    /// A gVCF whose header names other than one sample (rgatk's own message; GATK genotypes any
    /// number, rgatk only HaplotypeCaller's single-sample output).
    #[error(
        "the gVCF header has {} samples ({}); rgatk GenotypeGVCFs supports single-sample gVCFs",
        samples.len(),
        samples.join(", ")
    )]
    GvcfSamples { samples: Vec<String> },
    /// A GATK failure in GenotypeGVCFs' merge of a gVCF record (`ReferenceConfidenceVariantContextMerger`,
    /// `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF`,
    /// `RMSMappingQuality.parseRawDataString`): a `UserException` (`UserException.BadInput` with
    /// its `Bad input: ` prefix), message reproduced, or a Java runtime exception GATK would throw
    /// at a value htsjdk left as text, described.
    #[error("{0}")]
    GvcfMerge(String),
    /// A gVCF that cannot be read as htsjdk's `AbstractVCFCodec` reads it, or holds what rgatk
    /// does not genotype (htsjdk's `generateException` wording; `line` is 1-based, 0 for the
    /// header as a whole).
    #[error(
        "The provided VCF file is malformed at approximately line number {line}: {message} ({})",
        path.display()
    )]
    VcfInput {
        path: PathBuf,
        line: u64,
        message: String,
    },
}
