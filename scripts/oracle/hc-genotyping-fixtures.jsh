// Generates the per-event genotyping fixtures for crates/rgatk-hc (tests/data/genotyping_regions.tsv,
// genotyping_digests.tsv, genotyping_hand.tsv): GATK 4.6.2.0's real
// HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods (normal mode) up to, not including,
// calculateGenotypes.
//
// INTERCEPTION: a jshell subclass of HaplotypeCallerGenotypingEngine (CaptureEngine below) runs the
// real assignGenotypeLikelihoods and overrides only
//   - protected calculateGLsForThisEvent: calls super (IndependentSampleGenotypesModel, getAsPLs)
//     and records, per event, the mergedVC (after removeAltAllelesIfTooManyGenotypes), the read
//     likelihoods it receives (marginalised + retainEvidence'd), the PLs, and the log10 GLs
//     (GenotypeLikelihoodCalculator.log10GenotypeLikelihoods(ploidy, sampleMatrix(0)).getAsVector(),
//     the call IndependentSampleGenotypesModel makes); the allele mapper is GATK's own
//     AssemblyBasedCallerUtils.createAlleleMapper(mergedVC, loc, haplotypes, true) called again on
//     the haplotypes (their event maps set by assignGenotypeLikelihoods), restricted to the
//     mergedVC alleles (removeAltAllelesIfTooManyGenotypes' retainAll); the variant-calling
//     overlap is the likelihoods' private subsettedGenomicLoc (reflection);
//   - public calculateGenotypes: the stub — returns its input VC unchanged (all alleles, so
//     prepareReadAlleleLikelihoodsForAnnotation skips updateNonRefAlleleLikelihoods and
//     makeAnnotatedCall skips reverseTrimAlleles);
// and the annotation engine (VariantAnnotatorEngine is final) runs one InfoFieldAnnotation
// (CaptureAnnotation) whose annotate records the read likelihoods
// prepareReadAlleleLikelihoodsForAnnotation built (genotyping reads plus the MQ-filtered reads
// overlapping the window at likelihood 0) and adds nothing.
//
// INPUTS: the first N_GENOTYPED generated regions of hc-assembly-gen.jsh with the read changes of
// hc-likelihood-fixtures.jsh, through the pipeline of hc-realign-fixtures.jsh verbatim
// (assembleReads, trimming, stubs, filterNonPassingReads, computeReadLikelihoods,
// realignReadsToTheirBestHaplotype + changeEvidence), then, as HaplotypeCallerEngine.java:982-996:
//   assignGenotypeLikelihoods(lk.alleles(), lk, {S: filtered reads}, trimmed.getFullReferenceWithPadding(),
//     trimmed.getPaddedReferenceLoc(), regionForGenotyping.getSpan(), new FeatureContext(), [], false, 0, HEADER,
//     false, {}, lk)
// with a default HaplotypeCallerArgumentCollection, except ploidy 1 for cases i % 4 == 3.
// Plus HAND cases (inputs written to genotyping_hand.tsv): an insertion and deletions starting at
// one site (reference extension), spanning deletions becoming '*' (and an insertion right after a
// deletion), 8 alternate alleles at ploidy 2 (45 genotypes, no cut), ploidy 1, and the
// genotype-count cut (removeAltAllelesIfTooManyGenotypes) with --max-genotype-count 10, 3 and 4.
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-genotyping-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/genotyping.rs (generator in tests/common/asmgen.rs).
//
// EVENT TEXT (sep-separated tokens): "E <loc> <end> <alleles> O <ostart> <oend> M <mapper>
//   R <n> <read names...> V <fnv> G <gls> P <pls> A <m> <added read names...> W <fnv>":
//   <alleles> the mergedVC alleles (htsjdk Allele.toString, ref with a trailing '*') joined by ',';
//   <ostart> <oend> the variant-calling overlap; <mapper> per key "<allele>=<hap>.<hap>..." joined
//   by '|' (haplotype indexes in the likelihoods' allele order); R: the retained (genotyping) reads
//   in evidence order; V: Fnv64 over the %016x bit strings of every likelihood, allele-major;
//   G: the log10 GLs as %016x bits joined by ','; P: the PLs joined by ','; A: the annotation
//   likelihoods' evidence count and the names of the reads after the first n; W: Fnv64 as V over
//   the annotation likelihoods.
// REGION CASE TEXT: "NOREADS", "EXC", "NOVAR", "NOGT", "REXC" as hc-realign-fixtures.jsh; "GEXC"
//   when assignGenotypeLikelihoods throws; else "G <ploidy> <nevents>" followed by " " + each
//   event text (space-separated).
// OUTPUTS: genotyping_regions.tsv  "case <i> <case text>" for the first N_EXPLICIT cases;
//          genotyping_digests.tsv  "<i> <fnv64(case text)>" per case, then
//            "total <N_GENOTYPED> <fnv64 over every case text + '\n'>";
//          genotyping_hand.tsv (tab-separated):
//            "case <id> <ploidy> <maxGenotypeCount> <refStart> <winStart> <winEnd> <ref bases>";
//            "hap <id> <isRef 0/1> <alignStart> <cigar> <score %016x> <bases>" in allele order;
//            "read <id> <name> <start> <cigar> <mapq> <values %016x joined by ','>" (bases 'A',
//              quals 30, flags 0, contig h0, read group rg1);
//            "filt <id> <name> <start> <cigar> <mapq>" (MQ-filtered reads, same form);
//            "out <id> <event text, tab-separated>" per event, or "exc <id> <exception class>".
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.filters.ReadFilterLibrary;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.annotator.InfoFieldAnnotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeLikelihoodCalculator;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.dragstr.DragstrReferenceAnalyzer;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.GenotypePriorCalculator;
import org.broadinstitute.hellbender.utils.genotyper.IndexedAlleleList;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_EXPLICIT = 200;
int N_GENOTYPED = 2000;
/open scripts/oracle/hc-assembly-gen.jsh

CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
SWParameters SW = HC_ARGS.getReadToHaplotypeSWParameters();
Logger LOGGER = LogManager.getLogger("hc-genotyping-fixtures");
IndexedSampleList SAMPLES = new IndexedSampleList("S");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
ReadLikelihoodCalculationEngine LK_ENGINE = AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(HC_ARGS.likelihoodArgs,
        HC_ARGS.fbargs, !HC_ARGS.softClipLowQualityEnds, HC_ARGS.likelihoodArgs.likelihoodEngineImplementation);
System.out.println("defaults: ploidy " + HC_ARGS.standardArgs.genotypeArgs.samplePloidy + ", max genotype count "
        + HC_ARGS.standardArgs.genotypeArgs.maxGenotypeCount + ", overlap margin " + HC_ARGS.informativeReadOverlapMargin
        + ", max mnp distance " + HC_ARGS.maxMnpDistance + ", spanning events " + !HC_ARGS.disableSpanningEventGenotyping);

String hex(long v) { return String.format("%016x", v); }
String bits(double d) { return hex(Double.doubleToRawLongBits(d)); }

String valuesFnv(AlleleLikelihoods<GATKRead, Allele> lk) {
    Fnv64 f = new Fnv64();
    LikelihoodMatrix<GATKRead, Allele> m = lk.sampleMatrix(0);
    for (int a = 0; a < lk.numberOfAlleles(); a++)
        for (int r = 0; r < m.evidenceCount(); r++) f.bytes(bits(m.get(a, r)).getBytes());
    return hex(f.finish());
}

Field SUBSET_FIELD;
{
    SUBSET_FIELD = AlleleLikelihoods.class.getDeclaredField("subsettedGenomicLoc");
    SUBSET_FIELD.setAccessible(true);
}

// state shared by the capture classes for the region being genotyped
List<String> EVENTS = new ArrayList<>();
StringBuilder CUR = null;
List<Haplotype> CUR_HAPS = null;
int CUR_N = 0;
String SEP = " ";

class CaptureAnnotation implements InfoFieldAnnotation {
    public List<String> getKeyNames() { return List.of("CAPTURE"); }
    public Map<String, Object> annotate(final ReferenceContext ref, final VariantContext vc,
                                        final AlleleLikelihoods<GATKRead, Allele> readLikelihoods) {
        List<GATKRead> ev = readLikelihoods.sampleEvidence(0);
        LikelihoodMatrix<GATKRead, Allele> m = readLikelihoods.sampleMatrix(0);
        for (int r = CUR_N; r < ev.size(); r++)
            for (int a = 0; a < readLikelihoods.numberOfAlleles(); a++)
                if (m.get(a, r) != 0.0) throw new IllegalStateException("added read not at 0");
        CUR.append(SEP).append("A").append(SEP).append(ev.size());
        for (int r = CUR_N; r < ev.size(); r++) CUR.append(SEP).append(ev.get(r).getName());
        CUR.append(SEP).append("W").append(SEP).append(valuesFnv(readLikelihoods));
        EVENTS.add(CUR.toString());
        CUR = null;
        return Collections.emptyMap();
    }
}

class CaptureEngine extends HaplotypeCallerGenotypingEngine {
    final int ploidy;
    CaptureEngine(HaplotypeCallerArgumentCollection args) {
        super(args, SAMPLES, false, false);
        ploidy = args.standardArgs.genotypeArgs.samplePloidy;
        setAnnotationEngine(new VariantAnnotatorEngine(List.of(new CaptureAnnotation()), null, Collections.emptyList(), false, false));
    }
    @Override
    protected GenotypesContext calculateGLsForThisEvent(final AlleleLikelihoods<GATKRead, Allele> rl, final VariantContext mergedVC,
                                                        final List<Allele> noCallAlleles, final byte[] paddedReference,
                                                        final int offsetForRefIntoEvent, final DragstrReferenceAnalyzer dragstrs) {
        GenotypesContext g = super.calculateGLsForThisEvent(rl, mergedVC, noCallAlleles, paddedReference, offsetForRefIntoEvent, dragstrs);
        if (CUR != null) throw new IllegalStateException("previous event not annotated");
        if (!rl.alleles().equals(mergedVC.getAlleles())) throw new IllegalStateException("likelihood allele order");
        int loc = mergedVC.getStart();
        StringBuilder sb = new StringBuilder();
        sb.append("E").append(SEP).append(loc).append(SEP).append(mergedVC.getEnd()).append(SEP)
          .append(mergedVC.getAlleles().stream().map(Allele::toString).collect(Collectors.joining(",")));
        SimpleInterval o;
        try { o = (SimpleInterval) SUBSET_FIELD.get(rl); } catch (IllegalAccessException ex) { throw new RuntimeException(ex); }
        sb.append(SEP).append("O").append(SEP).append(o.getStart()).append(SEP).append(o.getEnd());
        Map<Allele, List<Haplotype>> mapper = AssemblyBasedCallerUtils.createAlleleMapper(mergedVC, loc, CUR_HAPS, true);
        mapper.keySet().retainAll(mergedVC.getAlleles());
        sb.append(SEP).append("M").append(SEP).append(mapper.entrySet().stream()
                .map(e -> e.getKey() + "=" + e.getValue().stream().map(h -> String.valueOf(CUR_HAPS.indexOf(h)))
                        .collect(Collectors.joining(".")))
                .collect(Collectors.joining("|")));
        List<GATKRead> ev = rl.sampleEvidence(0);
        sb.append(SEP).append("R").append(SEP).append(ev.size());
        for (GATKRead r : ev) sb.append(SEP).append(r.getName());
        sb.append(SEP).append("V").append(SEP).append(valuesFnv(rl));
        double[] gls = GenotypeLikelihoodCalculator.log10GenotypeLikelihoods(ploidy, rl.sampleMatrix(0)).getAsVector();
        sb.append(SEP).append("G").append(SEP).append(Arrays.stream(gls).mapToObj(d -> bits(d)).collect(Collectors.joining(",")));
        int[] pls = g.get(0).getPL();
        sb.append(SEP).append("P").append(SEP).append(Arrays.stream(pls).mapToObj(String::valueOf).collect(Collectors.joining(",")));
        CUR = sb;
        CUR_N = ev.size();
        return g;
    }
    @Override
    public VariantContext calculateGenotypes(final VariantContext vc, final GenotypePriorCalculator gpc, final List<Event> givenAlleles) {
        return vc;
    }
}

HaplotypeCallerArgumentCollection argsWith(int ploidy, int maxGenotypeCount) {
    HaplotypeCallerArgumentCollection a = new HaplotypeCallerArgumentCollection();
    a.standardArgs.genotypeArgs.samplePloidy = ploidy;
    a.standardArgs.genotypeArgs.maxGenotypeCount = maxGenotypeCount;
    return a;
}
CaptureEngine DIPLOID = new CaptureEngine(argsWith(2, 1024));
CaptureEngine HAPLOID = new CaptureEngine(argsWith(1, 1024));

// runs the engine; returns the event texts (throws what GATK throws)
List<String> genotype(CaptureEngine eng, List<Haplotype> haps, AlleleLikelihoods<GATKRead, Haplotype> lk, List<GATKRead> filtered,
                      byte[] ref, SimpleInterval refLoc, SimpleInterval window, SAMFileHeader header, String sep) {
    EVENTS.clear();
    CUR = null;
    CUR_HAPS = haps;
    SEP = sep;
    Map<String, List<GATKRead>> filt = new HashMap<>();
    filt.put("S", new ArrayList<>(filtered));
    eng.assignGenotypeLikelihoods(haps, lk, filt, ref, refLoc, window, new FeatureContext(), Collections.emptyList(), false, 0, header,
            false, new HashSet<>(), lk);
    if (CUR != null) throw new IllegalStateException("last event not annotated");
    return new ArrayList<>(EVENTS);
}

String caseText(int i, Case c) throws Exception {
    AssemblyRegion region = new AssemblyRegion(new SimpleInterval("t" + i, c.s, c.e), true, 100, HEADER);
    for (int j = 0; j < c.reads.size(); j++) {
        GATKRead r = build(c.reads.get(j), i);
        if (i % 4 == 1 && j % 5 == 2) r.setMappingQuality(15);
        if (i % 4 == 2 && j % 3 == 0 && r.isPaired()) r.setMatePosition("t" + ((i + 1) % N_CASES), c.reads.get(j).mateStart);
        if (i % 5 == 4 && j % 6 == 0) r.setMappingQuality(30);
        if (i % 3 == 0 && j % 4 == 1) {
            int n = r.getLength();
            byte[] bi = new byte[n], bd = new byte[n];
            for (int k = 0; k < n; k++) { bi[k] = (byte) ((7 * k + 3 * j + i) % 94); bd[k] = (byte) ((13 * k + j + 5 * i) % 94); }
            ReadUtils.setInsertionBaseQualities(r, bi);
            ReadUtils.setDeletionBaseQualities(r, bd);
        }
        region.add(r);
    }
    if (region.size() == 0) return "NOREADS";
    AssemblyResultSet set;
    AssemblyResultSet trimmed;
    AssemblyRegion rg;
    AlleleLikelihoods<GATKRead, Haplotype> lk;
    Set<GATKRead> filtered = new LinkedHashSet<>();
    try {
        set = AssemblyBasedCallerUtils.assembleReads(region, HC_ARGS, HEADER, SAMPLES, LOGGER, REF, ENGINE, ALIGNER,
                true, HC_ARGS.fbargs, false);
        SortedSet<Event> events = set.getVariationEvents(0);
        AssemblyRegionTrimmer.Result tr = TRIMMER.trim(region, events, new ReferenceContext(REF_SOURCE, region.getPaddedSpan()));
        if (!tr.isVariationPresent()) return "NOVAR";
        trimmed = set.trimTo(tr.getVariantRegion());
        rg = trimmed.getRegionForGenotyping();
        List<GATKRead> stubs = rg.getReads().stream()
                .filter(r -> AlignmentUtils.unclippedReadLength(r) < AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING)
                .collect(Collectors.toList());
        rg.removeAll(stubs);
        for (GATKRead rec : rg.getReads()) {
            if (AlignmentUtils.unclippedReadLength(rec) < 10 || rec.getMappingQuality() < HC_ARGS.mappingQualityThreshold
                    || !ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE.test(rec)) {
                filtered.add(rec);
            }
        }
        rg.removeAll(filtered);
        if (!(trimmed.isVariationPresent() && rg.size() > 0)) return "NOGT";
        Map<String, List<GATKRead>> reads = AssemblyBasedCallerUtils.splitReadsBySample(SAMPLES, HEADER, rg.getReads());
        lk = LK_ENGINE.computeReadLikelihoods(trimmed, SAMPLES, reads, true);
    } catch (RuntimeException ex) {
        System.out.println("case " + i + " EXC " + ex);
        return "EXC";
    }
    if (!lk.alleles().equals(trimmed.getHaplotypeList())) throw new IllegalStateException("allele order");
    try {
        Map<GATKRead, GATKRead> re = AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype(lk, trimmed.getReferenceHaplotype(),
                trimmed.getPaddedReferenceLoc(), ALIGNER, SW);
        lk.changeEvidence(re);
    } catch (RuntimeException ex) {
        System.out.println("case " + i + " REXC " + ex);
        return "REXC";
    }
    int ploidy = i % 4 == 3 ? 1 : 2;
    List<String> evs;
    try {
        evs = genotype(ploidy == 1 ? HAPLOID : DIPLOID, lk.alleles(), lk, new ArrayList<>(filtered),
                trimmed.getFullReferenceWithPadding(), trimmed.getPaddedReferenceLoc(), rg.getSpan(), HEADER, " ");
    } catch (RuntimeException ex) {
        System.out.println("case " + i + " GEXC " + ex);
        return "GEXC";
    }
    StringBuilder sb = new StringBuilder("G " + ploidy + " " + evs.size());
    for (String e : evs) sb.append(' ').append(e);
    return sb.toString();
}

int[] STATS = new int[8];
long EVENTS_TOTAL = 0, MULTI = 0, SPANDEL = 0, ADDED = 0, EXTENDED = 0;
List<String> explicitRows = new ArrayList<>();
List<String> digests = new ArrayList<>();
Fnv64 total = new Fnv64();
long t0 = System.currentTimeMillis();
for (int i = 0; i < N_GENOTYPED; i++) {
    String text = caseText(i, CASES.get(i));
    if (text.equals("NOREADS")) STATS[0]++;
    else if (text.equals("EXC")) STATS[1]++;
    else if (text.equals("NOVAR")) STATS[2]++;
    else if (text.equals("NOGT")) STATS[3]++;
    else if (text.equals("REXC")) STATS[5]++;
    else if (text.equals("GEXC")) STATS[6]++;
    else {
        STATS[4]++;
        for (String e : text.split(" E ")) {
            if (e.startsWith("G ")) continue;
            EVENTS_TOTAL++;
            String[] t = e.split(" ");
            String[] alleles = t[2].split(",");
            if (alleles.length > 2) MULTI++;
            if (Arrays.asList(alleles).contains("*")) SPANDEL++;
            if (alleles[0].length() > 2) EXTENDED++;
            int a = Arrays.asList(t).indexOf("A");
            int r = Arrays.asList(t).indexOf("R");
            ADDED += Integer.parseInt(t[a + 1]) - Integer.parseInt(t[r + 1]);
        }
    }
    if (i < N_EXPLICIT) explicitRows.add("case\t" + i + "\t" + text);
    Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
    digests.add(i + "\t" + hex(one.finish()));
    total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_GENOTYPED + "\t" + hex(total.finish()));
Files.write(Paths.get(OUT_DIR + "genotyping_regions.tsv"), explicitRows);
Files.write(Paths.get(OUT_DIR + "genotyping_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("seconds: " + (System.currentTimeMillis() - t0) / 1000.0);
System.out.println("no reads: " + STATS[0] + "; exceptions: " + STATS[1] + "; no variation in span: " + STATS[2]
        + "; not genotyped: " + STATS[3] + "; realignment exceptions: " + STATS[5] + "; genotyping exceptions: " + STATS[6]
        + "; genotyped: " + STATS[4] + " regions, " + EVENTS_TOTAL + " events (" + MULTI + " multi-allelic, " + SPANDEL
        + " with *, " + EXTENDED + " with a reference of 2+ bases), " + ADDED + " MQ-filtered reads added for annotation");

// ---- hand cases ------------------------------------------------------------------------------
List<String> hand = new ArrayList<>();
SAMFileHeader HH = new SAMFileHeader();
{
    HH.setSequenceDictionary(new SAMSequenceDictionary(List.of(new SAMSequenceRecord("h0", 100000))));
    SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
    rg.setSample("S");
    HH.addReadGroup(rg);
}

String R0 = "ACGTTGCAAGCTTACGGATCCAGTACGATCGTAGCTAGGCATCGATCGAATTCCGGAATGCATGCTAGCTTGACCGTAAC";
if (R0.length() != 80) throw new IllegalStateException("R0 length " + R0.length());
int REF_START = 1001;

Haplotype hap(String bases, boolean isRef, String cigar, double score) {
    Haplotype h = new Haplotype(bases.getBytes(), isRef);
    h.setCigar(TextCigarCodec.decode(cigar));
    h.setAlignmentStartHapwrtRef(0);
    h.setScore(score);
    return h;
}
// R0 with ref bases [from, to) replaced by `with`
String edit(String r, int from, int to, String with) { return r.substring(0, from) + with + r.substring(to); }
char other(char b, int k) { String s = "ACGT".replace(String.valueOf(b), ""); return s.charAt(k); }

GATKRead handRead(String name, int start, String cigar, int mapq) {
    int n = TextCigarCodec.decode(cigar).getReadLength();
    byte[] b = new byte[n], q = new byte[n];
    Arrays.fill(b, (byte) 'A');
    Arrays.fill(q, (byte) 30);
    GATKRead r = ArtificialReadUtils.createArtificialRead(HH, name, 0, start, b, q, cigar);
    r.setMappingQuality(mapq);
    r.setReadGroup("rg1");
    return r;
}

// deterministic likelihoods: a few ties, one -inf, read r favours haplotype r % nh
double value(int r, int a, int nh) {
    if (r == 3 && a == 1) return Double.NEGATIVE_INFINITY;
    if (r % 5 == 4) return -2.5;
    double v = -1.0 - ((r * 7 + a * 13) % 17) * 0.37;
    return a == r % nh ? v + 3.0 : v;
}

void handCase(String id, int ploidy, int maxGt, String ref, int winStart, int winEnd, List<Haplotype> haps,
              List<GATKRead> reads, List<GATKRead> filtered) {
    hand.add("case\t" + id + "\t" + ploidy + "\t" + maxGt + "\t" + REF_START + "\t" + winStart + "\t" + winEnd + "\t" + ref);
    for (Haplotype h : haps)
        hand.add("hap\t" + id + "\t" + (h.isReference() ? 1 : 0) + "\t" + h.getAlignmentStartHapwrtRef() + "\t"
                + h.getCigar() + "\t" + bits(h.getScore()) + "\t" + h.getBaseString());
    Map<String, List<GATKRead>> ev = new HashMap<>();
    ev.put("S", new ArrayList<>(reads));
    AlleleLikelihoods<GATKRead, Haplotype> lk = new AlleleLikelihoods<>(SAMPLES, new IndexedAlleleList<>(haps), ev);
    LikelihoodMatrix<GATKRead, Haplotype> m = lk.sampleMatrix(0);
    for (int r = 0; r < reads.size(); r++) {
        GATKRead rd = reads.get(r);
        StringBuilder v = new StringBuilder();
        for (int a = 0; a < haps.size(); a++) {
            double x = value(r, a, haps.size());
            m.set(a, r, x);
            if (a > 0) v.append(',');
            v.append(bits(x));
        }
        hand.add("read\t" + id + "\t" + rd.getName() + "\t" + rd.getStart() + "\t" + rd.getCigar() + "\t" + rd.getMappingQuality() + "\t" + v);
    }
    for (GATKRead rd : filtered)
        hand.add("filt\t" + id + "\t" + rd.getName() + "\t" + rd.getStart() + "\t" + rd.getCigar() + "\t" + rd.getMappingQuality());
    try {
        List<String> evs = genotype(new CaptureEngine(argsWith(ploidy, maxGt)), haps, lk, filtered, ref.getBytes(),
                new SimpleInterval("h0", REF_START, REF_START + ref.length() - 1), new SimpleInterval("h0", winStart, winEnd), HH, "\t");
        for (String e : evs) hand.add("out\t" + id + "\t" + e);
        System.out.println("hand " + id + ": " + evs.size() + " events");
    } catch (RuntimeException ex) {
        hand.add("exc\t" + id + "\t" + ex.getClass().getSimpleName());
        System.out.println("hand " + id + ": " + ex);
    }
}

// reads around one site: spanning reads plus margin probes for an event at `p` (ref index) with a
// reference allele of `refLen` bases
List<GATKRead> readsAround(int p, int refLen, int nSpan) {
    List<GATKRead> out = new ArrayList<>();
    int s = REF_START + p, e = s + refLen - 1;
    for (int k = 0; k < nSpan; k++) out.add(handRead("s" + k, Math.max(REF_START, s - 25 + 3 * k), "40M", 60));
    out.add(handRead("inL", s - 2 - 9, "10M", 60));   // ends at start - 2: retained
    out.add(handRead("outL", s - 3 - 9, "10M", 60));  // ends at start - 3: not retained
    out.add(handRead("inR", e + 2, "10M", 60));       // starts at end + 2: retained
    out.add(handRead("outR", e + 3, "10M", 60));      // starts at end + 3: not retained
    out.add(handRead("soft", e + 3, "5S10M", 60));    // soft clip reaching back: not retained (aligned start)
    return out;
}
List<GATKRead> filteredAround(int p) {
    int s = REF_START + p;
    return List.of(handRead("f1", s - 10, "20M", 10), handRead("f2", s + 30, "20M", 10), handRead("f3", s - 12, "10M", 15));
}

double NAN = Double.NaN;
// 1. an insertion, two deletions and a SNP starting at one site (reference extended to 3 bases);
//    a SNP outside the window is skipped
{
    int p = 30;
    List<Haplotype> haps = List.of(
            hap(R0, true, "80M", NAN),
            hap(edit(R0, 31, 33, ""), false, "31M2D47M", -1.0),
            hap(edit(R0, 31, 31, "TTT"), false, "31M3I49M", -2.0),
            hap(edit(R0, 30, 31, String.valueOf(other(R0.charAt(30), 0))), false, "80M", -3.0),
            hap(edit(R0, 31, 32, ""), false, "31M1D48M", -4.0),
            hap(edit(R0, 5, 6, String.valueOf(other(R0.charAt(5), 1))), false, "80M", -5.0));
    handCase("insdel", 2, 1024, R0, REF_START + 10, REF_START + 69, haps, readsAround(p, 3, 8), filteredAround(p));
    handCase("haploid", 1, 1024, R0, REF_START + 10, REF_START + 69, haps, readsAround(p, 3, 8), filteredAround(p));
}
// 2. spanning deletions: a 5-base deletion at 20 (bases 21-25) covering a SNP at 23; the same
//    deletion with a SNP at 40; a deletion followed by an insertion (D then I)
{
    String del = edit(R0, 21, 26, "");
    List<Haplotype> haps = List.of(
            hap(R0, true, "80M", NAN),
            hap(del, false, "21M5D54M", -1.0),
            hap(edit(R0, 23, 24, String.valueOf(other(R0.charAt(23), 2))), false, "80M", -2.0),
            hap(edit(del, 35, 36, String.valueOf(other(del.charAt(35), 0))), false, "21M5D54M", -3.0),
            hap(edit(R0, 21, 26, "GG"), false, "21M5D2I54M", -4.0));
    handCase("spandel", 2, 1024, R0, REF_START + 10, REF_START + 69, haps, readsAround(23, 1, 10), filteredAround(23));
    handCase("spandel1", 1, 1024, R0, REF_START + 10, REF_START + 69, haps, readsAround(23, 1, 10), filteredAround(23));
}
// 3. eight alternate alleles at one site (3 SNPs, insertions of 1, 2 and 4 bases, deletions of 1
//    and 3 bases): 9 alleles, 45 diploid genotypes, under the 1024 cut
List<Haplotype> eightAlts() {
    int p = 40;
    char b = R0.charAt(p);
    return List.of(
            hap(R0, true, "80M", NAN),
            hap(edit(R0, p, p + 1, String.valueOf(other(b, 0))), false, "80M", -1.0),
            hap(edit(R0, p, p + 1, String.valueOf(other(b, 1))), false, "80M", -2.0),
            hap(edit(R0, p, p + 1, String.valueOf(other(b, 2))), false, "80M", -3.0),
            hap(edit(R0, p + 1, p + 1, "G"), false, "41M1I39M", -4.0),
            hap(edit(R0, p + 1, p + 1, "TA"), false, "41M2I39M", -5.0),
            hap(edit(R0, p + 1, p + 1, "CCAT"), false, "41M4I39M", -6.0),
            hap(edit(R0, p + 1, p + 2, ""), false, "41M1D38M", -7.0),
            hap(edit(R0, p + 1, p + 4, ""), false, "41M3D36M", -8.0));
}
handCase("alts8", 2, 1024, R0, REF_START + 10, REF_START + 69, eightAlts(), readsAround(40, 4, 14), filteredAround(40));
// 4. the genotype-count cut: --max-genotype-count 10 allows 4 alleles at ploidy 2; the alleles
//    are ranked by their best and second-best haplotype scores (ties on the best score, an allele
//    with two haplotypes, a NaN score)
{
    List<Haplotype> e = eightAlts();
    int p = 40;
    List<Haplotype> haps = List.of(
            e.get(0),
            hap(e.get(1).getBaseString(), false, "80M", -2.0),
            hap(e.get(2).getBaseString(), false, "80M", -1.0),
            hap(e.get(3).getBaseString(), false, "80M", -2.0),
            hap(e.get(4).getBaseString(), false, "41M1I39M", -0.5),
            hap(e.get(7).getBaseString(), false, "41M1D38M", NAN),
            hap(edit(e.get(3).getBaseString(), 60, 61, String.valueOf(other(R0.charAt(60), 0))), false, "80M", -3.0),
            hap(edit(e.get(1).getBaseString(), 60, 61, String.valueOf(other(R0.charAt(60), 1))), false, "80M", -4.0));
    handCase("cut", 2, 10, R0, REF_START + 10, REF_START + 69, haps, readsAround(p, 2, 10), filteredAround(p));
    handCase("cut1", 1, 3, R0, REF_START + 10, REF_START + 69, haps, readsAround(p, 2, 10), filteredAround(p));
    // the deletion's haplotype scored -2 too: three alleles tie on the best score and the
    // second-best scores (-3, -4, none = -inf) decide which one stays at 4 alleles
    List<Haplotype> tied = new ArrayList<>(haps);
    tied.set(5, hap(e.get(7).getBaseString(), false, "41M1D38M", -2.0));
    handCase("cut4", 1, 4, R0, REF_START + 10, REF_START + 69, tied, readsAround(p, 2, 10), filteredAround(p));
}
Files.write(Paths.get(OUT_DIR + "genotyping_hand.tsv"), hand);

REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
