// Generates the read-likelihood fixtures for crates/rgatk-hc (tests/data/likelihood_values.tsv,
// likelihood_quals.tsv, likelihood_digests.tsv, likelihood_tandem.tsv): the generated assembly
// regions of hc-assembly-gen.jsh run through HaplotypeCallerEngine.callRegion's normal-mode steps up
// to and including the read likelihoods, with GATK 4.6.2.0's real classes:
//   the region pipeline of hc-region-trim-fixtures.jsh (assembleReads, getVariationEvents(0),
//     AssemblyRegionTrimmer.trim, getVariantRegion + trimTo, read stubs, filterNonPassingReads),
//   then, for a region that reaches genotyping, the likelihood engine HaplotypeCallerEngine builds
//     (HaplotypeCallerEngine.java:337): AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(
//     hcArgs.likelihoodArgs, hcArgs.fbargs, !hcArgs.softClipLowQualityEnds,
//     hcArgs.likelihoodArgs.likelihoodEngineImplementation) with a default
//     HaplotypeCallerArgumentCollection (PairHMMLikelihoodCalculationEngine, FASTEST_AVAILABLE ->
//     LoglessPairHMM on macOS arm64, PCR CONSERVATIVE, GCP 10, -4.5, threshold 18),
//   computeReadLikelihoods(trimmedSet, samples, splitReadsBySample(regionForGenotyping reads), true)
//     (HaplotypeCallerEngine.java:918): modifyReadQualities, the PairHMM, normalizeLikelihoods,
//     filterPoorlyModeledEvidence.
// The HMM-ready qualities are GATK's own: the PairHMM's debug output stream (set by reflection on
// the engine's private pairHMM; PairHMM.writeToResultsFileIfApplicable) prints the bases, quals,
// insertion and deletion GOPs and GCPs of every processed read it scores.
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-likelihood-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/read_likelihoods.rs (generator in tests/common/asmgen.rs).
//
// READ CHANGES (no draws; after hc-assembly-gen.jsh's build): in case i, the j-th read of the
// case's read list gets
//   MAPQ 15                                   if i % 4 == 1 and j % 5 == 2;
//   its mate on contig "t<(i + 1) % N_CASES>" if i % 4 == 2, j % 3 == 0 and the read is paired
//     (these two as hc-region-trim-fixtures.jsh);
//   MAPQ 30                                   if i % 5 == 4 and j % 6 == 0 (caps base qualities);
//   BI and BD tags                            if i % 3 == 0 and j % 4 == 1, over the read's bases
//     (k = 0 .. length - 1): BI[k] = (7k + 3j + i) % 94, BD[k] = (13k + j + 5i) % 94, set with
//     ReadUtils.setInsertionBaseQualities / setDeletionBaseQualities.
//
// CASE TEXT (space-separated tokens): "NOREADS", "EXC", "NOVAR" (trimming finds no event in the
// active span), "NOGT" (trimmed but not reaching genotyping), else
//   G <nh> <haplotypes> <nreads> { <name> <q> <ins> <del> <values> } <nfiltered> { <name> }
// with <nh> the number of haplotypes and <haplotypes> the Fnv64 (%016x) over every haplotype of
// getHaplotypeList() of (isReference ? 'R' : 'A') + bases + '\n'; per read of the genotyping region
// (input order): its name, its HMM-ready base qualities, insertion and deletion GOPs as FASTQ
// strings (phred + 33), and its normalised likelihoods per haplotype as %016x bits joined by ','
// (or "F" when filterPoorlyModeledEvidence removed it); then the removed reads' names
// (filteredSampleEvidence order). Every GCP is checked to be 10.
//
// OUTPUTS: likelihood_values.tsv  "case <i> <compact text>" for the first N_EXPLICIT cases, the
//            compact text being the case text with each read's "<q> <ins> <del>" replaced by the
//            Fnv64 (%016x) of "<q> <ins> <del>", and, in a region of more than MAX_EXPLICIT_HAPS (16)
//            haplotypes, each read's values (not "F") by "h" + the Fnv64 of the values token;
//          likelihood_quals.tsv   "<i> <name> <q> <ins> <del>" for every read of the cases
//            i < N_QUAL_CASES and every BI/BD-tagged read of the cases i < N_EXPLICIT;
//          likelihood_digests.tsv "<i> <fnv64(case text)>" per case, then
//            "total <N_CASES> <fnv64 over every case text + '\n'>";
//          likelihood_tandem.tsv  "adj <rl> <getErrorModelAdjustedQual(rl, 3.0)>" for rl 0..20; the
//            hand cases and the first N_TANDEM_EXPLICIT generated cases as
//            "tr <bases> <offset> <unit> <repeat length>" (ReadLikelihoodCalculationEngine.
//            findTandemRepeatUnits); "trdigest <N_TANDEM> <fnv64 over every generated case's
//            '<bases> <offset> <unit> <rl>\n'>".
//
// TANDEM GENERATOR (XorShift64 from SEED ^ 0x7A4DL, rnd as hc-assembly-gen.jsh): per case
//   a = 1 + rnd(4); n = 1 + rnd(40); bases[k] = ACGT[rnd(a)];
//   if rnd(3) == 0: unit = 1 + rnd(4) bases ACGT[rnd(a)], copies = 2 + rnd(8), p = rnd(n);
//     bases[p + k] = unit[k % unit.length] for k < unit.length * copies while p + k < n;
//   offset = rnd(n).
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.filters.ReadFilterLibrary;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_EXPLICIT = 200;
int N_QUAL_CASES = 12;
int MAX_EXPLICIT_HAPS = 16;
int N_TANDEM = 50000;
int N_TANDEM_EXPLICIT = 400;
/open scripts/oracle/hc-assembly-gen.jsh

CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
Logger LOGGER = LogManager.getLogger("hc-likelihood-fixtures");
IndexedSampleList SAMPLES = new IndexedSampleList("S");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
ReadLikelihoodCalculationEngine LK_ENGINE = AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(HC_ARGS.likelihoodArgs,
        HC_ARGS.fbargs, !HC_ARGS.softClipLowQualityEnds, HC_ARGS.likelihoodArgs.likelihoodEngineImplementation);
if (!(LK_ENGINE instanceof PairHMMLikelihoodCalculationEngine)) throw new IllegalStateException("not the PairHMM engine");
ByteArrayOutputStream HMM_OUT = new ByteArrayOutputStream();
OutputStreamWriter HMM_WRITER = new OutputStreamWriter(HMM_OUT, java.nio.charset.StandardCharsets.ISO_8859_1);
{
    Field f = PairHMMLikelihoodCalculationEngine.class.getDeclaredField("pairHMM");
    f.setAccessible(true);
    PairHMM hmm = (PairHMM) f.get(LK_ENGINE);
    System.out.println("PairHMM: " + hmm.getClass().getName());
    hmm.setAndInitializeDebugOutputStream(HMM_WRITER);
}

String hex(long v) { return String.format("%016x", v); }
String fnvHex(String s) { Fnv64 f = new Fnv64(); f.bytes(s.getBytes()); return hex(f.finish()); }

long[] REMOVED = new long[1];
class Out { String full; String compact; List<String> qualRows = new ArrayList<>(); }

Out simple(String s) { Out o = new Out(); o.full = s; o.compact = s; return o; }

Out caseText(int i, Case c) throws Exception {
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
    if (region.size() == 0) return simple("NOREADS");
    AssemblyResultSet set = AssemblyBasedCallerUtils.assembleReads(region, HC_ARGS, HEADER, SAMPLES, LOGGER, REF, ENGINE, ALIGNER,
            true, HC_ARGS.fbargs, false);
    SortedSet<Event> events = set.getVariationEvents(0);
    AssemblyRegionTrimmer.Result tr = TRIMMER.trim(region, events, new ReferenceContext(REF_SOURCE, region.getPaddedSpan()));
    if (!tr.isVariationPresent()) return simple("NOVAR");
    AssemblyResultSet trimmed = set.trimTo(tr.getVariantRegion());
    AssemblyRegion rg = trimmed.getRegionForGenotyping();
    List<GATKRead> stubs = rg.getReads().stream()
            .filter(r -> AlignmentUtils.unclippedReadLength(r) < AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING)
            .collect(Collectors.toList());
    rg.removeAll(stubs);
    Set<GATKRead> filtered = new LinkedHashSet<>();
    for (GATKRead rec : rg.getReads()) {
        if (AlignmentUtils.unclippedReadLength(rec) < 10 || rec.getMappingQuality() < HC_ARGS.mappingQualityThreshold
                || !ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE.test(rec)) {
            filtered.add(rec);
        }
    }
    rg.removeAll(filtered);
    if (!(trimmed.isVariationPresent() && rg.size() > 0)) return simple("NOGT");

    // HaplotypeCallerEngine.java:890-918
    Map<String, List<GATKRead>> reads = AssemblyBasedCallerUtils.splitReadsBySample(SAMPLES, HEADER, rg.getReads());
    List<GATKRead> input = new ArrayList<>(reads.get("S"));
    HMM_WRITER.flush();
    HMM_OUT.reset();
    AlleleLikelihoods<GATKRead, Haplotype> lk = LK_ENGINE.computeReadLikelihoods(trimmed, SAMPLES, reads, true);
    HMM_WRITER.flush();
    List<String> lines = Arrays.stream(HMM_OUT.toString(java.nio.charset.StandardCharsets.ISO_8859_1).split("\n"))
            .filter(l -> !l.isEmpty() && !l.startsWith("#")).collect(Collectors.toList());

    List<Haplotype> haps = trimmed.getHaplotypeList();
    if (!lk.alleles().equals(haps)) throw new IllegalStateException("allele order");
    int nh = haps.size();
    if (lines.size() != nh * input.size()) throw new IllegalStateException("debug lines " + lines.size());
    Fnv64 hf = new Fnv64();
    for (Haplotype h : haps) { hf.bytes(((h.isReference() ? "R" : "A") + h.getBaseString() + "\n").getBytes()); }
    LikelihoodMatrix<GATKRead, Haplotype> m = lk.sampleMatrix(0);
    List<GATKRead> kept = lk.sampleEvidence(0);
    List<GATKRead> removed = lk.filteredSampleEvidence(0);

    StringBuilder full = new StringBuilder("G " + nh + " " + hex(hf.finish()) + " " + input.size());
    StringBuilder compact = new StringBuilder(full);
    Out o = new Out();
    int k = 0;
    for (int r = 0; r < input.size(); r++) {
        GATKRead read = input.get(r);
        String[] f = lines.get(r * nh).split(" ");
        if (!f[1].equals(read.getBasesString())) throw new IllegalStateException("read order");
        if (!f[5].chars().allMatch(ch -> ch == 10 + 33)) throw new IllegalStateException("gcp " + f[5]);
        for (int a = 0; a < nh; a++) {
            String[] g = lines.get(r * nh + a).split(" ");
            if (!g[2].equals(f[2]) || !g[3].equals(f[3]) || !g[4].equals(f[4])) throw new IllegalStateException("quals per hap");
        }
        String q3 = f[2] + " " + f[3] + " " + f[4];
        String vals;
        if (k < kept.size() && kept.get(k) == read) {
            StringBuilder v = new StringBuilder();
            for (int a = 0; a < nh; a++) {
                if (a > 0) v.append(',');
                v.append(hex(Double.doubleToRawLongBits(m.get(a, k))));
            }
            vals = v.toString();
            k++;
        } else {
            vals = "F";
        }
        full.append(' ').append(read.getName()).append(' ').append(q3).append(' ').append(vals);
        String cvals = vals.equals("F") || nh <= MAX_EXPLICIT_HAPS ? vals : "h" + fnvHex(vals);
        compact.append(' ').append(read.getName()).append(' ').append(fnvHex(q3)).append(' ').append(cvals);
        if (i < N_QUAL_CASES || (i < N_EXPLICIT && read.hasAttribute("BI"))) {
            o.qualRows.add(i + "\t" + read.getName() + "\t" + f[2] + "\t" + f[3] + "\t" + f[4]);
        }
    }
    if (k != kept.size()) throw new IllegalStateException("evidence order");
    REMOVED[0] += removed.size();
    String tail = " " + removed.size() + removed.stream().map(r -> " " + r.getName()).collect(Collectors.joining());
    full.append(tail);
    compact.append(tail);
    o.full = full.toString();
    o.compact = compact.toString();
    return o;
}

int[] STATS = new int[8];
List<String> values = new ArrayList<>();
List<String> qualRows = new ArrayList<>();
List<String> digests = new ArrayList<>();
Fnv64 total = new Fnv64();
long t0 = System.currentTimeMillis();
long readsScored = 0;
for (int i = 0; i < N_CASES; i++) {
    Out o;
    try {
        o = caseText(i, CASES.get(i));
    } catch (RuntimeException ex) {
        o = simple("EXC");
        System.out.println("case " + i + " EXC " + ex);
    }
    String text = o.full;
    if (text.equals("NOREADS")) STATS[0]++;
    else if (text.equals("EXC")) STATS[1]++;
    else if (text.equals("NOVAR")) STATS[2]++;
    else if (text.equals("NOGT")) STATS[3]++;
    else {
        STATS[4]++;
        String[] t = text.split(" ");
        readsScored += Integer.parseInt(t[3]);
        if (text.contains(" F ")) STATS[5]++;
    }
    if (i < N_EXPLICIT) values.add("case\t" + i + "\t" + o.compact);
    qualRows.addAll(o.qualRows);
    Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
    digests.add(i + "\t" + hex(one.finish()));
    total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_CASES + "\t" + hex(total.finish()));
Files.write(Paths.get(OUT_DIR + "likelihood_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "likelihood_quals.tsv"), qualRows);
Files.write(Paths.get(OUT_DIR + "likelihood_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("seconds: " + (System.currentTimeMillis() - t0) / 1000.0);
System.out.println("no reads: " + STATS[0] + "; exceptions: " + STATS[1] + "; no variation in span: " + STATS[2]
        + "; not genotyped: " + STATS[3] + "; likelihoods: " + STATS[4] + " (reads scored " + readsScored
        + ", removed as poorly modelled " + REMOVED[0] + " in " + STATS[5] + " regions)");

// ---- findTandemRepeatUnits and the PCR error model table -------------------------------------
Method FTRU = ReadLikelihoodCalculationEngine.class.getDeclaredMethod("findTandemRepeatUnits", byte[].class, int.class);
FTRU.setAccessible(true);
Method ADJ = PairHMMLikelihoodCalculationEngine.class.getDeclaredMethod("getErrorModelAdjustedQual", int.class, double.class);
ADJ.setAccessible(true);

String tandem(byte[] bases, int offset) throws Exception {
    @SuppressWarnings("unchecked")
    org.apache.commons.lang3.tuple.Pair<byte[], Integer> p = (org.apache.commons.lang3.tuple.Pair<byte[], Integer>) FTRU.invoke(null, bases, offset);
    return new String(bases) + " " + offset + " " + new String(p.getLeft()) + " " + p.getRight();
}

List<String> tandemRows = new ArrayList<>();
for (int rl = 0; rl <= 20; rl++) tandemRows.add("adj\t" + rl + "\t" + (byte) ADJ.invoke(null, rl, 3.0));
// hand cases: the javadoc's TTCTT(C)CCC, a unit longer than the backward stretch, the last-computed
// maxBW when no unit repeats, the 20 cap, offsets at both ends
String[][] HAND = {
    {"TTCTTCCCC", "5"}, {"TTCTTCCCC", "4"}, {"TTCTTCCCC", "2"}, {"ACGTACGTAC", "3"}, {"ACGTACGTAC", "9"},
    {"ACGTTGCA", "3"}, {"A", "0"}, {"AC", "0"}, {"AC", "1"}, {"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "14"},
    {"ATATATATATATATATATATATATATATAT", "15"}, {"ACACACGTGTGT", "5"}, {"ACACACGTGTGT", "6"},
    {"CAGCAGCAGT", "8"}, {"GGGGAGGGG", "3"}, {"GGGGAGGGG", "4"}, {"TTTTTTTTTA", "8"}, {"ATTTTTTTTT", "0"},
};
for (String[] h : HAND) tandemRows.add("tr\t" + tandem(h[0].getBytes(), Integer.parseInt(h[1])).replace(' ', '\t'));
XorShift64 tg = new XorShift64(SEED ^ 0x7A4DL);
Fnv64 td = new Fnv64();
for (int c = 0; c < N_TANDEM; c++) {
    int a = 1 + rnd(tg, 4);
    int n = 1 + rnd(tg, 40);
    byte[] b = new byte[n];
    for (int k = 0; k < n; k++) b[k] = ACGT[rnd(tg, a)];
    if (rnd(tg, 3) == 0) {
        int ul = 1 + rnd(tg, 4);
        byte[] u = new byte[ul];
        for (int k = 0; k < ul; k++) u[k] = ACGT[rnd(tg, a)];
        int copies = 2 + rnd(tg, 8);
        int p = rnd(tg, n);
        for (int k = 0; k < ul * copies && p + k < n; k++) b[p + k] = u[k % ul];
    }
    int offset = rnd(tg, n);
    String row = tandem(b, offset);
    if (c < N_TANDEM_EXPLICIT) tandemRows.add("tr\t" + row.replace(' ', '\t'));
    td.bytes((row + "\n").getBytes());
}
tandemRows.add("trdigest\t" + N_TANDEM + "\t" + hex(td.finish()));
Files.write(Paths.get(OUT_DIR + "likelihood_tandem.tsv"), tandemRows);
System.out.println(tandemRows.get(tandemRows.size() - 1));

REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
