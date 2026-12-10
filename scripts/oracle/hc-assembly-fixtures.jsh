// Generates the local-assembly fixtures for crates/rgatk-hc (tests/data/assembly_values.tsv,
// tests/data/assembly_digests.tsv) by running GATK 4.6.2.0's real
// AssemblyBasedCallerUtils.assembleReads with a default (normal-mode) HaplotypeCallerArgumentCollection,
// hcArgs.createReadThreadingAssembler() and the Java Smith-Waterman aligner, on N_CASES generated
// assembly regions read from a real CachingIndexedFastaSequenceFile. Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-assembly-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/assembler.rs with tests/common/asmgen.rs (`gen_case` draws in
// the same order; both sides build the same text per case).
//
// GENERATOR: scripts/oracle/hc-assembly-gen.jsh (spec in its header), `/open`ed below.
//
// CASE TEXT: "<ps>-<pe> <refLocStart>-<refLocEnd> <kinfo> | <nHaps> | <hap> ; <hap> ..." with each
// haplotype of getHaplotypeList() (result-set order) as
// "<R|A>|<cigar>|<alignmentStartHapwrtRef>|<score bits %016x>|<bases>", or "EXC" when assembleReads
// throws. A non-reference haplotype's bases are written relative to the reference haplotype's as
// "~<common prefix length>:<middle>:<common suffix length>" (the suffix within what the prefix
// leaves of the shorter one), which is lossless. kinfo lists every kmer size createGraph tried, in order, as "<k>:<outcome>" joined by ','
// (F = FAILED (reference shorter than k), U = null (non-unique reference kmers), C = null (cycle
// after pruning), L = null (low-quality graph), R = JUST_ASSEMBLED_REFERENCE, V =
// ASSEMBLED_SOME_VARIATION). It is reconstructed from ReadThreadingAssembler.assemble (reflection)
// for the non-null results plus a replay of createGraph's null checks, and the two are cross-checked.
// EVENTS: getVariationEvents(0) as "<start>:<ref>><alt>" joined by ',' (Task 8), or "EXC".
//
// OUTPUTS: assembly_values.tsv  "case <i> <case text> <events>" for the first N_EXPLICIT cases;
//          assembly_digests.tsv "<i> <fnv64(case text)> <fnv64(events)>" per case, then
//          "total <N_CASES> <fnv64 over every case text + '\n'> <fnv64 over every events + '\n'>".
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_EXPLICIT = 300;
/open scripts/oracle/hc-assembly-gen.jsh

// ---- GATK objects ---------------------------------------------------------------------------
CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
Logger LOGGER = LogManager.getLogger("hc-assembly-fixtures");
IndexedSampleList SAMPLES = new IndexedSampleList("S");

Method ASSEMBLE = ReadThreadingAssembler.class.getDeclaredMethod("assemble", List.class, Haplotype.class, SAMFileHeader.class,
        SmithWatermanAligner.class, org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters.class);
ASSEMBLE.setAccessible(true);
Method EXPANDED = ReadThreadingAssembler.class.getDeclaredMethod("getExpandedKmerList");
EXPANDED.setAccessible(true);
Constructor<ReadThreadingGraph> RTG_CTOR = ReadThreadingGraph.class.getDeclaredConstructor(int.class, boolean.class, byte.class, int.class, int.class);
RTG_CTOR.setAccessible(true);
Method ADD_READ = AbstractReadThreadingGraph.class.getDeclaredMethod("addRead", GATKRead.class, SAMFileHeader.class);
ADD_READ.setAccessible(true);
Class<?> SFK = Class.forName("org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AbstractReadThreadingGraph$SequenceForKmers");
Constructor<?> SFK_CTOR = SFK.getDeclaredConstructor(String.class, byte[].class, int.class, int.class, int.class, boolean.class);
SFK_CTOR.setAccessible(true);
Method DET_NON_UNIQUE = ReadThreadingGraph.class.getDeclaredMethod("determineNonUniqueKmers", SFK, int.class);
DET_NON_UNIQUE.setAccessible(true);

// createGraph's null checks replayed for one kmer size: 'U', 'C', 'L' or null (non-null result).
Character nullReason(List<GATKRead> reads, byte[] ref, int k, boolean allowLowComplexity, boolean allowNonUnique) throws Exception {
    if (ref.length < k) return null;
    Object sfk = SFK_CTOR.newInstance("ref", ref, 0, ref.length, 1, true);
    if (!allowNonUnique && !((Collection<?>) DET_NON_UNIQUE.invoke(null, sfk, k)).isEmpty()) return 'U';
    ReadThreadingGraph g = RTG_CTOR.newInstance(k, false, (byte) 10, 1, -1);
    g.setThreadingStartOnlyAtExistingVertex(false);
    g.addSequence("ref", ref, 1, true);
    for (GATKRead r : reads) ADD_READ.invoke(g, r, HEADER);
    g.buildGraphIfNecessary();
    new LowWeightChainPruner<MultiDeBruijnVertex, MultiSampleEdge>(2).pruneLowWeightChains(g);
    if (g.hasCycles()) return 'C';
    if (!allowLowComplexity && g.isLowQualityGraph()) return 'L';
    return null;
}

// kinfo: the kmer sizes ReadThreadingAssembler.assemble tried and what each gave.
String kinfo(List<GATKRead> reads, Haplotype refHap) throws Exception {
    @SuppressWarnings("unchecked")
    List<AssemblyResult> results = (List<AssemblyResult>) ASSEMBLE.invoke(ENGINE, reads, refHap, HEADER, ALIGNER, SmithWatermanAlignmentConstants.STANDARD_NGS);
    byte[] ref = refHap.getBases();
    int next = 0;
    int[] first = { 10, 25 };
    // replay: first round, then escalation while nothing non-null
    List<String> out = new ArrayList<>();
    int nonNull = 0;
    for (int k : first) {
        Character why = nullReason(reads, ref, k, false, false);
        if (why != null) { out.add(k + ":" + why); continue; }
        AssemblyResult r = results.get(next++);
        nonNull++;
        out.add(k + ":" + code(r, k));
    }
    if (nonNull == 0) {
        int k = 35;
        for (int it = 1; it <= 6 && nonNull == 0; it++, k += 10) {
            boolean last = it == 6;
            Character why = nullReason(reads, ref, k, last, last);
            if (why != null) { out.add(k + ":" + why); continue; }
            AssemblyResult r = results.get(next++);
            nonNull++;
            out.add(k + ":" + code(r, k));
        }
    }
    if (next != results.size()) throw new IllegalStateException("kinfo replay disagrees with assemble: " + out + " vs " + results.size());
    return String.join(",", out);
}

String code(AssemblyResult r, int k) {
    switch (r.getStatus()) {
        case FAILED: return "F";
        case JUST_ASSEMBLED_REFERENCE: if (r.getKmerSize() != k) throw new IllegalStateException("k"); return "R";
        default: if (r.getKmerSize() != k) throw new IllegalStateException("k"); return "V";
    }
}

// A non-reference haplotype's bases relative to the reference haplotype's: common prefix length,
// the differing middle, common suffix length (the suffix taken from what the prefix leaves).
String diffBases(byte[] h, byte[] ref) {
    int max = Math.min(h.length, ref.length);
    int p = 0;
    while (p < max && h[p] == ref[p]) p++;
    int sfx = 0;
    while (sfx < max - p && h[h.length - 1 - sfx] == ref[ref.length - 1 - sfx]) sfx++;
    return "~" + p + ":" + new String(h, p, h.length - p - sfx) + ":" + sfx;
}

String hapText(Haplotype h, byte[] ref) {
    return (h.isReference() ? "R" : "A") + "|" + h.getCigar() + "|" + h.getAlignmentStartHapwrtRef() + "|"
            + String.format("%016x", Double.doubleToLongBits(h.getScore())) + "|"
            + (h.isReference() ? new String(h.getBases()) : diffBases(h.getBases(), ref));
}

int[] STATS = new int[16];
Map<String, Integer> KINFO_COUNTS = new TreeMap<>();
List<String> values = new ArrayList<>();
List<String> digests = new ArrayList<>();
Fnv64 totalText = new Fnv64();
Fnv64 totalEvents = new Fnv64();
long t0 = System.currentTimeMillis();
for (int i = 0; i < N_CASES; i++) {
    Case c = CASES.get(i);
    String text;
    String events;
    AssemblyRegion region = new AssemblyRegion(new SimpleInterval("t" + i, c.s, c.e), true, 100, HEADER);
    for (Rd rd : c.reads) region.add(build(rd, i));
    try {
        AssemblyResultSet set = AssemblyBasedCallerUtils.assembleReads(region, HC_ARGS, HEADER, SAMPLES, LOGGER, REF, ENGINE, ALIGNER,
                true, HC_ARGS.fbargs, false);
        List<GATKRead> corrected = region.getReads().stream().map(ReadClipper::hardClipSoftClippedBases).collect(Collectors.toList());
        String ki = kinfo(corrected, set.getReferenceHaplotype());
        List<Haplotype> haps = set.getHaplotypeList();
        StringBuilder sb = new StringBuilder();
        sb.append(set.getRegionForGenotyping().getPaddedSpan().getStart()).append('-').append(set.getRegionForGenotyping().getPaddedSpan().getEnd())
          .append(' ').append(set.getPaddedReferenceLoc().getStart()).append('-').append(set.getPaddedReferenceLoc().getEnd())
          .append(' ').append(ki).append(" | ").append(haps.size()).append(" | ")
          .append(haps.stream().map(h -> hapText(h, set.getReferenceHaplotype().getBases())).collect(Collectors.joining(" ; ")));
        text = sb.toString();
        KINFO_COUNTS.merge(ki, 1, Integer::sum);
        if (haps.size() == 1) STATS[0]++;
        if (haps.size() > 128) STATS[1]++;
        if (haps.size() == 129) STATS[2]++;
        if (set.getReferenceHaplotype() != haps.get(haps.size() - 1)) STATS[3]++;
        try {
            events = set.getVariationEvents(0).stream().map(ev -> ev.getStart() + ":" + ev.refAllele().getBaseString() + ">" + ev.altAllele().getBaseString())
                    .collect(Collectors.joining(","));
        } catch (RuntimeException ex) {
            events = "EXC";
            STATS[5]++;
        }
    } catch (RuntimeException ex) {
        text = "EXC";
        events = "EXC";
        STATS[4]++;
        System.out.println("case " + i + " EXC " + ex);
    }
    if (i < N_EXPLICIT) values.add("case\t" + i + "\t" + text + "\t" + events);
    Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
    Fnv64 oneE = new Fnv64(); oneE.bytes(events.getBytes());
    digests.add(i + "\t" + String.format("%016x", one.finish()) + "\t" + String.format("%016x", oneE.finish()));
    totalText.bytes(text.getBytes()); totalText.bytes(new byte[] { '\n' });
    totalEvents.bytes(events.getBytes()); totalEvents.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_CASES + "\t" + String.format("%016x", totalText.finish()) + "\t" + String.format("%016x", totalEvents.finish()));
Files.write(Paths.get(OUT_DIR + "assembly_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "assembly_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("seconds: " + (System.currentTimeMillis() - t0) / 1000.0);
System.out.println("reference only: " + STATS[0] + "; > 128 haplotypes: " + STATS[1] + " (129: " + STATS[2] + "); ref not last: " + STATS[3]
        + "; assembleReads threw: " + STATS[4] + "; events threw: " + STATS[5]);
KINFO_COUNTS.forEach((k, v) -> System.out.println("kinfo " + k + "\t" + v));
REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
