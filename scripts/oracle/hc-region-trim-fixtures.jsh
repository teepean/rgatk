// Generates the per-region pipeline fixtures for crates/rgatk-hc (tests/data/region_trim_values.tsv,
// tests/data/region_trim_digests.tsv): the generated assembly regions of hc-assembly-gen.jsh run
// through HaplotypeCallerEngine.callRegion's normal-mode steps after assembly, with GATK 4.6.2.0's
// real classes:
//   AssemblyBasedCallerUtils.assembleReads (as hc-assembly-fixtures.jsh),
//   AssemblyResultSet.getVariationEvents(0),
//   AssemblyRegionTrimmer.trim (default AssemblyRegionArgumentCollection, the reads header's
//     dictionary) with new ReferenceContext(ReferenceDataSource.of(FASTA), region.getPaddedSpan()),
//     as AssemblyRegionWalker builds it,
//   Result.getVariantRegion (AssemblyRegion.trim) and AssemblyResultSet.trimTo,
//   the read-stub removal and filterNonPassingReads of HaplotypeCallerEngine.java:858-866 and
//     1136-1153 (filterNonPassingReads is a protected engine method: its body is replayed with
//     AlignmentUtils.unclippedReadLength, the threshold 10, the default
//     mappingQualityThreshold 20 and ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE),
//   reaches genotyping = trimmed set isVariationPresent() && reads remain.
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-region-trim-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/trimmer.rs (generator in tests/common/asmgen.rs).
//
// READ CHANGES (no draws; after hc-assembly-gen.jsh's build): in case i, the j-th read of the
// case's read list gets
//   MAPQ 15                                   if i % 4 == 1 and j % 5 == 2;
//   its mate on contig "t<(i + 1) % N_CASES>" if i % 4 == 2, j % 3 == 0 and the read is paired.
//
// CASE TEXT: "NOREADS" for a region without reads (callRegion returns before assembling), "EXC"
// when any step throws, else
//   "<events> | NOVAR"   when trimming finds no event in the active span, or
//   "<events> | <vs>-<ve> <ps>-<pe> | <n> | <hap> ; ... | <reads> | <filtered> | <reach>"
// with <events> getVariationEvents(0) as "<start>:<ref>><alt>" joined by ','; vs-ve and ps-pe the
// trimmer's variant span and padded span; the trimmed haplotypes in getHaplotypeList() order as
// "<R|A>|<cigar>|<alignmentStartHapwrtRef>|<score bits %016x>|<bases>" (non-reference bases as
// "~<prefix>:<middle>:<suffix>" against the trimmed reference, as hc-assembly-fixtures.jsh);
// <reads> the genotyping region's reads after stub removal and filtering as
// "<name>@<start>:<cigar>" joined by ','; <filtered> the names filterNonPassingReads returned,
// joined by ','; <reach> 1 or 0.
//
// OUTPUTS: region_trim_values.tsv  "case <i> <case text>" for the first N_EXPLICIT cases;
//          region_trim_digests.tsv "<i> <fnv64(case text)>" per case, then
//          "total <N_CASES> <fnv64 over every case text + '\n'>".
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
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_EXPLICIT = 200;
/open scripts/oracle/hc-assembly-gen.jsh

CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
Logger LOGGER = LogManager.getLogger("hc-region-trim-fixtures");
IndexedSampleList SAMPLES = new IndexedSampleList("S");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
Field VARIANT_SPAN = AssemblyRegionTrimmer.Result.class.getDeclaredField("variantSpan");
VARIANT_SPAN.setAccessible(true);
Field PADDED_SPAN = AssemblyRegionTrimmer.Result.class.getDeclaredField("paddedSpan");
PADDED_SPAN.setAccessible(true);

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

String span(SimpleInterval s) { return s.getStart() + "-" + s.getEnd(); }

String caseText(int i, Case c) throws Exception {
    AssemblyRegion region = new AssemblyRegion(new SimpleInterval("t" + i, c.s, c.e), true, 100, HEADER);
    for (int j = 0; j < c.reads.size(); j++) {
        GATKRead r = build(c.reads.get(j), i);
        if (i % 4 == 1 && j % 5 == 2) r.setMappingQuality(15);
        if (i % 4 == 2 && j % 3 == 0 && r.isPaired()) r.setMatePosition("t" + ((i + 1) % N_CASES), c.reads.get(j).mateStart);
        region.add(r);
    }
    if (region.size() == 0) return "NOREADS";
    AssemblyResultSet set = AssemblyBasedCallerUtils.assembleReads(region, HC_ARGS, HEADER, SAMPLES, LOGGER, REF, ENGINE, ALIGNER,
            true, HC_ARGS.fbargs, false);
    SortedSet<Event> events = set.getVariationEvents(0);
    String ev = events.stream().map(e -> e.getStart() + ":" + e.refAllele().getBaseString() + ">" + e.altAllele().getBaseString())
            .collect(Collectors.joining(","));
    AssemblyRegionTrimmer.Result tr = TRIMMER.trim(region, events, new ReferenceContext(REF_SOURCE, region.getPaddedSpan()));
    if (!tr.isVariationPresent()) return ev + " | NOVAR";
    String spans = span((SimpleInterval) VARIANT_SPAN.get(tr)) + " " + span((SimpleInterval) PADDED_SPAN.get(tr));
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
    boolean reach = trimmed.isVariationPresent() && rg.size() > 0;
    byte[] refBases = trimmed.getReferenceHaplotype().getBases();
    List<Haplotype> haps = trimmed.getHaplotypeList();
    return ev + " | " + spans + " | " + haps.size() + " | "
            + haps.stream().map(h -> hapText(h, refBases)).collect(Collectors.joining(" ; ")) + " | "
            + rg.getReads().stream().map(r -> r.getName() + "@" + r.getStart() + ":" + r.getCigar()).collect(Collectors.joining(",")) + " | "
            + filtered.stream().map(GATKRead::getName).collect(Collectors.joining(",")) + " | "
            + (reach ? "1" : "0");
}

int[] STATS = new int[8];
List<String> values = new ArrayList<>();
List<String> digests = new ArrayList<>();
Fnv64 total = new Fnv64();
long t0 = System.currentTimeMillis();
for (int i = 0; i < N_CASES; i++) {
    String text;
    try {
        text = caseText(i, CASES.get(i));
    } catch (RuntimeException ex) {
        text = "EXC";
        System.out.println("case " + i + " EXC " + ex);
    }
    if (text.equals("NOREADS")) STATS[0]++;
    else if (text.equals("EXC")) STATS[1]++;
    else if (text.endsWith("NOVAR")) STATS[2]++;
    else if (text.endsWith("| 1")) STATS[3]++;
    else STATS[4]++;
    if (i < N_EXPLICIT) values.add("case\t" + i + "\t" + text);
    Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
    digests.add(i + "\t" + String.format("%016x", one.finish()));
    total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_CASES + "\t" + String.format("%016x", total.finish()));
Files.write(Paths.get(OUT_DIR + "region_trim_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "region_trim_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("seconds: " + (System.currentTimeMillis() - t0) / 1000.0);
System.out.println("no reads: " + STATS[0] + "; exceptions: " + STATS[1] + "; no variation in span: " + STATS[2]
        + "; reaches genotyping: " + STATS[3] + "; trimmed but not genotyped: " + STATS[4]);
REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
