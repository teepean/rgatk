// Generates the read-realignment fixtures for crates/rgatk-hc (tests/data/realign_regions.tsv,
// realign_digests.tsv, realign_hand.tsv, realign_fuzz.tsv): GATK 4.6.2.0's real
// AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype (with AlignmentUtils.
// createReadAlignedToRef, SmithWatermanJavaAligner and HC_ARGS.getReadToHaplotypeSWParameters(),
// i.e. ALIGNMENT_TO_BEST_HAPLOTYPE 10/-15/-30/-5, SOFTCLIP overhang) as
// HaplotypeCallerEngine.java:960-965 calls it in normal mode (no allele filtering, no PDHMM):
//   1. on the read likelihoods of the generated regions: the pipeline of
//      hc-likelihood-fixtures.jsh verbatim (same read changes), then
//      realignReadsToTheirBestHaplotype(lk, trimmed.getReferenceHaplotype(),
//      trimmed.getPaddedReferenceLoc(), ALIGNER, HC_ARGS.getReadToHaplotypeSWParameters());
//   2. on hand-built likelihoods (ties, a haplotype with a leading insertion, soft and hard clips);
//   3. createReadAlignedToRef on generated haplotype/read pairs (FUZZ below).
// Run from the repo root:
//   $(brew --prefix openjdk@17)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-realign-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/realign.rs (generators in tests/common/asmgen.rs and the test).
//
// REALIGNED READ TEXT: "<name> <best> <start> <cigar> <flags> <mapq> <hc>", with <best> the index
// (in the likelihoods' allele order) of the read's best haplotype from
// bestAllelesBreakingTies(HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY), <cigar> htsjdk's
// Cigar.toString, <hc> the HC attribute (integer) or "-", and "=" appended (as " =") when the
// returned read is the original object (the SW-failure path).
//
// REGION CASE TEXT: "NOREADS", "EXC", "NOVAR", "NOGT" as hc-likelihood-fixtures.jsh; "REXC" when
// realignment throws; else "R <nreads> { <realigned read text> }" over lk.sampleEvidence(0) (the
// reads kept after filterPoorlyModeledEvidence), in evidence order.
//
// OUTPUTS: realign_regions.tsv  "case <i> <case text>" for the first N_EXPLICIT cases;
//          realign_digests.tsv  "<i> <fnv64(case text)>" per case, then
//            "total <N_CASES> <fnv64 over every case text + '\n'>";
//          realign_hand.tsv     the hand cases, inputs and outputs (see HAND);
//          realign_fuzz.tsv     "f <k> <text>" for the first N_FUZZ_EXPLICIT fuzz cases, then
//            "fdigest <N_FUZZ> <fnv64 over every fuzz text + '\n'>".
//
// HAND rows (tab-separated): "case <id> <paddedStart>"; "hap <id> <isRef 0/1> <alignStart>
//   <cigar> <bases>" in allele order; "read <id> <name> <start> <cigar> <bases> <values>" with
//   <values> the likelihood per haplotype as %016x bits joined by ','; quals are 30, MAPQ 60, flags
//   0, contig t0, read group rg1; then "out <id> <realigned read text, tab-separated>" per read.
//
// FUZZ (XorShift64 from SEED ^ 0x5EA1L, rnd as hc-assembly-gen.jsh), per case k < N_FUZZ:
//   a = 1 + rnd(4); rl = 20 + rnd(80); ref[p] = ACGT[rnd(a)].
//   haplotype: for p in 0 .. rl-1: x = rnd(30);
//     x == 0: ref base p deleted (op D);
//     x == 1: m = 1 + rnd(3) bases ACGT[rnd(a)] inserted (op I), then ref base p (op M);
//     x == 2: base ACGT[rnd(4)] (op M);  else ref base p (op M).
//     If the haplotype is empty the case is "EMPTY" (no more draws).
//   alignStart = rnd(50); paddedStart = 1 + rnd(100000); useRef = rnd(4) == 0 (the read is
//   aligned to the reference haplotype ref, cigar rl M, instead).
//   read from the chosen haplotype hb (length hl): junk = rnd(20) == 0;
//     junk: n = 5 + rnd(30), mid[i] = ACGT[rnd(4)];
//     else: hs = rnd(hl); n = min(hl - hs, 5 + rnd(60)); for i in hs .. hs+n-1: y = rnd(40);
//       y == 0: ACGT[rnd(4)];  y == 1: base dropped;  y == 2: ACGT[rnd(a)] then hb[i];
//       else hb[i]. If mid is empty: mid = [hb[hs]].
//   ls = rnd(4) == 0 ? 1 + rnd(8) : 0 bases ACGT[rnd(4)] prepended; rs likewise appended;
//   lh = rnd(5) == 0 ? 1 + rnd(5) : 0; rh likewise;
//   CIGAR [lh H][ls S] mid.length M [rs S][rh H]; start = 1 + rnd(1000); quals 30; name "f<k>";
//   isInformative = rnd(2) == 0.
//   Text: createReadAlignedToRef(read, hap, refHap, paddedStart, isInformative, ALIGNER, params)
//   as "<start> <cigar> <flags> <hc>" (+ " =" when the original object is returned), or
//   "EXC <exception simple class name>".
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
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
int N_FUZZ = 20000;
int N_FUZZ_EXPLICIT = 300;
/open scripts/oracle/hc-assembly-gen.jsh

CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
SWParameters SW = HC_ARGS.getReadToHaplotypeSWParameters();
System.out.println("read-to-haplotype SW: " + SW.getMatchValue() + " " + SW.getMismatchPenalty() + " "
        + SW.getGapOpenPenalty() + " " + SW.getGapExtendPenalty());
Logger LOGGER = LogManager.getLogger("hc-realign-fixtures");
IndexedSampleList SAMPLES = new IndexedSampleList("S");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
ReadLikelihoodCalculationEngine LK_ENGINE = AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(HC_ARGS.likelihoodArgs,
        HC_ARGS.fbargs, !HC_ARGS.softClipLowQualityEnds, HC_ARGS.likelihoodArgs.likelihoodEngineImplementation);

String hex(long v) { return String.format("%016x", v); }

String readText(GATKRead orig, GATKRead r, int best, String sep) {
    String hc = r.hasAttribute("HC") ? String.valueOf(r.getAttributeAsInteger("HC")) : "-";
    return r.getName() + sep + best + sep + r.getStart() + sep + r.getCigar().toString() + sep + r.getFlags()
            + sep + r.getMappingQuality() + sep + hc + (r == orig ? sep + "=" : "");
}

String realignText(AlleleLikelihoods<GATKRead, Haplotype> lk, Haplotype refHap, SimpleInterval padded, String sep, String prefix) {
    List<GATKRead> ev = lk.sampleEvidence(0);
    List<AlleleLikelihoods<GATKRead, Haplotype>.BestAllele> best = new ArrayList<>(
            lk.bestAllelesBreakingTies(AssemblyBasedCallerUtils.HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY));
    Map<GATKRead, GATKRead> re = AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype(lk, refHap, padded, ALIGNER, SW);
    if (re.size() != new HashSet<>(ev).size()) throw new IllegalStateException("realignment map size");
    StringBuilder sb = new StringBuilder();
    for (int r = 0; r < ev.size(); r++) {
        GATKRead o = ev.get(r);
        if (best.get(r).evidence != o) throw new IllegalStateException("best allele order");
        int b = lk.indexOfAllele(best.get(r).allele);
        sb.append(prefix).append(readText(o, re.get(o), b, sep));
    }
    return sb.toString();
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
        Set<GATKRead> filtered = new LinkedHashSet<>();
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
    String body;
    try {
        body = realignText(lk, trimmed.getReferenceHaplotype(), trimmed.getPaddedReferenceLoc(), " ", " ");
    } catch (RuntimeException ex) {
        System.out.println("case " + i + " REXC " + ex);
        return "REXC";
    }
    return "R " + lk.sampleEvidence(0).size() + body;
}

int[] STATS = new int[8];
long REALIGNED = 0, WITH_HC = 0, MOVED = 0, CIGAR_CHANGED = 0;
List<String> explicitRows = new ArrayList<>();
List<String> digests = new ArrayList<>();
Fnv64 total = new Fnv64();
long t0 = System.currentTimeMillis();
for (int i = 0; i < N_CASES; i++) {
    String text = caseText(i, CASES.get(i));
    if (text.equals("NOREADS")) STATS[0]++;
    else if (text.equals("EXC")) STATS[1]++;
    else if (text.equals("NOVAR")) STATS[2]++;
    else if (text.equals("NOGT")) STATS[3]++;
    else if (text.equals("REXC")) STATS[5]++;
    else {
        STATS[4]++;
        String[] t = text.split(" ");
        int n = Integer.parseInt(t[1]);
        int p = 2;
        for (int r = 0; r < n; r++) {
            REALIGNED++;
            if (!t[p + 6].equals("-")) WITH_HC++;
            p += 7;
            if (p < t.length && t[p].equals("=")) p++;
        }
    }
    if (i < N_EXPLICIT) explicitRows.add("case\t" + i + "\t" + text);
    Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
    digests.add(i + "\t" + hex(one.finish()));
    total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_CASES + "\t" + hex(total.finish()));
Files.write(Paths.get(OUT_DIR + "realign_regions.tsv"), explicitRows);
Files.write(Paths.get(OUT_DIR + "realign_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("seconds: " + (System.currentTimeMillis() - t0) / 1000.0);
System.out.println("no reads: " + STATS[0] + "; exceptions: " + STATS[1] + "; no variation in span: " + STATS[2]
        + "; not genotyped: " + STATS[3] + "; realigned: " + STATS[4] + " regions, " + REALIGNED + " reads ("
        + WITH_HC + " with HC); realignment exceptions: " + STATS[5]);

// ---- hand cases ------------------------------------------------------------------------------
List<String> hand = new ArrayList<>();

Haplotype hap(String bases, boolean isRef, int alignStart, String cigar) {
    Haplotype h = new Haplotype(bases.getBytes(), isRef);
    h.setCigar(TextCigarCodec.decode(cigar));
    h.setAlignmentStartHapwrtRef(alignStart);
    return h;
}

GATKRead handRead(String name, int start, String cigar, String bases) {
    byte[] q = new byte[bases.length()];
    Arrays.fill(q, (byte) 30);
    GATKRead r = ArtificialReadUtils.createArtificialRead(HEADER, name, 0, start, bases.getBytes(), q, cigar);
    r.setMappingQuality(60);
    r.setReadGroup("rg1");
    return r;
}

// one hand case: haplotypes (allele order), reads with their per-haplotype likelihoods
void handCase(String id, int paddedStart, List<Haplotype> haps, List<GATKRead> reads, double[][] values) {
    hand.add("case\t" + id + "\t" + paddedStart);
    for (Haplotype h : haps) {
        hand.add("hap\t" + id + "\t" + (h.isReference() ? 1 : 0) + "\t" + h.getAlignmentStartHapwrtRef() + "\t"
                + h.getCigar() + "\t" + h.getBaseString());
    }
    Map<String, List<GATKRead>> ev = new HashMap<>();
    ev.put("S", new ArrayList<>(reads));
    AlleleLikelihoods<GATKRead, Haplotype> lk = new AlleleLikelihoods<>(SAMPLES, new IndexedAlleleList<>(haps), ev);
    LikelihoodMatrix<GATKRead, Haplotype> m = lk.sampleMatrix(0);
    for (int r = 0; r < reads.size(); r++) {
        GATKRead rd = reads.get(r);
        StringBuilder v = new StringBuilder();
        for (int a = 0; a < haps.size(); a++) {
            m.set(a, r, values[r][a]);
            if (a > 0) v.append(',');
            v.append(hex(Double.doubleToRawLongBits(values[r][a])));
        }
        hand.add("read\t" + id + "\t" + rd.getName() + "\t" + rd.getStart() + "\t" + rd.getCigar() + "\t"
                + rd.getBasesString() + "\t" + v);
    }
    Haplotype refHap = haps.stream().filter(Haplotype::isReference).findFirst().get();
    String out;
    try {
        out = realignText(lk, refHap, new SimpleInterval("t0", paddedStart, paddedStart + 2000), "\t", "\nout\t" + id + "\t");
        out = out.substring(1);
    } catch (RuntimeException ex) {
        out = "exc\t" + id + "\t" + ex.getClass().getSimpleName();
    }
    hand.addAll(Arrays.asList(out.split("\n")));
}

String R0 = "ACGTTGCAAGCTTACGGATCCAGTACGATCGTAGCTAGGCATCGATCGAATTCCGGAATG";  // 60
String ALT_SNP = R0.substring(0, 30) + "C" + R0.substring(31);          // SNP at 30 (G>C)
String ALT_DEL = R0.substring(0, 30) + R0.substring(32);                // 2-base deletion at 30
String ALT_INS = R0.substring(0, 30) + "TTTT" + R0.substring(30);       // 4-base insertion at 30
String LEAD_INS = "GGA" + R0;                                           // leading insertion
Haplotype REFH = hap(R0, true, 37, "60M");
Haplotype SNPH = hap(ALT_SNP, false, 37, "60M");
Haplotype DELH = hap(ALT_DEL, false, 37, "30M2D28M");
Haplotype INSH = hap(ALT_INS, false, 37, "30M4I30M");
Haplotype LEADH = hap(LEAD_INS, false, 37, "3I60M");
double TIE = -3.25;

// 1. ties: a read equally likely under every haplotype goes to the reference (priority 1); among
//    alternates the simpler CIGAR wins (SNP 0 > deletion -2 > insertion -2, lower index on equal
//    priority); a near tie (within 0.2) is a tie, a difference of 0.25 is not.
handCase("tie", 1001, List.of(DELH, REFH, SNPH, INSH),
        List.of(handRead("t_ref", 1061, "30M", R0.substring(20, 50)),
                handRead("t_del", 1061, "28M", ALT_DEL.substring(20, 48)),
                handRead("t_ins", 1061, "30M", ALT_INS.substring(18, 48)),
                handRead("t_near", 1061, "30M", R0.substring(25, 55)),
                handRead("t_far", 1061, "30M", ALT_DEL.substring(15, 45))),
        new double[][] { { TIE, TIE, TIE, TIE }, { TIE, TIE, TIE, TIE }, { TIE, TIE - 0.5, TIE, TIE },
                { TIE, TIE - 0.15, TIE, TIE - 0.1 }, { TIE, TIE - 0.25, TIE - 0.25, TIE - 0.3 } });
handCase("alt_tie", 501, List.of(INSH, DELH, SNPH, REFH),
        List.of(handRead("a_snp", 541, "40M", ALT_SNP.substring(10, 50)),
                handRead("a_del", 541, "40M", ALT_DEL.substring(10, 50)),
                handRead("a_ins", 541, "40M", ALT_INS.substring(10, 50))),
        new double[][] { { TIE, TIE, TIE, TIE - 1 }, { TIE, TIE, TIE - 0.5, TIE - 1 }, { TIE, TIE - 0.1, TIE - 2, TIE - 1 } });
// 2. a haplotype with an insertion at its start: reads from its first base, from inside the
//    insertion and after it
handCase("lead_ins", 2001, List.of(REFH, LEADH),
        List.of(handRead("l0", 2040, "30M", LEAD_INS.substring(0, 30)),
                handRead("l1", 2040, "30M", LEAD_INS.substring(1, 31)),
                handRead("l2", 2040, "30M", LEAD_INS.substring(2, 32)),
                handRead("l5", 2040, "30M", LEAD_INS.substring(5, 35))),
        new double[][] { { -9, -1 }, { -9, -1 }, { -9, -1 }, { -9, -1 } });
// 3. clips: soft clips kept around the realigned cigar; hard clips kept; a junk tail the SW
//    soft-clips against the haplotype (projected through the haplotype CIGAR as an insertion);
//    mixed hard and soft clips; a read realigned across the insertion and the deletion
handCase("clips", 301, List.of(REFH, INSH, DELH),
        List.of(handRead("c_soft", 350, "5S25M4S", "TTTTT" + R0.substring(10, 35) + "GGGG"),
                handRead("c_hard", 350, "3H25M2H", R0.substring(10, 35)),
                handRead("c_mixed", 350, "2H3S25M1S4H", "CCC" + ALT_INS.substring(15, 40) + "A"),
                handRead("c_junk", 350, "40M", ALT_INS.substring(5, 33) + "CCATTCGTACCA"),
                handRead("c_junk_head", 350, "40M", "GTTACCGTATTA" + ALT_DEL.substring(20, 48)),
                handRead("c_ins", 350, "40M", ALT_INS.substring(10, 50)),
                handRead("c_del", 350, "40M", ALT_DEL.substring(10, 50))),
        new double[][] { { -1, -9, -9 }, { -1, -9, -9 }, { -9, -1, -9 }, { -9, -1, -9 }, { -9, -9, -1 },
                { -9, -1, -9 }, { -9, -9, -1 } });
// 4. left-alignment: a deletion in a homopolymer that moves to the read start and is removed
String HOMO = "GGCATTGACC" + "AAAAAAAA" + "TGCATGCAGTCCAGTTGCA";
String HOMO_DEL = "GGCATTGACC" + "AAAAAAA" + "TGCATGCAGTCCAGTTGCA";
Haplotype HOMOH = hap(HOMO, true, 0, HOMO.length() + "M");
Haplotype HOMODH = hap(HOMO_DEL, false, 0, "10M1D26M");
handCase("left_align", 1, List.of(HOMOH, HOMODH),
        List.of(handRead("h_alt", 11, "20M", HOMO_DEL.substring(9, 29)),
                handRead("h_alt_start", 11, "20M", HOMO_DEL.substring(10, 30)),
                handRead("h_ref_gap", 11, "24M", "CC" + "AAAAAA" + HOMO.substring(18, 34)),
                handRead("h_ref", 11, "20M", HOMO.substring(10, 30))),
        new double[][] { { -9, -1 }, { -9, -1 }, { -1, -9 }, { -1, -9 } });
Files.write(Paths.get(OUT_DIR + "realign_hand.tsv"), hand);
System.out.println("hand rows: " + hand.size());

// ---- generated createReadAlignedToRef cases ----------------------------------------------------
XorShift64 fg = new XorShift64(SEED ^ 0x5EA1L);
List<String> fuzzRows = new ArrayList<>();
Fnv64 fd = new Fnv64();
int fuzzExc = 0, fuzzHc = 0;
for (int k = 0; k < N_FUZZ; k++) {
    int a = 1 + rnd(fg, 4);
    int rl = 20 + rnd(fg, 80);
    byte[] ref = new byte[rl];
    for (int p = 0; p < rl; p++) ref[p] = ACGT[rnd(fg, a)];
    ByteArrayOutputStream hb = new ByteArrayOutputStream();
    List<CigarElement> hc = new ArrayList<>();
    for (int p = 0; p < rl; p++) {
        int x = rnd(fg, 30);
        if (x == 0) { hc.add(new CigarElement(1, CigarOperator.D)); continue; }
        if (x == 1) {
            int m = 1 + rnd(fg, 3);
            for (int q = 0; q < m; q++) hb.write(ACGT[rnd(fg, a)]);
            hc.add(new CigarElement(m, CigarOperator.I));
            hb.write(ref[p]);
        } else if (x == 2) {
            hb.write(ACGT[rnd(fg, 4)]);
        } else {
            hb.write(ref[p]);
        }
        hc.add(new CigarElement(1, CigarOperator.M));
    }
    String text;
    if (hb.size() == 0) {
        text = "EMPTY";
    } else {
        int alignStart = rnd(fg, 50);
        int paddedStart = 1 + rnd(fg, 100000);
        boolean useRef = rnd(fg, 4) == 0;
        Haplotype refHap = new Haplotype(ref, true);
        refHap.setCigar(new Cigar(List.of(new CigarElement(rl, CigarOperator.M))));
        refHap.setAlignmentStartHapwrtRef(alignStart);
        Haplotype alt = new Haplotype(hb.toByteArray(), false);
        alt.setCigar(new Cigar(hc));
        alt.setAlignmentStartHapwrtRef(alignStart);
        Haplotype h = useRef ? refHap : alt;
        byte[] hbases = h.getBases();
        int hl = hbases.length;
        ByteArrayOutputStream mid = new ByteArrayOutputStream();
        boolean junk = rnd(fg, 20) == 0;
        if (junk) {
            int n = 5 + rnd(fg, 30);
            for (int q = 0; q < n; q++) mid.write(ACGT[rnd(fg, 4)]);
        } else {
            int hs = rnd(fg, hl);
            int n = Math.min(hl - hs, 5 + rnd(fg, 60));
            for (int q = hs; q < hs + n; q++) {
                int y = rnd(fg, 40);
                if (y == 0) mid.write(ACGT[rnd(fg, 4)]);
                else if (y == 1) { }
                else if (y == 2) { mid.write(ACGT[rnd(fg, a)]); mid.write(hbases[q]); }
                else mid.write(hbases[q]);
            }
            if (mid.size() == 0) mid.write(hbases[hs]);
        }
        int ls = rnd(fg, 4) == 0 ? 1 + rnd(fg, 8) : 0;
        byte[] lsb = new byte[ls];
        for (int q = 0; q < ls; q++) lsb[q] = ACGT[rnd(fg, 4)];
        int rs = rnd(fg, 4) == 0 ? 1 + rnd(fg, 8) : 0;
        byte[] rsb = new byte[rs];
        for (int q = 0; q < rs; q++) rsb[q] = ACGT[rnd(fg, 4)];
        int lh = rnd(fg, 5) == 0 ? 1 + rnd(fg, 5) : 0;
        int rh = rnd(fg, 5) == 0 ? 1 + rnd(fg, 5) : 0;
        int start = 1 + rnd(fg, 1000);
        boolean informative = rnd(fg, 2) == 0;
        ByteArrayOutputStream rb = new ByteArrayOutputStream();
        rb.writeBytes(lsb); rb.writeBytes(mid.toByteArray()); rb.writeBytes(rsb);
        String cig = (lh > 0 ? lh + "H" : "") + (ls > 0 ? ls + "S" : "") + mid.size() + "M" + (rs > 0 ? rs + "S" : "")
                + (rh > 0 ? rh + "H" : "");
        byte[] q = new byte[rb.size()];
        Arrays.fill(q, (byte) 30);
        GATKRead read = ArtificialReadUtils.createArtificialRead(HEADER, "f" + k, 0, start, rb.toByteArray(), q, cig);
        try {
            GATKRead out = AlignmentUtils.createReadAlignedToRef(read, h, refHap, paddedStart, informative, ALIGNER, SW);
            String hcv = out.hasAttribute("HC") ? String.valueOf(out.getAttributeAsInteger("HC")) : "-";
            if (!hcv.equals("-")) fuzzHc++;
            text = out.getStart() + " " + out.getCigar() + " " + out.getFlags() + " " + hcv + (out == read ? " =" : "");
        } catch (RuntimeException ex) {
            text = "EXC " + ex.getClass().getSimpleName();
            fuzzExc++;
        }
    }
    if (k < N_FUZZ_EXPLICIT) fuzzRows.add("f\t" + k + "\t" + text);
    fd.bytes((text + "\n").getBytes());
}
fuzzRows.add("fdigest\t" + N_FUZZ + "\t" + hex(fd.finish()));
Files.write(Paths.get(OUT_DIR + "realign_fuzz.tsv"), fuzzRows);
System.out.println(fuzzRows.get(fuzzRows.size() - 1) + " (exceptions " + fuzzExc + ", with HC " + fuzzHc + ")");

REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
