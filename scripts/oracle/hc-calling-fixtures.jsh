// Generates the calling fixtures for crates/rgatk-hc (tests/data/calling_*.tsv): GATK 4.6.2.0's
// real AlleleFrequencyCalculator, GenotypingEngine.calculateGenotypes (on a
// HaplotypeCallerGenotypingEngine, normal mode: its run-wide upstream-deletion queue included),
// AlleleSubsettingUtils.calculateMostLikelyAlleles / subsetAlleles, makeGenotypeCall (through
// subsetAlleles) and GATKVariantContextUtils.reverseTrimAlleles.
//
// Three parts:
//  1. SYNTHETIC (calling_syn_values.tsv explicit for the first N_SYN_EXPLICIT cases,
//     calling_syn_digests.tsv for all N_SYN): a stream of generated sites (ploidy 1 or 2, 2-9
//     alleles, with and without '*', reference 1-5 bases, alternates built as SNPs, deletions and
//     insertions after the first base so that reverse trimming happens) with generated integer
//     PLs, on contigs c0, c1, ... at increasing positions. Per site:
//       AF  AlleleFrequencyCalculator.makeCalculator(default args).calculate(vc, ploidy)
//       ML  AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, ploidy, k, false)
//       S/B AlleleSubsettingUtils.subsetAlleles(genotypes, ploidy, alleles, keep, null,
//           USE_PLS_TO_ASSIGN / BEST_MATCH_TO_ORIGINAL) for a generated subset
//       C   ENGINE.calculateGenotypes(vc) on ONE engine for the whole stream (so its
//           upstreamDeletionsLoc carries from site to site)
//       F   the call as makeAnnotatedCall leaves it (no annotations): reverseTrimAlleles when the
//           call has fewer alleles than the site
//       Q   the engine's upstreamDeletionsLoc after the site (PriorityQueue internal order, by
//           reflection).
//  2. HAND streams (calling_hand.tsv, inputs and outputs): sequences of regions of sites on a
//     fresh engine each — a deletion covering a '*' in the next region (kept), a covering deletion
//     not emitted ('*' dropped; the record vanishes when '*' is its only alt), a contig change,
//     7 alternates subset to 6, a GT argmax tie, a no-call GT, reverse trimming (alleles dropped,
//     and a genotype-count cut), a '*' at a multi-base reference recorded as a deletion, 51
//     alleles (cannotBeGenotyped), ploidy 1.
//  3. END TO END (calling_regions.tsv explicit, calling_region_digests.tsv): the first
//     N_GENOTYPED generated regions of hc-assembly-gen.jsh through the pipeline of
//     hc-genotyping-fixtures.jsh (copied verbatim), then GATK's real assignGenotypeLikelihoods
//     with the real calculateGenotypes and makeAnnotatedCall (an annotation engine with no
//     annotations); one engine per ploidy for the whole run (ploidy 1 for cases i % 4 == 3).
//     A subclass (RecordingEngine) overrides calculateGenotypes only to call super and record its
//     result.
//
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-calling-fixtures.jsh
//
// Rust twin: crates/rgatk-hc/tests/calling.rs (and tests/af_calculator.rs for the AF parts).
//
// VC TEXT (space-separated): "<contig index> <start> <end> <alleles toString joined ','>
//   <QUAL %016x bits> <GT allele indexes joined '/', '.' = no-call> <GQ or -> <PL joined ',' or ->
//   <INFO: key=value joined ';', sorted by key; Integer lists 'i' + values joined ',', Double lists
//   'd' + %016x bits joined ','> <FILTER: '.' not applied, 'PASS', or the filters>". A null VC is
//   "N". The contig index is the contig name without its one-letter prefix.
// QUEUE TEXT: "<n>" then " <contig index>:<start>-<end>" per entry in internal array order.
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.*;
import htsjdk.samtools.util.Locatable;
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
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.GenotypePriorCalculator;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_SYN = 20000;
int N_SYN_EXPLICIT = 300;
int SYN_CHUNK = 1000;
int N_EXPLICIT = 200;
int N_GENOTYPED = 2000;
/open scripts/oracle/hc-assembly-gen.jsh

IndexedSampleList SAMPLES = new IndexedSampleList("S");
String hex(long v) { return String.format("%016x", v); }
String bits(double d) { return hex(Double.doubleToRawLongBits(d)); }

Field QUEUE_FIELD;
{
    QUEUE_FIELD = GenotypingEngine.class.getDeclaredField("upstreamDeletionsLoc");
    QUEUE_FIELD.setAccessible(true);
}

String queueText(GenotypingEngine<?> eng) {
    PriorityQueue<Locatable> q;
    try { q = (PriorityQueue<Locatable>) QUEUE_FIELD.get(eng); } catch (IllegalAccessException ex) { throw new RuntimeException(ex); }
    StringBuilder sb = new StringBuilder().append(q.size());
    for (Object o : q.toArray()) {
        Locatable l = (Locatable) o;
        sb.append(' ').append(l.getContig().substring(1)).append(':').append(l.getStart()).append('-').append(l.getEnd());
    }
    return sb.toString();
}

String valueText(Object v) {
    if (v instanceof List) {
        List<?> l = (List<?>) v;
        if (!l.isEmpty() && l.get(0) instanceof Double)
            return "d" + l.stream().map(x -> bits((Double) x)).collect(Collectors.joining(","));
        if (!l.isEmpty() && l.get(0) instanceof Integer)
            return "i" + l.stream().map(String::valueOf).collect(Collectors.joining(","));
        throw new IllegalStateException("list value " + v);
    }
    throw new IllegalStateException("value " + v + " " + v.getClass());
}

String gtText(VariantContext vc, Genotype g) {
    return g.getAlleles().stream().map(a -> a.isNoCall() ? "." : String.valueOf(vc.getAlleles().indexOf(a)))
            .collect(Collectors.joining("/"));
}

String plText(Genotype g) {
    return g.hasPL() ? Arrays.stream(g.getPL()).mapToObj(String::valueOf).collect(Collectors.joining(",")) : "-";
}

String vcText(VariantContext vc) {
    if (vc == null) return "N";
    StringBuilder sb = new StringBuilder();
    sb.append(vc.getContig().substring(1)).append(' ').append(vc.getStart()).append(' ').append(vc.getEnd()).append(' ')
      .append(vc.getAlleles().stream().map(Allele::toString).collect(Collectors.joining(",")));
    sb.append(' ').append(vc.hasLog10PError() ? bits(vc.getPhredScaledQual()) : "-");
    Genotype g = vc.getGenotype(0);
    sb.append(' ').append(gtText(vc, g)).append(' ').append(g.hasGQ() ? String.valueOf(g.getGQ()) : "-").append(' ').append(plText(g));
    if (g.hasAD() || g.hasDP() || !g.getExtendedAttributes().isEmpty()) throw new IllegalStateException("genotype fields " + g);
    TreeMap<String, Object> info = new TreeMap<>(vc.getAttributes());
    sb.append(' ').append(info.isEmpty() ? "-" : info.entrySet().stream().map(e -> e.getKey() + "=" + valueText(e.getValue()))
            .collect(Collectors.joining(";")));
    sb.append(' ').append(!vc.filtersWereApplied() ? "." : vc.isFiltered() ? String.join(";", vc.getFilters()) : "PASS");
    return sb.toString();
}

HaplotypeCallerGenotypingEngine newEngine() {
    HaplotypeCallerGenotypingEngine e = new HaplotypeCallerGenotypingEngine(new HaplotypeCallerArgumentCollection(), SAMPLES, false, false);
    e.setAnnotationEngine(new VariantAnnotatorEngine(List.of(), null, Collections.emptyList(), false, false));
    return e;
}

VariantContext site(String contig, int start, List<Allele> alleles, int ploidy, int[] pl) {
    Genotype g = new GenotypeBuilder("S").alleles(GATKVariantContextUtils.noCallAlleles(ploidy)).PL(pl).make();
    return new VariantContextBuilder("src", contig, start, start + alleles.get(0).length() - 1, alleles).genotypes(g).make();
}

// calculateGenotypes, then what makeAnnotatedCall does with no annotations
String[] callAndFinal(HaplotypeCallerGenotypingEngine eng, VariantContext vc, int beforeTrim) {
    VariantContext call = eng.calculateGenotypes(vc);
    VariantContext fin = call == null ? null
            : call.getAlleles().size() == beforeTrim ? call : GATKVariantContextUtils.reverseTrimAlleles(call);
    return new String[] { vcText(call), vcText(fin) };
}

String xText(Throwable ex) { return "X " + ex.getClass().getSimpleName(); }

// ---- 1. synthetic sites ------------------------------------------------------------------------
long CSEED = 0x9E3779B97F4A7C15L ^ 0xCA11L;
String BASES = "ACGT";
int[] SCALES = { 20, 60, 300, 3000 };
AlleleFrequencyCalculator AFC = AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());

void synthetic() throws Exception {
    XorShift64 g = new XorShift64(CSEED);
    HaplotypeCallerGenotypingEngine eng = newEngine();
    List<String> rows = new ArrayList<>();
    List<String> dig = new ArrayList<>();
    Fnv64 total = new Fnv64();
    Fnv64 chunk = new Fnv64();
    int contig = 0, pos = 1000;
    int[] stats = new int[8];
    for (int c = 0; c < N_SYN; c++) {
        if (rnd(g, 150) == 0) { contig++; pos = 1000 + rnd(g, 50); } else pos += 1 + (rnd(g, 3) == 0 ? rnd(g, 3) : 0);
        int ploidy = 1 + rnd(g, 2);
        int L = 1 + rnd(g, 5);
        StringBuilder rb = new StringBuilder();
        for (int i = 0; i < L; i++) rb.append(BASES.charAt(rnd(g, 4)));
        String ref = rb.toString();
        int na = 2 + rnd(g, 8);
        boolean star = rnd(g, 4) == 0;
        int wantAlts = na - 1 - (star ? 1 : 0);
        List<String> alts = new ArrayList<>();
        for (int t = 0; t < 60 && alts.size() < wantAlts; t++) {
            int kind = rnd(g, 4);
            String a;
            if (kind == 0) {
                int p = rnd(g, L);
                char b = BASES.charAt(rnd(g, 4));
                a = ref.substring(0, p) + b + ref.substring(p + 1);
            } else if (kind <= 2) {
                if (L == 1) continue;
                int k = 1 + rnd(g, L - 1);
                a = ref.substring(0, 1) + ref.substring(1 + k);
            } else {
                int n = 1 + rnd(g, 3);
                StringBuilder s = new StringBuilder();
                for (int j = 0; j < n; j++) s.append(BASES.charAt(rnd(g, 4)));
                a = ref.substring(0, 1) + s + ref.substring(1);
            }
            if (a.equals(ref) || alts.contains(a)) continue;
            alts.add(a);
        }
        if (star) alts.add(rnd(g, alts.size() + 1), "*");
        int nAlleles = 1 + alts.size();
        int G = GenotypeIndexCalculator.genotypeCount(ploidy, nAlleles);
        int[] pl = new int[G];
        int mode = rnd(g, 10);
        if (mode == 0) {
            // all zero
        } else if (mode <= 4) {
            int best = rnd(g, 3) == 0 ? 0 : rnd(g, G);
            int scale = SCALES[rnd(g, 4)];
            for (int i = 0; i < G; i++) pl[i] = rnd(g, scale + 1);
            pl[best] = 0;
            if (rnd(g, 6) == 0) pl[rnd(g, G)] = 0;
        } else {
            int t = rnd(g, 3) == 0 ? 0 : rnd(g, G);
            int depth = 1 + rnd(g, 40);
            GenotypeAlleleCounts tg = GenotypesCache.get(ploidy, t);
            for (GenotypeAlleleCounts gac : GenotypeAlleleCounts.iterable(ploidy, nAlleles)) {
                int shared = 0;
                for (int a = 0; a < nAlleles; a++) shared += Math.min(gac.alleleCountFor(a), tg.alleleCountFor(a));
                pl[gac.index()] = (ploidy - shared) * depth * 3 + rnd(g, 1 + depth);
            }
            int min = Arrays.stream(pl).min().getAsInt();
            for (int i = 0; i < G; i++) pl[i] -= min;
        }
        int k = 1 + rnd(g, nAlleles - 1);
        List<Integer> keep = new ArrayList<>(List.of(0));
        for (int a = 1; a < nAlleles; a++) if (rnd(g, 2) == 0) keep.add(a);
        if (keep.size() == 1) keep.add(1 + rnd(g, nAlleles - 1));

        List<Allele> alleles = new ArrayList<>();
        alleles.add(Allele.create(ref, true));
        for (String a : alts) alleles.add(Allele.create(a, false));
        String cname = "c" + contig;
        VariantContext vc = site(cname, pos, alleles, ploidy, pl);

        StringBuilder sb = new StringBuilder();
        sb.append(ploidy).append(' ').append(contig).append(' ').append(pos).append(' ')
          .append(alleles.stream().map(Allele::toString).collect(Collectors.joining(","))).append(" P ")
          .append(Arrays.stream(pl).mapToObj(String::valueOf).collect(Collectors.joining(",")));
        sb.append(" | AF ");
        try {
            AFCalculationResult r = AFC.calculate(vc, ploidy);
            sb.append(bits(r.log10ProbOnlyRefAlleleExists())).append(' ')
              .append(alleles.subList(1, nAlleles).stream().map(a -> bits(r.getLog10PosteriorOfAlleleAbsent(a))).collect(Collectors.joining(",")))
              .append(' ').append(Arrays.stream(r.getAlleleCountsOfMLE()).mapToObj(String::valueOf).collect(Collectors.joining(",")));
        } catch (RuntimeException ex) { sb.append(xText(ex)); stats[0]++; }
        sb.append(" | ML ").append(k).append(' ');
        try {
            List<Allele> ml = AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, ploidy, k, false);
            sb.append(ml.stream().map(a -> String.valueOf(alleles.indexOf(a))).collect(Collectors.joining(",")));
        } catch (RuntimeException ex) { sb.append(xText(ex)); }
        List<Allele> keepAlleles = keep.stream().map(alleles::get).collect(Collectors.toList());
        sb.append(" | S ").append(keep.stream().map(String::valueOf).collect(Collectors.joining(",")));
        for (GenotypeAssignmentMethod m : List.of(GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN, GenotypeAssignmentMethod.BEST_MATCH_TO_ORIGINAL)) {
            sb.append(' ');
            try {
                GenotypesContext gs = AlleleSubsettingUtils.subsetAlleles(vc.getGenotypes(), ploidy, alleles, keepAlleles, null, m);
                Genotype sg = gs.get(0);
                VariantContext sub = new VariantContextBuilder(vc).alleles(keepAlleles).genotypes(gs).make();
                sb.append(gtText(sub, sg)).append(' ').append(sg.hasGQ() ? String.valueOf(sg.getGQ()) : "-").append(' ').append(plText(sg));
            } catch (RuntimeException ex) { sb.append(xText(ex)); }
        }
        sb.append(" | C ");
        String[] cf;
        try {
            cf = callAndFinal(eng, vc, nAlleles);
        } catch (RuntimeException ex) { cf = new String[] { xText(ex), "X" }; stats[1]++; }
        sb.append(cf[0]).append(" | F ").append(cf[1]).append(" | Q ").append(queueText(eng));
        if (!cf[0].equals("N") && !cf[0].startsWith("X")) {
            stats[2]++;
            if (!cf[0].equals(cf[1])) stats[3]++;
            if (cf[0].split(" ")[3].contains(",*")) stats[4]++;
        }
        if (alts.contains("*")) stats[5]++;
        if (nAlleles > 7) stats[6]++;
        String text = sb.toString();
        if (c < N_SYN_EXPLICIT) rows.add("syn\t" + c + "\t" + text);
        total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
        chunk.bytes(text.getBytes()); chunk.bytes(new byte[] { '\n' });
        if ((c + 1) % SYN_CHUNK == 0) { dig.add("chunk\t" + (c + 1 - SYN_CHUNK) + "\t" + hex(chunk.finish())); chunk = new Fnv64(); }
    }
    dig.add("total\t" + N_SYN + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "calling_syn_values.tsv"), rows);
    Files.write(Paths.get(OUT_DIR + "calling_syn_digests.tsv"), dig);
    System.out.println("synthetic: " + N_SYN + " sites, AF exceptions " + stats[0] + ", call exceptions " + stats[1] + ", calls "
            + stats[2] + " (" + stats[3] + " reverse-trimmed, " + stats[4] + " with *), sites with * " + stats[5]
            + ", sites with 7+ alts " + stats[6] + "; " + dig.get(dig.size() - 1));
}
synthetic();

// ---- 2. hand streams ---------------------------------------------------------------------------
List<String> HAND = new ArrayList<>();
class HEv { int contig, start, ploidy, before; String alleles; int[] pl;
    HEv(int c, int s, int p, int b, String a, int... pl) { contig = c; start = s; ploidy = p; before = b; alleles = a; this.pl = pl; } }

List<Allele> parseAlleles(String s) {
    List<Allele> out = new ArrayList<>();
    for (String a : s.split(",")) out.add(a.endsWith("*") && a.length() > 1 ? Allele.create(a.substring(0, a.length() - 1), true) : Allele.create(a, false));
    return out;
}

void handStream(String id, List<List<HEv>> regions) {
    HaplotypeCallerGenotypingEngine eng = newEngine();
    for (int r = 0; r < regions.size(); r++) {
        for (HEv e : regions.get(r)) {
            String pls = Arrays.stream(e.pl).mapToObj(String::valueOf).collect(Collectors.joining(","));
            HAND.add("ev\t" + id + "\t" + r + "\t" + e.contig + "\t" + e.start + "\t" + e.ploidy + "\t" + e.before + "\t" + e.alleles + "\t" + pls);
            String[] cf;
            try {
                cf = callAndFinal(eng, site("h" + e.contig, e.start, parseAlleles(e.alleles), e.ploidy, e.pl), e.before);
            } catch (RuntimeException ex) { cf = new String[] { xText(ex), "X" }; }
            HAND.add("call\t" + id + "\t" + r + "\t" + cf[0]);
            HAND.add("final\t" + id + "\t" + r + "\t" + cf[1]);
            System.out.println("hand " + id + " " + r + ": " + cf[1]);
        }
        HAND.add("queue\t" + id + "\t" + r + "\t" + queueText(eng));
    }
}

int[] strong3(int bestIndex) { int[] p = new int[6]; Arrays.fill(p, 900); p[bestIndex] = 0; return p; }

// a deletion ACTG->A at 100 (emitted, covers 101-103) and, in the next region, '*' with a SNP at 102: '*' kept
handStream("keep", List.of(
        List.of(new HEv(1, 100, 2, 2, "ACTG*,A", 900, 0, 900)),
        List.of(new HEv(1, 102, 2, 3, "T*,*,C", strong3(4)),
                new HEv(1, 103, 2, 2, "G*,*", 900, 0, 900))));       // '*' covered but its only alt: no record
// the covering deletion is not emitted: '*' dropped (the SNP stays), then a '*'-only site vanishes
handStream("drop", List.of(
        List.of(new HEv(1, 100, 2, 2, "ACTG*,A", 0, 10, 100),
                new HEv(1, 102, 2, 3, "T*,*,C", strong3(4)),
                new HEv(1, 103, 2, 2, "G*,*", 900, 0, 900))));
// a '*' that is dropped from an extended reference: the call is reverse trimmed
handStream("trim", List.of(
        List.of(new HEv(1, 200, 2, 3, "CA*,*,TA", strong3(4)),
                new HEv(1, 300, 2, 5, "GAT*,GT", 900, 0, 900),                      // genotype-count cut (5 before), nothing dropped
                new HEv(1, 400, 2, 3, "GAT*,GT,CAT", 900, 0, 900, 0, 900, 900))));
// the queue is cleared by a contig change: the '*' on contig 2 is spurious
handStream("contig", List.of(
        List.of(new HEv(1, 100, 2, 2, "ACTG*,A", 900, 0, 900)),
        List.of(new HEv(2, 101, 2, 3, "T*,*,C", strong3(4)))));
// '*' at a 3-base reference is recorded as a deletion of 2 bases and covers the next '*'
handStream("stardel", List.of(
        List.of(new HEv(1, 99, 2, 2, "GACGT*,G", 900, 0, 900),
                new HEv(1, 100, 2, 3, "ACG*,*,TCG", strong3(4)),
                new HEv(1, 102, 2, 3, "G*,*,T", strong3(4)),
                new HEv(1, 104, 2, 3, "T*,*,A", strong3(4)))));
// 7 alternates at ploidy 2 subset to 6 (one sample: only the best genotype's alleles score)
{
    String a8 = "A*,C,G,T,AC,AG,AT,ATT";
    int[] p = new int[36];
    for (int i = 0; i < 36; i++) p[i] = 400 + 37 * i % 300;
    int[] q = p.clone();
    p[GenotypeIndexCalculator.alleleCountsToIndex(5, 1, 7, 1)] = 0;   // AG/ATT
    q[GenotypeIndexCalculator.alleleCountsToIndex(0, 1, 6, 1)] = 0;   // A/AT
    q[GenotypeIndexCalculator.alleleCountsToIndex(0, 1, 7, 1)] = 5;   // A/ATT close behind
    handStream("alts7", List.of(List.of(new HEv(1, 500, 2, 8, a8, p), new HEv(1, 600, 2, 8, a8, q))));
}
// GT argmax ties: 0/1 and 1/1 equally likely -> 0/1; a no-call GT on an emitted call
handStream("gt", List.of(List.of(
        new HEv(1, 700, 2, 2, "A*,C", 900, 0, 0),
        new HEv(1, 710, 2, 3, "C*,*,T", 50, 900, 900, 50, 0, 100)),          // '*' spurious; subset 0/0,0/T,T/T = 50,50,100
        List.of(new HEv(1, 720, 1, 2, "G*,A", 600, 0),                       // ploidy 1 (a region has one ploidy)
        new HEv(1, 730, 1, 3, "G*,A,T", 300, 0, 0))));                       // ploidy 1 tie
// 51 alleles at ploidy 1: cannotBeGenotyped
{
    StringBuilder s = new StringBuilder("A*");
    int[] p = new int[51];
    for (int i = 0; i < 50; i++) { s.append(",A").append(BASES.charAt(i / 16 % 4)).append(BASES.charAt(i / 4 % 4)).append(BASES.charAt(i % 4)); p[i + 1] = 500; }
    p[0] = 900; p[7] = 0;
    handStream("many", List.of(List.of(new HEv(1, 800, 1, 51, s.toString(), p))));
}
Files.write(Paths.get(OUT_DIR + "calling_hand.tsv"), HAND);

// ---- 3. end to end -----------------------------------------------------------------------------
CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
SWParameters SW = HC_ARGS.getReadToHaplotypeSWParameters();
Logger LOGGER = LogManager.getLogger("hc-calling-fixtures");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
ReadLikelihoodCalculationEngine LK_ENGINE = AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(HC_ARGS.likelihoodArgs,
        HC_ARGS.fbargs, !HC_ARGS.softClipLowQualityEnds, HC_ARGS.likelihoodArgs.likelihoodEngineImplementation);

List<String> CALLS = new ArrayList<>();

class RecordingEngine extends HaplotypeCallerGenotypingEngine {
    RecordingEngine(HaplotypeCallerArgumentCollection args) {
        super(args, SAMPLES, false, false);
        setAnnotationEngine(new VariantAnnotatorEngine(List.of(), null, Collections.emptyList(), false, false));
    }
    @Override
    public VariantContext calculateGenotypes(final VariantContext vc, final GenotypePriorCalculator gpc, final List<Event> givenAlleles) {
        VariantContext call = super.calculateGenotypes(vc, gpc, givenAlleles);
        CALLS.add(vcText(call));
        return call;
    }
}

HaplotypeCallerArgumentCollection argsWith(int ploidy) {
    HaplotypeCallerArgumentCollection a = new HaplotypeCallerArgumentCollection();
    a.standardArgs.genotypeArgs.samplePloidy = ploidy;
    return a;
}
RecordingEngine DIPLOID = new RecordingEngine(argsWith(2));
RecordingEngine HAPLOID = new RecordingEngine(argsWith(1));

// the pipeline of hc-genotyping-fixtures.jsh caseText, verbatim up to assignGenotypeLikelihoods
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
        return "EXC";
    }
    try {
        Map<GATKRead, GATKRead> re = AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype(lk, trimmed.getReferenceHaplotype(),
                trimmed.getPaddedReferenceLoc(), ALIGNER, SW);
        lk.changeEvidence(re);
    } catch (RuntimeException ex) {
        return "REXC";
    }
    int ploidy = i % 4 == 3 ? 1 : 2;
    RecordingEngine eng = ploidy == 1 ? HAPLOID : DIPLOID;
    CALLS.clear();
    List<VariantContext> finals;
    try {
        Map<String, List<GATKRead>> filt = new HashMap<>();
        filt.put("S", new ArrayList<>(filtered));
        CalledHaplotypes ch = eng.assignGenotypeLikelihoods(lk.alleles(), lk, filt, trimmed.getFullReferenceWithPadding(),
                trimmed.getPaddedReferenceLoc(), rg.getSpan(), new FeatureContext(), Collections.emptyList(), false, 0, HEADER,
                false, new HashSet<>(), lk);
        finals = ch.getCalls();
    } catch (RuntimeException ex) {
        return "GEXC " + ex.getClass().getSimpleName();
    }
    StringBuilder sb = new StringBuilder("G " + ploidy + " " + CALLS.size());
    for (String s : CALLS) sb.append(" ; ").append(s);
    sb.append(" F ").append(finals.size());
    for (VariantContext v : finals) sb.append(" ; ").append(vcText(v));
    sb.append(" Q ").append(queueText(eng));
    return sb.toString();
}

{
    List<String> explicitRows = new ArrayList<>();
    List<String> digests = new ArrayList<>();
    Fnv64 total = new Fnv64();
    int regions = 0, events = 0, calls = 0, trimmedCalls = 0, starCalls = 0;
    long t0 = System.currentTimeMillis();
    for (int i = 0; i < N_GENOTYPED; i++) {
        String text = caseText(i, CASES.get(i));
        if (text.startsWith("G ")) {
            regions++;
            String[] parts = text.split(" F ");
            String[] cs = parts[0].split(" ; ");
            for (int k = 1; k < cs.length; k++) { events++; if (!cs[k].equals("N")) { calls++; if (cs[k].split(" ")[3].contains(",*")) starCalls++; } }
            String[] fs = parts[1].split(" Q ")[0].split(" ; ");
            int f = 1;
            for (int k = 1; k < cs.length; k++) if (!cs[k].equals("N")) { if (!cs[k].equals(fs[f])) trimmedCalls++; f++; }
        }
        if (i < N_EXPLICIT) explicitRows.add("case\t" + i + "\t" + text);
        Fnv64 one = new Fnv64(); one.bytes(text.getBytes());
        digests.add(i + "\t" + hex(one.finish()));
        total.bytes(text.getBytes()); total.bytes(new byte[] { '\n' });
    }
    digests.add("total\t" + N_GENOTYPED + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "calling_regions.tsv"), explicitRows);
    Files.write(Paths.get(OUT_DIR + "calling_region_digests.tsv"), digests);
    System.out.println("end to end: " + regions + " regions genotyped, " + events + " events, " + calls + " calls (" + trimmedCalls
            + " reverse-trimmed, " + starCalls + " with *); " + digests.get(digests.size() - 1) + "; seconds "
            + (System.currentTimeMillis() - t0) / 1000.0);
}

REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
