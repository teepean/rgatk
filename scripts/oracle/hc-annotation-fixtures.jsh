// Generates the annotation fixtures for crates/rgatk-hc (tests/data/annotation_*.tsv): GATK 4.6.2.0's
// real default HaplotypeCaller annotations (StandardAnnotation + StandardHCAnnotation, found with
// barclay's ClassFinder exactly as the plugin descriptor finds them) through the real
// VariantAnnotatorEngine.annotateContext, and the statistics underneath them.
//
// Parts:
//  1. SYNTHETIC (annotation_syn_values.tsv explicit for the first N_SYN_EXPLICIT cases,
//     annotation_syn_digests.tsv per SYN_CHUNK and in total): generated called VariantContexts
//     (ploidy 1 or 2, a call allele subset of the likelihood alleles, '*' sometimes, GT incl.
//     no-calls, PLs, GQ, QUAL) and AlleleLikelihoods<GATKRead, Allele> (reads built with
//     ArtificialReadUtils: both strands, MQ 0, 255, 60 and 20-60, base qualities with ties, soft
//     and hard clips, insertions, deletions, a leading insertion just after the site, reads not
//     overlapping the site; likelihood rows that tie, nearly tie, are -Infinity, or are clearly
//     informative; MQ-filtered reads with every likelihood 0 at the end) annotated by ONE engine
//     with the run's Random reset to GATK's seed before the first case (QD's fix-up draws are in
//     case order). The twin generator is in crates/rgatk-hc/tests/annotate.rs (java.util.Random
//     = rgatk_java::random::JavaRandom).
//  2. MWU (annotation_mwu.tsv explicit, digest line): MannWhitneyU.test(alt, ref, FIRST_DOMINATES)
//     on generated series: the exact permutation branch (both n < 10), the normal approximation,
//     empty series, all-tied series, and long series whose float rank sums round.
//  3. TABLES (annotation_tables.tsv explicit, digest line): FisherStrand.pValueForContingencyTable
//     (normalisation above 400 included) and its printed FS, StrandOddsRatio.calculateSOR and its
//     printed SOR, on generated 2x2 tables (zeros, small, sums near 400, large).
//  4. EXCESSHET (annotation_excesshet.tsv): ExcessHet.calculateEH over a grid of genotype counts.
//  5. QD (annotation_qd.tsv): QualByDepth.fixTooHighQD at and around 35 after resetting the run's
//     Random.
//  6. HAND (annotation_hand.tsv: the case specs and GATK's outputs): FS exactly 0, NaN rank sums,
//     QD printed half-up and QD >= 35, MQ 255 only, no reads, a no-call, '*' and multi-allelic
//     AC/AF, ploidy 1, MQ-filtered reads, read geometry (leading insertion, deletion over the site,
//     hard and soft clips), ExcessHet, an allele the call dropped, likelihood ties.
//  7. END TO END (annotation_regions.tsv explicit, annotation_region_digests.tsv): the first
//     N_GENOTYPED generated regions of hc-assembly-gen.jsh through the pipeline of
//     hc-calling-fixtures.jsh (copied verbatim), with the real annotation engine in
//     makeAnnotatedCall; one engine per ploidy, the run's Random reset once before the first region.
//
//  8. GVCF (annotation_gvcf_values.tsv explicit, annotation_gvcf_digests.tsv; annotation_gvcf_regions.tsv
//     and annotation_gvcf_region_digests.tsv): the annotation set of -ERC GVCF. The engine is built as
//     HaplotypeCaller builds it with -ERC GVCF: the default set through
//     HaplotypeCallerEngine.filterReferenceConfidenceAnnotations (StrandBiasBySample added;
//     ChromosomeCounts, FisherStrand, StrandOddsRatio and QualByDepth removed) and useRaw = true
//     (RMSMappingQuality.annotateRawData: RAW_MQandDP). Over the first N_GVCF_SYN synthetic cases of
//     part 1 with <NON_REF> appended to the call and to the likelihoods
//     (AlleleLikelihoods.addNonReferenceAllele), and over the first N_GVCF_GENOTYPED generated regions
//     of part 7 genotyped in GVCF mode (emitReferenceConfidence, as hc-genotyping-fixtures.jsh's
//     GvcfEngine). The text is the ANNOTATED TEXT plus " SB <I-values or ->" (the genotype's SB).
//
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-annotation-fixtures.jsh
//
// ANNOTATED TEXT: "<INFO: key=value joined ';' sorted by key; a String value 's' + the string, an
//   Integer 'i' + value, a Double 'd' + %016x bits, a List<Integer> 'I' + values joined ',', a
//   List<Double> 'D' + bits joined ','> | <GT indexes joined '/', '.' no-call> <AD joined ',' or ->
//   <DP or -> <GQ or -> <PL joined ',' or ->".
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
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.filters.ReadFilterLibrary;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.GenotypeCounts;
import org.broadinstitute.hellbender.utils.MannWhitneyU;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Utils;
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
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
int N_SYN = 20000;
int N_SYN_EXPLICIT = 500;
int SYN_CHUNK = 1000;
int N_MWU = 5000;
int N_MWU_EXPLICIT = 300;
int N_TAB = 5000;
int N_TAB_EXPLICIT = 300;
int N_EXPLICIT = 200;
int N_GENOTYPED = 2000;
int REGION_CHUNK = 100;
int N_GVCF_SYN = 6000;
int N_GVCF_SYN_EXPLICIT = 300;
int N_GVCF_GENOTYPED = 1000;
int N_GVCF_EXPLICIT = 150;
/open scripts/oracle/hc-assembly-gen.jsh

IndexedSampleList SAMPLES = new IndexedSampleList("S");
String hex(long v) { return String.format("%016x", v); }
String bits(double d) { return hex(Double.doubleToRawLongBits(d)); }

// ---- the default annotations, as GATK's plugin descriptor discovers them -----------------------
List<Annotation> STANDARD = new ArrayList<>();
{
    TreeMap<String, Class<?>> found = new TreeMap<>();
    for (Class<?> grp : List.of(StandardAnnotation.class, StandardHCAnnotation.class)) {
        ClassFinder f = new ClassFinder();
        f.find("org.broadinstitute.hellbender.tools.walkers.annotator", grp);
        for (Class<?> c : f.getClasses())
            if (!Modifier.isAbstract(c.getModifiers()) && !c.isInterface()) found.put(c.getSimpleName(), c);
    }
    System.out.println("default annotations: " + found.keySet());
    for (Class<?> c : found.values()) STANDARD.add((Annotation) c.getDeclaredConstructor().newInstance());
}
VariantAnnotatorEngine ANNOT = new VariantAnnotatorEngine(STANDARD, null, Collections.emptyList(), false, false);
// -ERC GVCF: HaplotypeCaller.makeVariantAnnotations -> filterReferenceConfidenceAnnotations, engine with useRaw
VariantAnnotatorEngine GVCF_ANNOT;
{
    List<Annotation> gvcf = new ArrayList<>(HaplotypeCallerEngine.filterReferenceConfidenceAnnotations(new ArrayList<>(STANDARD)));
    System.out.println("GVCF annotations: " + gvcf.stream().map(a -> a.getClass().getSimpleName()).sorted().collect(Collectors.toList()));
    GVCF_ANNOT = new VariantAnnotatorEngine(gvcf, null, Collections.emptyList(), true, false);
}

String typed(Object v) {
    if (v instanceof String) return "s" + v;
    if (v instanceof Integer) return "i" + v;
    if (v instanceof Double) return "d" + bits((Double) v);
    if (v instanceof List) {
        List<?> l = (List<?>) v;
        if (!l.isEmpty() && l.get(0) instanceof Double)
            return "D" + l.stream().map(x -> bits((Double) x)).collect(Collectors.joining(","));
        if (!l.isEmpty() && l.get(0) instanceof Integer)
            return "I" + l.stream().map(String::valueOf).collect(Collectors.joining(","));
    }
    throw new IllegalStateException("value " + v + " " + v.getClass());
}

String annText(VariantContext vc) {
    String info = new TreeMap<>(vc.getAttributes()).entrySet().stream()
            .map(e -> e.getKey() + "=" + typed(e.getValue())).collect(Collectors.joining(";"));
    if (info.isEmpty()) info = "-";
    Genotype g = vc.getGenotype(0);
    String gt = g.getAlleles().stream().map(a -> a.isNoCall() ? "." : String.valueOf(vc.getAlleles().indexOf(a)))
            .collect(Collectors.joining("/"));
    String ad = g.hasAD() ? Arrays.stream(g.getAD()).mapToObj(String::valueOf).collect(Collectors.joining(",")) : "-";
    String dp = g.hasDP() ? String.valueOf(g.getDP()) : "-";
    String gq = g.hasGQ() ? String.valueOf(g.getGQ()) : "-";
    String pl = g.hasPL() ? Arrays.stream(g.getPL()).mapToObj(String::valueOf).collect(Collectors.joining(",")) : "-";
    return info + " | " + gt + " " + ad + " " + dp + " " + gq + " " + pl;
}

String gvcfAnnText(VariantContext vc) {
    Genotype g = vc.getGenotype(0);
    Object sb = g.getExtendedAttribute("SB");
    return annText(vc) + " SB " + (sb == null ? "-" : typed(sb));
}

// ---- 1. synthetic cases --------------------------------------------------------------------------
String BASES = "ACGT";
String randBases(Random R, int n) {
    StringBuilder sb = new StringBuilder();
    for (int k = 0; k < n; k++) sb.append(BASES.charAt(R.nextInt(4)));
    return sb.toString();
}

class Syn { VariantContext vc; AlleleLikelihoods<GATKRead, Allele> lk; }

Syn genSyn(int i) {
    Random R = new Random(1000003L * i + 77);
    int ploidy = R.nextInt(4) == 0 ? 1 : 2;
    int start = 1000 + R.nextInt(50);
    int refLen = 1 + R.nextInt(3);
    List<Allele> al = new ArrayList<>();
    al.add(Allele.create(randBases(R, refLen), true));
    int nAlts = 1 + R.nextInt(4);
    boolean star = false;
    while (al.size() < nAlts + 1) {
        Allele a;
        if (!star && R.nextInt(8) == 0) { a = Allele.SPAN_DEL; star = true; }
        else a = Allele.create(randBases(R, 1 + R.nextInt(4)), false);
        boolean dup = false;
        for (Allele b : al) if (b.equals(a, true)) dup = true;
        if (!dup) al.add(a);
    }
    List<Allele> call = new ArrayList<>();
    call.add(al.get(0));
    for (int a = 1; a < al.size(); a++) if (R.nextInt(4) != 0) call.add(al.get(a));
    if (call.size() == 1) call.add(al.get(1 + R.nextInt(nAlts)));
    int nc = call.size();
    int[] gt = new int[ploidy];
    boolean noCall = R.nextInt(20) == 0;
    for (int p = 0; p < ploidy; p++) gt[p] = noCall ? -1 : R.nextInt(nc);
    Arrays.sort(gt);
    int G = GenotypeIndexCalculator.genotypeCount(ploidy, nc);
    int[] pl = new int[G];
    for (int g = 0; g < G; g++) pl[g] = R.nextInt(3) == 0 ? R.nextInt(10) : R.nextInt(500);
    pl[R.nextInt(G)] = 0;
    int gq = R.nextInt(100);
    double phred = R.nextInt(3) == 0 ? 30 + R.nextDouble() * 100 : 30 + R.nextDouble() * 3000;
    double log10 = phred / -10.0;

    int mode = R.nextInt(4);
    int n = mode == 0 ? R.nextInt(10) : mode == 1 ? R.nextInt(26) : mode == 2 ? R.nextInt(61) : R.nextInt(3);
    int nf = R.nextInt(4) == 0 ? 1 + R.nextInt(3) : 0;
    int vcEnd = start + refLen - 1;
    int nA = al.size();
    List<GATKRead> reads = new ArrayList<>();
    List<double[]> rows = new ArrayList<>();
    for (int j = 0; j < n + nf; j++) {
        boolean filtered = j >= n;
        int len = 10 + R.nextInt(60);
        int leadH = R.nextInt(8) == 0 ? 1 + R.nextInt(5) : 0;
        int leadS = R.nextInt(5) == 0 ? 1 + R.nextInt(8) : 0;
        int trailS = R.nextInt(5) == 0 ? 1 + R.nextInt(8) : 0;
        int trailH = R.nextInt(8) == 0 ? 1 + R.nextInt(5) : 0;
        int core = len - leadS - trailS;
        if (core < 1) { leadS = 0; trailS = 0; core = len; }
        int shape = R.nextInt(12);
        StringBuilder cig = new StringBuilder();
        if (leadH > 0) cig.append(leadH).append('H');
        if (leadS > 0) cig.append(leadS).append('S');
        if (shape < 4 && core >= 5) {
            int k = 1 + R.nextInt(3);
            int m1 = 1 + R.nextInt(core - k - 1);
            cig.append(m1).append('M').append(k).append('I').append(core - k - m1).append('M');
        } else if (shape < 8 && core >= 2) {
            int d = 1 + R.nextInt(3);
            int m1 = 1 + R.nextInt(core - 1);
            cig.append(m1).append('M').append(d).append('D').append(core - m1).append('M');
        } else if (shape == 8 && core >= 3) {
            int k = 1 + R.nextInt(2);
            cig.append(k).append('I').append(core - k).append('M');
        } else {
            cig.append(core).append('M');
        }
        if (trailS > 0) cig.append(trailS).append('S');
        if (trailH > 0) cig.append(trailH).append('H');
        int sp = R.nextInt(6);
        int rs;
        if (shape == 8 && sp < 3) rs = vcEnd + 1;
        else if (sp == 0) rs = start + R.nextInt(80) - 60;
        else rs = start - R.nextInt(len) + R.nextInt(3);
        if (rs < 1) rs = 1;
        byte[] bases = randBases(R, len).getBytes();
        byte[] quals = new byte[len];
        for (int k = 0; k < len; k++) quals[k] = (byte) (R.nextInt(4) == 0 ? 30 : 2 + R.nextInt(40));
        int mq;
        if (filtered) mq = R.nextInt(20);
        else {
            int t = R.nextInt(10);
            mq = t == 0 ? 0 : t == 1 ? 255 : t == 2 ? 60 : 20 + R.nextInt(41);
        }
        boolean rev = R.nextBoolean();
        GATKRead r = ArtificialReadUtils.createArtificialRead(HEADER, "r" + j, 0, rs, bases, quals, cig.toString());
        r.setMappingQuality(mq);
        r.setIsReverseStrand(rev);
        reads.add(r);
        double[] v = new double[nA];
        if (!filtered) {
            int style = R.nextInt(6);
            if (style == 0) {
                double x = -R.nextDouble() * 5;
                Arrays.fill(v, x);
            } else if (style == 1) {
                int best = R.nextInt(nA);
                double base = -R.nextDouble() * 3;
                for (int a = 0; a < nA; a++) v[a] = a == best ? base : base - (0.5 + R.nextDouble() * 5);
            } else if (style == 2) {
                double base = -R.nextDouble() * 3;
                for (int a = 0; a < nA; a++) v[a] = base - R.nextDouble() * 0.3;
            } else if (style == 3) {
                for (int a = 0; a < nA; a++) v[a] = R.nextInt(3) == 0 ? Double.NEGATIVE_INFINITY : -R.nextDouble() * 10;
            } else {
                for (int a = 0; a < nA; a++) v[a] = -R.nextDouble() * 10;
            }
        }
        rows.add(v);
    }
    Map<String, List<GATKRead>> ev = new HashMap<>();
    ev.put("S", reads);
    AlleleLikelihoods<GATKRead, Allele> lk = new AlleleLikelihoods<>(SAMPLES, new IndexedAlleleList<>(al), ev);
    LikelihoodMatrix<GATKRead, Allele> mx = lk.sampleMatrix(0);
    for (int r = 0; r < rows.size(); r++) for (int a = 0; a < nA; a++) mx.set(a, r, rows.get(r)[a]);
    List<Allele> gtAlleles = new ArrayList<>();
    for (int p = 0; p < ploidy; p++) gtAlleles.add(gt[p] < 0 ? Allele.NO_CALL : call.get(gt[p]));
    Genotype g = new GenotypeBuilder("S").alleles(gtAlleles).PL(pl).GQ(gq).make();
    Syn s = new Syn();
    s.vc = new VariantContextBuilder("src", "t0", start, vcEnd, call).log10PError(log10).genotypes(g).make();
    s.lk = lk;
    return s;
}

String synText(int i) {
    Syn s = genSyn(i);
    try {
        return annText(ANNOT.annotateContext(s.vc, new FeatureContext(), null, s.lk, a -> true));
    } catch (RuntimeException ex) {
        return "EXC " + ex.getClass().getSimpleName();
    }
}

{
    Utils.resetRandomGenerator();
    List<String> explicitRows = new ArrayList<>();
    List<String> digests = new ArrayList<>();
    Fnv64 total = new Fnv64();
    Fnv64 chunk = new Fnv64();
    int exc = 0, qd = 0, fs0 = 0, rankNeg0 = 0, rankAbsent = 0, eh = 0, noCall = 0, noDepth = 0;
    long t0 = System.currentTimeMillis();
    for (int i = 0; i < N_SYN; i++) {
        String text = synText(i);
        if (text.startsWith("EXC")) exc++;
        if (text.contains("QD=")) qd++; else noDepth++;
        if (text.contains("FS=s0.000;")) fs0++;
        if (text.contains("RankSum=s-0.000")) rankNeg0++;
        if (!text.contains("ReadPosRankSum=")) rankAbsent++;
        if (text.contains("ExcessHet=s3.0103")) eh++;
        if (text.contains("| .")) noCall++;
        if (i < N_SYN_EXPLICIT) explicitRows.add("syn\t" + i + "\t" + text);
        byte[] b = (text + "\n").getBytes();
        chunk.bytes(b);
        total.bytes(b);
        if ((i + 1) % SYN_CHUNK == 0) {
            digests.add("chunk\t" + (i + 1 - SYN_CHUNK) + "\t" + hex(chunk.finish()));
            chunk = new Fnv64();
        }
    }
    digests.add("total\t" + N_SYN + "\t" + hex(total.finish()));
    digests.add("rng\t" + N_SYN + "\t" + hex(Utils.getRandomGenerator().nextLong()));
    Files.write(Paths.get(OUT_DIR + "annotation_syn_values.tsv"), explicitRows);
    Files.write(Paths.get(OUT_DIR + "annotation_syn_digests.tsv"), digests);
    System.out.println("synthetic: " + N_SYN + " cases, " + exc + " exceptions, " + qd + " with QD (" + noDepth + " without), "
            + fs0 + " FS=0.000, " + rankNeg0 + " rank sums -0.000, " + rankAbsent + " without ReadPosRankSum, " + eh
            + " ExcessHet=3.0103, " + noCall + " no-calls; " + digests.get(digests.size() - 2) + "; seconds "
            + (System.currentTimeMillis() - t0) / 1000.0);
}

// ---- 8a. GVCF synthetic cases ---------------------------------------------------------------------
String gvcfSynText(int i) {
    Syn s = genSyn(i);
    try {
        s.lk.addNonReferenceAllele(Allele.NON_REF_ALLELE);
        List<Allele> al = new ArrayList<>(s.vc.getAlleles());
        al.add(Allele.NON_REF_ALLELE);
        // the PLs gain the genotypes with <NON_REF> (the last allele: appended in genotype order)
        Genotype g0 = s.vc.getGenotype(0);
        int[] pl0 = g0.getPL();
        int[] pl = Arrays.copyOf(pl0, GenotypeIndexCalculator.genotypeCount(g0.getPloidy(), al.size()));
        for (int k = pl0.length; k < pl.length; k++) pl[k] = 100 + 7 * k;
        Genotype g1 = new GenotypeBuilder(g0).PL(pl).make();
        VariantContext vc = new VariantContextBuilder(s.vc).alleles(al).genotypes(g1).make();
        return gvcfAnnText(GVCF_ANNOT.annotateContext(vc, new FeatureContext(), null, s.lk, a -> true));
    } catch (RuntimeException ex) {
        if (EXC_PRINTED++ < 5) System.out.println("gvcf syn " + i + ": " + ex);
        return "EXC " + ex.getClass().getSimpleName();
    }
}
int EXC_PRINTED = 0;

{
    List<String> explicitRows = new ArrayList<>();
    List<String> digests = new ArrayList<>();
    Fnv64 total = new Fnv64();
    Fnv64 chunk = new Fnv64();
    int exc = 0, raw = 0, sbs = 0;
    for (int i = 0; i < N_GVCF_SYN; i++) {
        String text = gvcfSynText(i);
        if (text.startsWith("EXC")) exc++;
        if (text.contains("RAW_MQandDP=")) raw++;
        if (!text.endsWith(" SB -")) sbs++;
        if (i < N_GVCF_SYN_EXPLICIT) explicitRows.add("gvcf\t" + i + "\t" + text);
        byte[] b = (text + "\n").getBytes();
        chunk.bytes(b);
        total.bytes(b);
        if ((i + 1) % SYN_CHUNK == 0) {
            digests.add("chunk\t" + (i + 1 - SYN_CHUNK) + "\t" + hex(chunk.finish()));
            chunk = new Fnv64();
        }
    }
    digests.add("total\t" + N_GVCF_SYN + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "annotation_gvcf_values.tsv"), explicitRows);
    Files.write(Paths.get(OUT_DIR + "annotation_gvcf_digests.tsv"), digests);
    System.out.println("gvcf synthetic: " + N_GVCF_SYN + " cases, " + exc + " exceptions, " + raw + " with RAW_MQandDP, " + sbs + " with SB; "
            + digests.get(digests.size() - 1));
}

// ---- 2. MannWhitneyU ------------------------------------------------------------------------------
int mwuLength(Random R) {
    int mode = R.nextInt(20);
    if (mode < 8) return R.nextInt(10);
    if (mode < 14) return R.nextInt(25);
    if (mode < 19) return 10 + R.nextInt(200);
    return 2000 + R.nextInt(3000);
}
{
    List<String> rows = new ArrayList<>();
    Fnv64 total = new Fnv64();
    int exact = 0, normal = 0, nan = 0;
    for (int i = 0; i < N_MWU; i++) {
        Random R = new Random(31L * i + 5);
        int n1 = mwuLength(R);
        int n2 = mwuLength(R);
        int range = 1 + R.nextInt(60);
        double[] s1 = new double[n1];
        double[] s2 = new double[n2];
        for (int k = 0; k < n1; k++) s1[k] = R.nextInt(range);
        for (int k = 0; k < n2; k++) s2[k] = R.nextInt(range);
        MannWhitneyU.Result res = new MannWhitneyU().test(s1, s2, MannWhitneyU.TestType.FIRST_DOMINATES);
        if (Double.isNaN(res.getZ())) nan++; else if (n1 < 10 && n2 < 10) exact++; else normal++;
        String text = n1 + " " + n2 + " " + bits(res.getU()) + " " + bits(res.getZ()) + " " + bits(res.getP())
                + " " + (Double.isNaN(res.getZ()) ? "-" : String.format("%.3f", res.getZ()));
        if (i < N_MWU_EXPLICIT) rows.add("mwu\t" + i + "\t" + text);
        total.bytes((text + "\n").getBytes());
    }
    rows.add("total\t" + N_MWU + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "annotation_mwu.tsv"), rows);
    System.out.println("mwu: " + exact + " exact, " + normal + " normal, " + nan + " NaN");
}

// ---- 3. FisherStrand / StrandOddsRatio tables ---------------------------------------------------
{
    List<String> rows = new ArrayList<>();
    Fnv64 total = new Fnv64();
    int normalised = 0;
    for (int i = 0; i < N_TAB; i++) {
        Random R = new Random(77L * i + 3);
        int mode = R.nextInt(4);
        int[] c = new int[4];
        if (mode == 0) for (int k = 0; k < 4; k++) c[k] = R.nextInt(6);
        else if (mode == 1) for (int k = 0; k < 4; k++) c[k] = R.nextInt(120);
        else if (mode == 2) {
            int target = 395 + R.nextInt(11);
            c[0] = R.nextInt(target + 1);
            c[1] = R.nextInt(target - c[0] + 1);
            c[2] = R.nextInt(target - c[0] - c[1] + 1);
            c[3] = target - c[0] - c[1] - c[2];
        } else for (int k = 0; k < 4; k++) c[k] = R.nextInt(2000);
        if (c[0] + c[1] + c[2] + c[3] > 400) normalised++;
        int[][] t = { { c[0], c[1] }, { c[2], c[3] } };
        double p = FisherStrand.pValueForContingencyTable(t);
        String fs = FisherStrand.makeValueObjectForAnnotation(t);
        double sor = StrandOddsRatio.calculateSOR(t);
        String text = c[0] + "," + c[1] + "," + c[2] + "," + c[3] + " " + bits(p) + " " + fs + " " + bits(sor) + " "
                + StrandOddsRatio.formattedValue(sor);
        if (i < N_TAB_EXPLICIT) rows.add("tab\t" + i + "\t" + text);
        total.bytes((text + "\n").getBytes());
    }
    rows.add("total\t" + N_TAB + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "annotation_tables.tsv"), rows);
    System.out.println("tables: " + N_TAB + " (" + normalised + " normalised)");
}

// ---- 4. ExcessHet ---------------------------------------------------------------------------------
{
    List<String> rows = new ArrayList<>();
    for (int ref = 0; ref <= 8; ref++)
        for (int het = 0; het <= 8; het++)
            for (int hom = 0; hom <= 8; hom++) {
                double v = ExcessHet.calculateEH(new GenotypeCounts(ref, het, hom), 1).getRight();
                rows.add(ref + "\t" + het + "\t" + hom + "\t" + bits(v) + "\t" + String.format("%.4f", v));
            }
    for (int[] t : new int[][] { { 0, 60, 0 }, { 40, 0, 40 }, { 1000, 3, 1 }, { 0, 200, 0 }, { 500, 500, 500 } }) {
        double v = ExcessHet.calculateEH(new GenotypeCounts(t[0], t[1], t[2]), 1).getRight();
        rows.add(t[0] + "\t" + t[1] + "\t" + t[2] + "\t" + bits(v) + "\t" + String.format("%.4f", v));
    }
    Files.write(Paths.get(OUT_DIR + "annotation_excesshet.tsv"), rows);
}

// ---- 5. QD fix-up at the boundary -----------------------------------------------------------------
{
    List<String> rows = new ArrayList<>();
    Utils.resetRandomGenerator();
    double[] qds = { Math.nextDown(35.0), 35.0, Math.nextUp(35.0), 34.995, 35.0, 1e300, 0.0, 34.0, 100.0, 36.0,
            Double.POSITIVE_INFINITY, Double.NaN, 12.345, 35.0, 35.0 };
    for (double q : qds) {
        double v = QualByDepth.fixTooHighQD(q);
        rows.add(bits(q) + "\t" + bits(v) + "\t" + String.format("%.2f", v));
    }
    Files.write(Paths.get(OUT_DIR + "annotation_qd.tsv"), rows);
}

// ---- 6. hand cases ----------------------------------------------------------------------------------
// SPEC: "ploidy|start|likelihood alleles|call alleles|GT|PL|GQ|phred QUAL|reads" with alleles as
// toString ('A*' = reference A, '*' = the spanning deletion), GT indexes into the call alleles
// joined '/' ('.' = no-call), reads joined ';', each "start:cigar:MQ:F or R:base quality:values"
// (every base 'A' and of the same quality; one log10 likelihood per likelihood allele, joined ',').
// QUAL enters as log10PError = phred / -10.0. One Random, reset once, over the cases in order.
String[] HAND = {
    // FS exactly 0 (balanced strands, p = 1), SOR ln 2
    "fs_zero|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|90:30M:60:F:30:-0.1,-5.0;91:30M:60:R:31:-0.1,-5.0;92:30M:60:F:32:-0.1,-5.0;93:30M:60:R:33:-0.1,-5.0;"
        + "94:30M:60:F:20:-5.0,-0.1;95:30M:60:R:21:-5.0,-0.1;96:30M:50:F:22:-5.0,-0.1;97:30M:40:R:23:-5.0,-0.1",
    // no alternate-supporting read: every rank sum NaN, so absent
    "ranksum_nan|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|90:30M:60:F:30:-0.1,-5.0;91:30M:60:R:31:-0.1,-5.0;92:30M:60:F:32:-0.1,-5.0;93:30M:60:R:33:-0.1,-5.0",
    // QD = 30.125 / 1: half-up on Double.toString's digits
    "qd_half_up|2|100|A*,C|A*,C|0/1|300,0,300|99|30.125|90:30M:60:F:30:-5.0,-0.1",
    // QD >= 35: the fix-up draws from the run's Random
    "qd_fixup|2|100|A*,C|A*,C|1/1|900,300,0|99|3000.0|90:30M:60:F:30:-5.0,-0.1;91:30M:60:R:31:-5.0,-0.1",
    "qd_fixup2|2|100|A*,C|A*,C|0/1|900,0,300|99|2000.5|90:30M:60:F:30:-5.0,-0.1;91:30M:60:R:31:-0.1,-5.0;92:30M:60:R:31:-5.0,-0.1",
    // every MQ 255: MQ is 0/0 (NaN), MQ-based rank sums have no usable read
    "mq255|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|90:30M:255:F:30:-0.1,-5.0;91:30M:255:R:31:-5.0,-0.1;92:30M:255:R:31:-5.0,-0.1",
    // no evidence at all
    "no_reads|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|",
    // a no-call genotype: no AD/DP, no AC/AF/AN, no QD
    "no_call|2|100|A*,C|A*,C|./.|0,0,0|0|50.0|90:30M:60:F:30:-0.1,-5.0;91:30M:60:R:31:-5.0,-0.1",
    // multi-allelic with '*': AC/AF lists, a 0 AF
    "multi_star|2|100|AC*,A,*,ACC|AC*,A,*|1/2|900,500,600,0,400,800|99|700.0|90:30M:60:F:30:-5.0,-0.1,-6.0,-7.0;91:30M:60:R:30:-5.0,-6.0,-0.1,-7.0;"
        + "92:30M:60:F:30:-0.1,-6.0,-7.0,-8.0;93:30M:60:R:30:-6.0,-7.0,-8.0,-0.1",
    "multi_zero_af|2|100|A*,C,G|A*,C,G|0/1|300,0,300,400,500,600|99|400.0|90:30M:60:F:30:-5.0,-0.1,-6.0;91:30M:60:R:30:-0.1,-6.0,-7.0",
    // haploid: no ExcessHet
    "haploid|1|100|A*,T|A*,T|1|900,0|99|900.0|90:30M:60:F:30:-5.0,-0.1;91:30M:60:R:30:-5.0,-0.1;92:30M:60:R:30:-0.1,-5.0",
    // MQ-filtered reads at 0: in INFO DP and MQ, not in AD/DP
    "filtered|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|90:30M:60:F:30:-0.1,-5.0;91:30M:60:R:31:-5.0,-0.1;92:30M:60:F:32:-5.0,-0.1;"
        + "93:30M:10:R:33:0.0,0.0;94:30M:0:F:34:0.0,0.0",
    // a read starting with an insertion just after the site (ReadPos 0), one deleting the site
    // (no BaseQ), hard clips counted in ReadPos, soft clips in the overlap test
    "geometry|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|101:2I20M:60:F:30:-5.0,-0.1;95:3M4D20M:60:R:31:-5.0,-0.1;80:3H25M2H:60:F:32:-0.1,-5.0;"
        + "102:5S20M:60:R:33:-0.1,-5.0;70:20M8S:60:F:34:-5.0,-0.1;60:10M:60:F:35:-0.1,-5.0;99:4S10M2I5M:60:R:36:-5.0,-0.1",
    // homozygous-variant ExcessHet
    "excesshet_homvar|2|100|A*,C|A*,C|1/1|400,300,0|99|500.0|90:30M:60:F:30:-5.0,-0.1;91:30M:60:R:30:-5.0,-0.1",
    "excesshet_het|2|100|A*,C|A*,C|0/1|400,0,300|99|500.0|90:30M:60:F:30:-5.0,-0.1;91:30M:60:R:30:-0.1,-5.0",
    // the call dropped an allele: reads best for it count neither in AD (marginalised) nor in FS
    "call_subset|2|100|A*,C,G|A*,G|0/1|300,0,300|99|500.0|90:30M:60:F:30:-5.0,-0.1,-6.0;91:30M:60:R:30:-5.0,-0.1,-6.0;"
        + "92:30M:60:F:30:-6.0,-5.0,-0.1;93:30M:60:R:30:-0.1,-6.0,-5.0",
    // ties within 0.2: uninformative, the reference wins the tie but nothing is counted
    "ties|2|100|A*,C|A*,C|0/1|300,0,300|99|500.0|90:30M:60:F:30:-1.0,-1.0;91:30M:60:R:30:-1.0,-1.1;92:30M:60:F:30:-1.15,-1.0;"
        + "93:30M:60:R:30:-1.0,-1.3;94:30M:60:F:30:-Infinity,-Infinity",
    // AD marginalises through a HashMap keyed by Allele.hashCode: for A*, C, G its order is C, A*, G,
    // which a NaN likelihood (NaN never wins a '>' but blocks the first slot) makes visible
    "nan_order|2|100|A*,C,G|A*,C,G|0/1|300,0,300,400,500,600|99|500.0|90:30M:60:F:30:NaN,-1.0,-5.0;91:30M:60:R:30:NaN,-5.0,-1.0",
};

Syn handSyn(String spec) {
    String[] f = spec.split("\\|", -1);
    int ploidy = Integer.parseInt(f[0]);
    int start = Integer.parseInt(f[1]);
    java.util.function.Function<String, Allele> parse = s -> s.equals("*") ? Allele.SPAN_DEL
            : s.endsWith("*") ? Allele.create(s.substring(0, s.length() - 1), true) : Allele.create(s, false);
    List<Allele> al = Arrays.stream(f[2].split(",")).map(parse).collect(Collectors.toList());
    List<Allele> call = Arrays.stream(f[3].split(",")).map(parse).collect(Collectors.toList());
    List<Allele> gtAlleles = Arrays.stream(f[4].split("/")).map(s -> s.equals(".") ? Allele.NO_CALL : call.get(Integer.parseInt(s)))
            .collect(Collectors.toList());
    if (gtAlleles.size() != ploidy) throw new IllegalStateException("ploidy");
    int[] pl = Arrays.stream(f[5].split(",")).mapToInt(Integer::parseInt).toArray();
    int gq = Integer.parseInt(f[6]);
    double log10 = Double.parseDouble(f[7]) / -10.0;
    List<GATKRead> reads = new ArrayList<>();
    List<double[]> rows = new ArrayList<>();
    if (!f[8].isEmpty()) {
        int j = 0;
        for (String rd : f[8].split(";")) {
            String[] p = rd.split(":");
            Cigar cigar = TextCigarCodec.decode(p[1]);
            int len = cigar.getReadLength();
            byte[] bases = new byte[len];
            byte[] quals = new byte[len];
            Arrays.fill(bases, (byte) 'A');
            Arrays.fill(quals, (byte) Integer.parseInt(p[4]));
            GATKRead r = ArtificialReadUtils.createArtificialRead(HEADER, "h" + j++, 0, Integer.parseInt(p[0]), bases, quals, p[1]);
            r.setMappingQuality(Integer.parseInt(p[2]));
            r.setIsReverseStrand(p[3].equals("R"));
            reads.add(r);
            rows.add(Arrays.stream(p[5].split(",")).mapToDouble(Double::parseDouble).toArray());
        }
    }
    Map<String, List<GATKRead>> ev = new HashMap<>();
    ev.put("S", reads);
    AlleleLikelihoods<GATKRead, Allele> lk = new AlleleLikelihoods<>(SAMPLES, new IndexedAlleleList<>(al), ev);
    LikelihoodMatrix<GATKRead, Allele> mx = lk.sampleMatrix(0);
    for (int r = 0; r < rows.size(); r++) for (int a = 0; a < al.size(); a++) mx.set(a, r, rows.get(r)[a]);
    Genotype g = new GenotypeBuilder("S").alleles(gtAlleles).PL(pl).GQ(gq).make();
    Syn s = new Syn();
    s.vc = new VariantContextBuilder("src", "t0", start, start + al.get(0).length() - 1, call).log10PError(log10).genotypes(g).make();
    s.lk = lk;
    return s;
}

{
    List<String> rows = new ArrayList<>();
    Utils.resetRandomGenerator();
    for (String spec : HAND) {
        String name = spec.substring(0, spec.indexOf('|'));
        String body = spec.substring(spec.indexOf('|') + 1);
        Syn s = handSyn(body);
        String text;
        try {
            text = annText(ANNOT.annotateContext(s.vc, new FeatureContext(), null, s.lk, a -> true));
        } catch (RuntimeException ex) {
            text = "EXC " + ex.getClass().getSimpleName();
        }
        rows.add(name + "\t" + body + "\t" + text);
    }
    Files.write(Paths.get(OUT_DIR + "annotation_hand.tsv"), rows);
}

// ---- 7. end to end -----------------------------------------------------------------------------
CachingIndexedFastaSequenceFile REF = new CachingIndexedFastaSequenceFile(FASTA);
ReferenceDataSource REF_SOURCE = ReferenceDataSource.of(FASTA);
HaplotypeCallerArgumentCollection HC_ARGS = new HaplotypeCallerArgumentCollection();
ReadThreadingAssembler ENGINE = HC_ARGS.createReadThreadingAssembler();
SmithWatermanAligner ALIGNER = SmithWatermanJavaAligner.getInstance();
SWParameters SW = HC_ARGS.getReadToHaplotypeSWParameters();
Logger LOGGER = LogManager.getLogger("hc-annotation-fixtures");
AssemblyRegionTrimmer TRIMMER = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), HEADER.getSequenceDictionary());
ReadLikelihoodCalculationEngine LK_ENGINE = AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(HC_ARGS.likelihoodArgs,
        HC_ARGS.fbargs, !HC_ARGS.softClipLowQualityEnds, HC_ARGS.likelihoodArgs.likelihoodEngineImplementation);

class AnnotatingEngine extends HaplotypeCallerGenotypingEngine {
    AnnotatingEngine(HaplotypeCallerArgumentCollection args) {
        super(args, SAMPLES, false, false);
        setAnnotationEngine(ANNOT);
    }
}

HaplotypeCallerArgumentCollection argsWith(int ploidy) {
    HaplotypeCallerArgumentCollection a = new HaplotypeCallerArgumentCollection();
    a.standardArgs.genotypeArgs.samplePloidy = ploidy;
    return a;
}
AnnotatingEngine DIPLOID = new AnnotatingEngine(argsWith(2));
AnnotatingEngine HAPLOID = new AnnotatingEngine(argsWith(1));

// the arguments HaplotypeCallerEngine.validateAndInitializeArgs leaves for -ERC GVCF (as hc-genotyping-fixtures.jsh)
class GvcfAnnotatingEngine extends HaplotypeCallerGenotypingEngine {
    GvcfAnnotatingEngine(HaplotypeCallerArgumentCollection args) {
        super(args, SAMPLES, false, false);
        setAnnotationEngine(GVCF_ANNOT);
    }
}
HaplotypeCallerArgumentCollection gvcfArgsWith(int ploidy) {
    HaplotypeCallerArgumentCollection a = argsWith(ploidy);
    a.emitReferenceConfidence = ReferenceConfidenceMode.GVCF;
    a.standardArgs.genotypeArgs.standardConfidenceForCalling = -0.0;
    a.standardArgs.annotateAllSitesWithPLs = true;
    return a;
}
GvcfAnnotatingEngine GVCF_DIPLOID = new GvcfAnnotatingEngine(gvcfArgsWith(2));
GvcfAnnotatingEngine GVCF_HAPLOID = new GvcfAnnotatingEngine(gvcfArgsWith(1));

String finalText(VariantContext vc, boolean gvcf) {
    return vc.getStart() + " " + vc.getEnd() + " " + vc.getAlleles().stream().map(Allele::toString).collect(Collectors.joining(","))
            + " " + bits(vc.getPhredScaledQual()) + " " + (gvcf ? gvcfAnnText(vc) : annText(vc));
}

// the pipeline of hc-calling-fixtures.jsh caseText, verbatim up to assignGenotypeLikelihoods
String caseText(int i, Case c, boolean gvcf) throws Exception {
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
    HaplotypeCallerGenotypingEngine eng = gvcf ? (ploidy == 1 ? GVCF_HAPLOID : GVCF_DIPLOID) : (ploidy == 1 ? HAPLOID : DIPLOID);
    List<VariantContext> finals;
    try {
        Map<String, List<GATKRead>> filt = new HashMap<>();
        filt.put("S", new ArrayList<>(filtered));
        CalledHaplotypes ch = eng.assignGenotypeLikelihoods(lk.alleles(), lk, filt, trimmed.getFullReferenceWithPadding(),
                trimmed.getPaddedReferenceLoc(), rg.getSpan(), new FeatureContext(), Collections.emptyList(), gvcf, 0, HEADER,
                false, new HashSet<>(), lk);
        finals = ch.getCalls();
    } catch (RuntimeException ex) {
        return "GEXC " + ex.getClass().getSimpleName();
    }
    StringBuilder sb = new StringBuilder("G " + ploidy + " F " + finals.size());
    for (VariantContext v : finals) sb.append(" ; ").append(finalText(v, gvcf));
    return sb.toString();
}

{
    Utils.resetRandomGenerator();
    List<String> explicitRows = new ArrayList<>();
    List<String> digests = new ArrayList<>();
    Fnv64 total = new Fnv64();
    Fnv64 chunk = new Fnv64();
    int regions = 0, records = 0, qdFixed = 0;
    long t0 = System.currentTimeMillis();
    for (int i = 0; i < N_GENOTYPED; i++) {
        String text = caseText(i, CASES.get(i), false);
        if (text.startsWith("G ")) {
            regions++;
            records += Integer.parseInt(text.split(" ")[3]);
        }
        if (i < N_EXPLICIT) explicitRows.add("case\t" + i + "\t" + text);
        byte[] b = (text + "\n").getBytes();
        chunk.bytes(b);
        total.bytes(b);
        if ((i + 1) % REGION_CHUNK == 0) {
            digests.add("chunk\t" + (i + 1 - REGION_CHUNK) + "\t" + hex(chunk.finish()));
            chunk = new Fnv64();
        }
    }
    digests.add("total\t" + N_GENOTYPED + "\t" + hex(total.finish()));
    digests.add("rng\t" + N_GENOTYPED + "\t" + hex(Utils.getRandomGenerator().nextLong()));
    Files.write(Paths.get(OUT_DIR + "annotation_regions.tsv"), explicitRows);
    Files.write(Paths.get(OUT_DIR + "annotation_region_digests.tsv"), digests);
    System.out.println("end to end: " + regions + " regions genotyped, " + records + " records; "
            + digests.get(digests.size() - 2) + "; seconds " + (System.currentTimeMillis() - t0) / 1000.0);
}

// ---- 8b. GVCF end to end ---------------------------------------------------------------------------
{
    List<String> explicitRows = new ArrayList<>();
    List<String> digests = new ArrayList<>();
    Fnv64 total = new Fnv64();
    Fnv64 chunk = new Fnv64();
    int regions = 0, records = 0;
    for (int i = 0; i < N_GVCF_GENOTYPED; i++) {
        String text = caseText(i, CASES.get(i), true);
        if (text.startsWith("G ")) {
            regions++;
            records += Integer.parseInt(text.split(" ")[3]);
        }
        if (i < N_GVCF_EXPLICIT) explicitRows.add("case\t" + i + "\t" + text);
        byte[] b = (text + "\n").getBytes();
        chunk.bytes(b);
        total.bytes(b);
        if ((i + 1) % REGION_CHUNK == 0) {
            digests.add("chunk\t" + (i + 1 - REGION_CHUNK) + "\t" + hex(chunk.finish()));
            chunk = new Fnv64();
        }
    }
    digests.add("total\t" + N_GVCF_GENOTYPED + "\t" + hex(total.finish()));
    Files.write(Paths.get(OUT_DIR + "annotation_gvcf_regions.tsv"), explicitRows);
    Files.write(Paths.get(OUT_DIR + "annotation_gvcf_region_digests.tsv"), digests);
    System.out.println("gvcf end to end: " + regions + " regions genotyped, " + records + " records; " + digests.get(digests.size() - 1));
}

REF.close();
Files.walk(TMP).sorted(Comparator.reverseOrder()).forEach(p -> p.toFile().delete());
/exit
