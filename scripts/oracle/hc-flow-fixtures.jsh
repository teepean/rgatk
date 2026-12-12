// Generates the HaplotypeCaller flow-mode (plan 3c-1a) numeric fixtures for crates/rgatk-hc by
// calling the real GATK 4.6.2.0 methods from the GATK local jar. Run from the repo root:
//   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-flow-fixtures.jsh
//
// Each section is a method; the bottom of the file calls them in order. Doubles are written as raw
// bits, 16 hex digits (Double.doubleToRawLongBits); "EXC" marks a call where GATK throws.
//
// Section "quality" -> crates/rgatk-hc/tests/data/flow_quality.tsv (Rust side:
// crates/rgatk-hc/tests/flow_quality.rs), one row per line:
//   qualToErrorProb\t<q>\t<p>          QualityUtils.qualToErrorProb((byte) q), q = 0..93
//   qualToLogProb\t<q>\t<p>            NaturalLogUtils.qualToLogProb((byte) q), q = 0..93
//   errorProbToQual\t<p>\t<qual|EXC>   QualityUtils.errorProbToQual(p) & 0xff
//   logLikelihoodRatio\t<r>\t<a>\t<p>\t<llr|EXC>
//                                      Mutect2Engine.logLikelihoodRatio(r, a, p), r, a = 0..40
// All four methods are public, so no reflection is needed.
//
// Section "clipping" -> crates/rgatk-hc/tests/data/flow_{clipping,finalize}.tsv (Rust side:
// crates/rgatk-hc/tests/flow_clipping.rs). The reads are SAM text lines parsed by htsjdk's own
// SAMLineParser against FLOW_HEADER (rg1 has FO, rg2 has none), so B:C/B:S/B:I carry htsjdk's
// unsigned flag and an H value is its byte[]. Both files start with the header lines:
//   header\t<SAM header line>
// flow_clipping.tsv, one row per (read, read-group variant, operation):
//   clip\t<case>\t<op>\t<a>\t<b>\t<out>\t<SAM fields...>
//     case = <read>.<rg1|rg2|none|rgX> (rgX names a read group the header lacks);
//     op   = lowQualEnds (a = the byte), softClipped, revert, revertWithTags, toRegion (a, b),
//            leftTail (a), rightTail (a), bothEnds (a, b), adaptor: ReadClipper's public statics,
//            and revertWithTags the private AssemblyBasedCallerUtils.revertSoftClippedBases (the
//            os/oe wrapper, by reflection). Each op gets a freshly parsed read.
// flow_finalize.tsv:
//   region\t<i>\t<start>\t<end>        the active span (padding 100, contig 1, LN 1000000)
//   read\t<i>\t<SAM fields...>          the region's reads, in order
//   out\t<i>\t<read|EXC>                finalizeRegion's reads, in order, after
//       AssemblyBasedCallerUtils.finalizeRegion(region, false, false, (byte) -1, header,
//       samples, true, false, true, true) (the flow-mode arguments).
// <out>/<read> = [name|]flags|start|end|cigar|bases|quals hex|mapq|tlen|tags, GATK's getters;
// tags sorted, ';'-joined, each <tag>:<type>:<value>: Z:<s>, A:<c>, i:<integer>, f:<float bits>,
// B<c|C|s|S|i|I|f>:<v,...> (unsigned arrays widened, floats as 8 hex digits of the raw bits).
//
// Section "pruner" -> crates/rgatk-hc/tests/data/flow_pruner.tsv (Rust side:
// crates/rgatk-hc/tests/flow_pruner.rs): AdaptiveChainPruner on built ReadThreadingGraphs; the
// format is described at the section.
//
// Section "reads" (plan 3c-1b) -> crates/rgatk-hc/tests/data/flow_reads.tsv (Rust side:
// crates/rgatk-hc/tests/flow_read.rs): FlowBasedKeyCodec, FlowBasedRead's tp path and
// FlowBasedHaplotype; the format is described at the section.
//
// Section "engine" (plan 3c-1b) -> crates/rgatk-hc/tests/data/flow_likelihood.tsv (Rust side:
// crates/rgatk-hc/tests/flow_likelihood.rs): FlowBasedAlignmentLikelihoodEngine's scores,
// disqualification thresholds and matrices; the format is described at the section.
//
// Section "uncollapse" (plan 3c-1b) -> crates/rgatk-hc/tests/data/flow_uncollapse.tsv (Rust side:
// crates/rgatk-hc/tests/flow_uncollapse.rs): LongHomopolymerHaplotypeCollapsingEngine's uncollapse
// after the likelihoods; the format is described at the section.
//
// Section "filter" (plan 3c-1b) -> crates/rgatk-hc/tests/data/flow_allele_filter.tsv (Rust side:
// crates/rgatk-hc/tests/flow_allele_filter.rs): AlleleFilteringHC.filterAlleles,
// BaseUtils.equalUpToHmerChange and Haplotype.insertAllele; the format is described at the section.
//
// Section "frd" (plan 3c-1b) -> crates/rgatk-hc/tests/data/flow_frd.tsv (Rust side:
// crates/rgatk-hc/tests/flow_frd.rs): DRAGENGenotypesModel with FRD, the DRAGEN MQ transform and
// the soft-unclipped retain predicate; the format is described at the section.
//
// Section "legacy" (plan 3c-1b Task 10) -> crates/rgatk-hc/tests/data/flow_legacy_reads.tsv (Rust
// side: crates/rgatk-hc/tests/flow_read.rs): FlowBasedRead's vestigial kr and ti paths, on hand-made
// reads and on reads of tests/fixtures/hc/flow/flow_legacy_*.sam; the format is described at the
// section.
//
// Section "refmodel" (plan 3c-2 Task 2) -> crates/rgatk-hc/tests/data/flow_refmodel.tsv (Rust side:
// crates/rgatk-hc/tests/flow_refmodel.rs): ReferenceConfidenceModel.calculateRefConfidence with
// the normal and the flow flags; the format is described at the section.
//
// FLOW_FIXTURE_SECTIONS=reads (comma-separated section names) runs only the sections named.
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.samtools.util.BufferedLineReader;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils;
import org.broadinstitute.hellbender.utils.NaturalLogUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2Engine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.AdaptiveChainPruner;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.BaseEdge;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.BaseGraph;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.BaseVertex;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.MultiSampleEdge;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AbstractReadThreadingGraph;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.MultiDeBruijnVertex;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ReadThreadingGraph;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;

String OUT_DIR = "crates/rgatk-hc/tests/data/";

String hex(double d) { return String.format("%016x", Double.doubleToRawLongBits(d)); }

// ---------------------------------------------------------------------------------------------
// quality: the qual tables, errorProbToQual and the AdaptiveChainPruner log-likelihood ratio
// ---------------------------------------------------------------------------------------------
String qualOrExc(double p) {
    try { return Integer.toString(QualityUtils.errorProbToQual(p) & 0xff); }
    catch (IllegalArgumentException e) { return "EXC"; }
}

String llrOrExc(int r, int a, double p) {
    try { return hex(Mutect2Engine.logLikelihoodRatio(r, a, p)); }
    catch (IllegalArgumentException e) { return "EXC"; }
}

void writeQuality() throws Exception {
    var out = new ArrayList<String>();
    for (int q = 0; q <= 93; q++) out.add("qualToErrorProb\t" + q + "\t" + hex(QualityUtils.qualToErrorProb((byte) q)));
    for (int q = 0; q <= 93; q++) out.add("qualToLogProb\t" + q + "\t" + hex(NaturalLogUtils.qualToLogProb((byte) q)));
    // The plan's probabilities, then 2^-k for k = 1..60, then the validateArg edges (NaN, below 0,
    // above 1) and the signed zero and the subnormal ends.
    var ps = new ArrayList<Double>(List.of(0.0, 1e-300, 0.001, 0.5, 1.0));
    for (int k = 1; k <= 60; k++) ps.add(Math.scalb(1.0, -k));
    ps.addAll(List.of(Double.NaN, -Double.MIN_VALUE, -1.0, Math.nextUp(1.0), Double.POSITIVE_INFINITY,
                      Double.NEGATIVE_INFINITY, -0.0, Double.MIN_VALUE));
    for (double p : ps) out.add("errorProbToQual\t" + hex(p) + "\t" + qualOrExc(p));
    double[] llrPs = {0.0, 1e-4, 0.001, 0.01, 0.1, 0.5};
    for (double p : llrPs)
        for (int r = 0; r <= 40; r++)
            for (int a = 0; a <= 40; a++)
                out.add("logLikelihoodRatio\t" + r + "\t" + a + "\t" + hex(p) + "\t" + llrOrExc(r, a, p));
    Files.write(Paths.get(OUT_DIR + "flow_quality.tsv"), out);
    System.out.println("flow_quality.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// clipping: ReadClipper's hard clips with the flow tags (hardClipAttributes), the os/oe revert
// wrapper, and finalizeRegion with the flow-mode arguments
// ---------------------------------------------------------------------------------------------
String[] FLOW_HEADER = {
    "@HD\tVN:1.6\tSO:coordinate",
    "@SQ\tSN:1\tLN:1000000",
    "@RG\tID:rg1\tSM:S\tPL:ULTIMA\tFO:TGCA",
    "@RG\tID:rg2\tSM:S\tPL:ILLUMINA",
};
SAMFileHeader FLOW_HDR = new SAMTextHeaderCodec().decode(
        BufferedLineReader.fromString(String.join("\n", FLOW_HEADER) + "\n"), null);
// SILENT: the rgX variant names a read group the header lacks, as a read can.
SAMLineParser FLOW_PARSER = new SAMLineParser(new DefaultSAMRecordFactory(), ValidationStringency.SILENT, FLOW_HDR, null, null);
java.lang.reflect.Method REVERT_WITH_TAGS;
{
    REVERT_WITH_TAGS = AssemblyBasedCallerUtils.class.getDeclaredMethod("revertSoftClippedBases", GATKRead.class);
    REVERT_WITH_TAGS.setAccessible(true);
}

class FlowGen {
    long s;
    FlowGen(long seed) { s = seed; }
    long next() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
    int nextInt(int n) { return (int) ((next() >>> 1) % n); }
}

String hexBytes(byte[] b) { StringBuilder sb = new StringBuilder(); for (byte x : b) sb.append(String.format("%02x", x & 0xff)); return sb.toString(); }

// One tag of a read spec: <tag>:<kind>:<length>, kind Bc/BC/Bs/BS/Bi/BI/Bf (a B array), Z or H,
// the length relative to the read's ("+1", "0", "-1") or absolute ("=5"); or a literal <tag>:i:<n>.
String flowTag(String spec, int readLen, FlowGen g) {
    String[] p = spec.split(":");
    if (p[1].equals("i")) return spec;
    int n = p[2].startsWith("=") ? Integer.parseInt(p[2].substring(1)) : readLen + Integer.parseInt(p[2]);
    StringBuilder sb = new StringBuilder(p[0]);
    String zChars = "ACGTacgt0123456789=-+_.xyz";
    switch (p[1]) {
        case "Z": sb.append(":Z:"); for (int i = 0; i < n; i++) sb.append(zChars.charAt(g.nextInt(zChars.length()))); return sb.toString();
        case "H": sb.append(":H:"); for (int i = 0; i < n; i++) sb.append(String.format("%02X", g.nextInt(256))); return sb.toString();
        default: break;
    }
    char sub = p[1].charAt(1);
    sb.append(":B:").append(sub);
    for (int i = 0; i < n; i++) {
        sb.append(',');
        switch (sub) {
            case 'c': sb.append(g.nextInt(256) - 128); break;
            case 'C': sb.append(g.nextInt(256)); break;
            case 's': sb.append(g.nextInt(65536) - 32768); break;
            case 'S': sb.append(g.nextInt(65536)); break;
            case 'i': sb.append((int) g.next()); break;
            case 'I': sb.append(g.next() & 0xffffffffL); break;
            case 'f': sb.append(String.valueOf((float) ((g.nextInt(2001) - 1000) / 8.0))); break;
            default: throw new IllegalArgumentException(spec);
        }
    }
    return sb.toString();
}

int[] flowQuals(String pattern, int n, FlowGen g) {
    int[] q = new int[n];
    for (int i = 0; i < n; i++) {
        switch (pattern) {
            case "ends": q[i] = i < 3 ? new int[] {2, 5, 9}[i] : i >= n - 2 ? new int[] {8, 3}[i - (n - 2)] : 20 + g.nextInt(21); break;
            case "hi": q[i] = 15 + g.nextInt(26); break;
            case "low": q[i] = g.nextInt(10); break;
            default: throw new IllegalArgumentException(pattern);
        }
    }
    return q;
}

// A read spec: "<name> <flag> <pos> <mapq> <cigar> <rnext> <pnext> <tlen> <quals: ends|hi|low|none>
// <tag spec>..."; "none" is SEQ and QUAL "*". rg is the RG value, or null for none.
String flowSamLine(String spec, String rg, FlowGen g) {
    String[] t = spec.split(" ");
    int len = TextCigarCodec.decode(t[4]).getReadLength();
    var f = new ArrayList<String>(List.of(t[0], t[1], "1", t[2], t[3], t[4], t[5], t[6], t[7]));
    if (t[8].equals("none")) { f.add("*"); f.add("*"); len = 0; }
    else {
        StringBuilder seq = new StringBuilder(), qual = new StringBuilder();
        for (int i = 0; i < len; i++) seq.append("ACGT".charAt(g.nextInt(4)));
        for (int q : flowQuals(t[8], len, g)) qual.append((char) (q + 33));
        f.add(seq.toString()); f.add(qual.toString());
    }
    for (int i = 9; i < t.length; i++) f.add(flowTag(t[i], len, g));
    if (rg != null) f.add("RG:Z:" + rg);
    return String.join("\t", f);
}

GATKRead flowRead(String samLine) { return new SAMRecordToGATKReadAdapter(FLOW_PARSER.parseLine(samLine)); }

String flowTags(SAMRecord s) {
    var parts = new ArrayList<String>();
    for (SAMRecord.SAMTagAndValue tv : s.getAttributes()) {
        Object v = tv.value;
        String d;
        if (v instanceof String) d = "Z:" + v;
        else if (v instanceof Character) d = "A:" + v;
        else if (v instanceof Float) d = "f:" + String.format("%08x", Float.floatToRawIntBits((Float) v));
        else if (v instanceof Number) d = "i:" + ((Number) v).longValue();
        else {
            boolean u = v instanceof float[] ? false : s.isUnsignedArrayAttribute(tv.tag);
            var vals = new ArrayList<String>();
            char sub;
            if (v instanceof byte[]) { sub = 'c'; for (byte x : (byte[]) v) vals.add(Long.toString(u ? x & 0xffL : x)); }
            else if (v instanceof short[]) { sub = 's'; for (short x : (short[]) v) vals.add(Long.toString(u ? x & 0xffffL : x)); }
            else if (v instanceof int[]) { sub = 'i'; for (int x : (int[]) v) vals.add(Long.toString(u ? x & 0xffffffffL : x)); }
            else if (v instanceof float[]) { sub = 'f'; for (float x : (float[]) v) vals.add(String.format("%08x", Float.floatToRawIntBits(x))); }
            else throw new IllegalStateException(v.getClass().getName());
            d = "B" + (u ? Character.toUpperCase(sub) : sub) + ":" + String.join(",", vals);
        }
        parts.add(tv.tag + ":" + d);
    }
    Collections.sort(parts);
    return String.join(";", parts);
}

String flowDescribe(GATKRead r, boolean withName) {
    SAMRecord s = ((SAMRecordToGATKReadAdapter) r).getEncapsulatedSamRecord();
    return (withName ? r.getName() + "|" : "") + s.getFlags() + "|" + r.getStart() + "|" + r.getEnd() + "|"
        + TextCigarCodec.encode(r.getCigar()) + "|" + new String(r.getBases()) + "|" + hexBytes(r.getBaseQualities()) + "|"
        + r.getMappingQuality() + "|" + r.getFragmentLength() + "|" + flowTags(s);
}

GATKRead flowOp(String op, GATKRead r, int a, int b) throws Exception {
    switch (op) {
        case "lowQualEnds": return ReadClipper.hardClipLowQualEnds(r, (byte) a);
        case "softClipped": return ReadClipper.hardClipSoftClippedBases(r);
        case "revert": return ReadClipper.revertSoftClippedBases(r);
        case "revertWithTags": return (GATKRead) REVERT_WITH_TAGS.invoke(null, r);
        case "toRegion": return ReadClipper.hardClipToRegion(r, a, b);
        case "leftTail": return ReadClipper.hardClipByReferenceCoordinatesLeftTail(r, a);
        case "rightTail": return ReadClipper.hardClipByReferenceCoordinatesRightTail(r, a);
        case "bothEnds": return ReadClipper.hardClipBothEndsByReferenceCoordinates(r, a, b);
        case "adaptor": return ReadClipper.hardClipAdaptorSequence(r);
        default: throw new IllegalArgumentException(op);
    }
}

String[] FLOW_CLIP_READS = {
    "all_tags 0 100 60 3S10M2I5M4S * 0 0 ends tp:Bc:0 t0:Z:0 kr:Bs:0 ti:Bi:0 kh:Bf:0 kf:H:0 kd:BI:0 XX:Bc:0 XS:Z:0 NM:i:3",
    "unsigned 16 200 60 2S12M1D6M2S * 0 0 hi tp:BC:0 kr:BS:0 kd:BI:0 t0:Z:-1 kh:Bf:1 kf:Bc:0 ti:Bi:-1",
    "short_tp 0 300 60 4S16M * 0 0 ends tp:Bc:-1 t0:Z:0 kd:H:-1 kh:Bf:0",
    "near_start 0 3 60 6S14M * 0 0 ends tp:Bc:0 t0:Z:0 ti:Bi:0 kf:H:0",
    "empty_after_clip 0 400 60 12M * 0 0 low tp:Bc:0 t0:Z:0 kr:Bs:0",
    "no_seq 0 500 60 3S8M * 0 0 none t0:Z:=5 XX:Bc:=2",
    "adaptor 97 600 60 2S18M = 602 15 hi tp:Bc:0 t0:Z:0 kh:Bf:0",
};

void writeClipping() throws Exception {
    var out = new ArrayList<String>();
    for (String h : FLOW_HEADER) out.add("header\t" + h);
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0xC11B);
    for (String spec : FLOW_CLIP_READS) {
        String name = spec.split(" ")[0];
        for (String rg : new String[] {"rg1", "rg2", null, "rgX"}) {
            String line = flowSamLine(spec, rg, g);
            GATKRead probe = flowRead(line);
            int s = probe.getStart(), e = probe.getEnd();
            int[][] args = {{-1, 0}, {9, 0}, {0, 0}, {0, 0}, {0, 0}, {s + 3, e - 4}, {e + 10, e + 20}, {s + 4, 0}, {e - 5, 0}, {s + 2, e - 2}, {0, 0}};
            String[] ops = {"lowQualEnds", "lowQualEnds", "softClipped", "revert", "revertWithTags", "toRegion", "toRegion", "leftTail", "rightTail", "bothEnds", "adaptor"};
            for (int k = 0; k < ops.length; k++) {
                String res;
                try { res = flowDescribe(flowOp(ops[k], flowRead(line), args[k][0], args[k][1]), false); }
                catch (Exception ex) { res = "EXC"; }
                out.add("clip\t" + name + "." + (rg == null ? "none" : rg) + "\t" + ops[k] + "\t" + args[k][0] + "\t" + args[k][1] + "\t" + res + "\t" + line);
            }
        }
    }
    Files.write(Paths.get(OUT_DIR + "flow_clipping.tsv"), out);
    System.out.println("flow_clipping.tsv lines: " + out.size());
}

// Four regions: {start, end} and their reads as {spec, rg}, in alignment-start order.
Object[][] FLOW_REGIONS = {
    {150, 250, new String[][] {
        {"a 0 45 60 5S20M * 0 0 ends tp:Bc:0 t0:Z:0 kr:Bs:0 kh:Bf:0 kf:H:0", "rg1"},
        {"b 16 60 60 3S15M2S * 0 0 ends tp:Bc:0 t0:Z:0 kr:Bs:0 kh:Bf:0 kf:H:0", "rg2"},
        {"c 0 120 60 4S10M1I10M3S * 0 0 hi tp:BC:0 t0:Z:-1 ti:BI:0", "rg1"},
        {"d 0 200 60 25M * 0 0 ends tp:Bc:0 t0:Z:0", "rg1"},
        {"e 16 330 60 18M6S * 0 0 hi tp:Bc:0 t0:Z:0 kd:Bi:0 XX:Bc:0", "rg1"},
        {"f 0 340 60 20M * 0 0 hi tp:Bc:0 t0:Z:0", "rg2"}}},
    {20, 90, new String[][] {
        {"a 0 1 60 2S10M * 0 0 ends tp:Bc:0 t0:Z:0", "rg1"},
        {"b 0 2 60 5S10M * 0 0 hi tp:Bc:0 t0:Z:0", "rg2"},
        {"c 16 3 60 6S14M * 0 0 ends tp:Bc:0 t0:Z:0 ti:Bi:0 kf:H:0", "rg1"},
        {"d 0 5 60 4S20M2S * 0 0 hi tp:BS:0 t0:Z:0", "rg1"},
        {"e 0 180 60 5M10S * 0 0 hi tp:Bc:0 t0:Z:0 kh:Bf:0", "rg1"}}},
    {500, 600, new String[][] {
        {"p 99 480 60 3S30M = 495 50 hi tp:Bc:0 t0:Z:0 kr:Bs:0", "rg1"},
        {"p 147 495 60 30M5S = 480 -50 hi tp:Bc:0 t0:Z:0 kr:Bs:0", "rg1"},
        {"u 0 520 60 2S20M * 0 0 hi tp:Bc:0 t0:Z:0", "rg2"},
        {"m 97 600 60 25M = 900 450 hi tp:Bc:0 t0:Z:0", "rg1"}}},
    {1000, 1100, new String[][] {
        {"a 0 880 60 25S30M * 0 0 hi tp:Bc:0 t0:Z:0 kh:Bf:0", "rg1"},
        {"b 0 950 1 10M2D10M4S * 0 0 ends tp:Bc:0 t0:Z:0", "rg1"},
        {"c 0 960 60 8M * 0 0 none t0:Z:=3", "rg1"},
        {"d 16 1180 60 30M3S * 0 0 hi tp:Bc:0 t0:Z:0", "rg2"},
        {"e 0 1190 60 8S10M * 0 0 hi tp:Bc:0 t0:Z:0 ti:BI:0", "rg1"},
        {"f 0 1195 60 10M * 0 0 hi tp:Bc:1 t0:Z:0", "rg1"}}},
};

void writeFinalizeFlow() throws Exception {
    var out = new ArrayList<String>();
    for (String h : FLOW_HEADER) out.add("header\t" + h);
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0xF10F);
    for (int i = 0; i < FLOW_REGIONS.length; i++) {
        int ss = (Integer) FLOW_REGIONS[i][0], se = (Integer) FLOW_REGIONS[i][1];
        out.add("region\t" + i + "\t" + ss + "\t" + se);
        var lines = new ArrayList<String>();
        for (String[] r : (String[][]) FLOW_REGIONS[i][2]) {
            String line = flowSamLine(r[0], r[1], g);
            lines.add(line);
            out.add("read\t" + i + "\t" + line);
        }
        try {
            AssemblyRegion region = new AssemblyRegion(new SimpleInterval("1", ss, se), true, 100, FLOW_HDR);
            for (String l : lines) region.add(flowRead(l));
            AssemblyBasedCallerUtils.finalizeRegion(region, false, false, (byte) -1, FLOW_HDR, new IndexedSampleList("S"), true, false, true, true);
            for (GATKRead r : region.getReads()) out.add("out\t" + i + "\t" + flowDescribe(r, true));
        } catch (RuntimeException ex) { out.add("out\t" + i + "\tEXC"); }
    }
    Files.write(Paths.get(OUT_DIR + "flow_finalize.tsv"), out);
    System.out.println("flow_finalize.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// pruner: AdaptiveChainPruner on built read-threading graphs
// ---------------------------------------------------------------------------------------------
// Each graph is built as ReadThreadingAssembler.createGraph builds it (hc-rtg-fixtures.jsh): the
// package-private constructor (kmer, debug false, the minimum base quality, 1 pruning sample,
// -1 dangling-end matching bases) by reflection, threading not only from existing vertices, the
// reference with count 1, then the reads (addRead, by reflection), buildGraphIfNecessary. Then
// new AdaptiveChainPruner<>(0.001, lod, 9.210340371976184, 100).pruneLowWeightChains(g), once per
// lod in {3.0, 2.302585092994046}, each on a freshly built graph.
//
// -> crates/rgatk-hc/tests/data/flow_pruner.tsv (Rust side: crates/rgatk-hc/tests/flow_pruner.rs):
//   hand\t<case>\t<k>\t<min base quality>\t<reference>   a hand case and its reference
//   hap\t<case>\t<i>\t<bases>                           its haplotype i (1-based; 0 is the reference)
//   tile\t<case>\t<hap>\t<len>\t<step>\t<offset>\t<copies>\t<qual>
//       reads in order: from haplotype <hap>, a read of <len> bases at offset, offset + step, ...
//       while it fits, each added <copies> times, every base quality <qual>, read group rg1
//   out\t<case>\t<text>                                 the hand case's text, or for a text
//                                                       over PR_LONG characters:
//   outd\t<case>\t<FNV-1a 64 hex of the text>\t<summary>  summary = the text with each graph
//                                                       cut to its V<n> E<m> counts
//   rand\t<i>\t<text>                                   random case i's text, i < PR_EXPLICIT
//   digest\t<i>\t<FNV-1a 64 hex of the text>            every random case
//   total\t<n>\t<FNV-1a 64 hex over every random text + '\n'>
// The random cases come from prGenCase (twin: flow_pruner.rs `gen_case`), draw for draw.
// <text> = k<k> q<min base quality> | B <graph built> | P0 <after lod 3.0> | P1 <after lod 2.30..>,
// each graph in the rtg dump format of hc-rtg-fixtures.jsh (vertex ids per graph, first seen;
// edges <src>><dst>:<multiplicity>:<pruning multiplicity>[r]); "EXC <message>" if the pruner throws.
java.lang.reflect.Constructor<ReadThreadingGraph> PR_RTG_CTOR;
java.lang.reflect.Method PR_ADD_READ;
{
    PR_RTG_CTOR = ReadThreadingGraph.class.getDeclaredConstructor(int.class, boolean.class, byte.class, int.class, int.class);
    PR_RTG_CTOR.setAccessible(true);
    PR_ADD_READ = AbstractReadThreadingGraph.class.getDeclaredMethod("addRead", GATKRead.class, SAMFileHeader.class);
    PR_ADD_READ.setAccessible(true);
}
SAMFileHeader PR_HEADER = ArtificialReadUtils.createArtificialSamHeader();
{
    SAMReadGroupRecord prRg1 = new SAMReadGroupRecord("rg1"); prRg1.setSample("S1"); PR_HEADER.addReadGroup(prRg1);
    SAMReadGroupRecord prRg2 = new SAMReadGroupRecord("rg2"); prRg2.setSample("S2"); PR_HEADER.addReadGroup(prRg2);
}
double[] PR_LODS = {3.0, 2.302585092994046};
int PR_CASES = 1500;
int PR_EXPLICIT = 6;
int PR_LONG = 20000;

class PrRead { byte[] bases; byte[] quals; String rg; PrRead(byte[] b, byte[] q, String r) { bases = b; quals = q; rg = r; } }
class PrCase { int k; int minBq; byte[] ref; List<PrRead> reads = new ArrayList<>(); }

Map<Object, Integer> PR_SEEN = new IdentityHashMap<>();
String prVid(Object v, String seq) {
    Integer id = PR_SEEN.get(v);
    if (id != null) return Integer.toString(id);
    PR_SEEN.put(v, PR_SEEN.size());
    return (PR_SEEN.size() - 1) + "=" + seq;
}

<V extends BaseVertex, E extends BaseEdge> String prGraphText(BaseGraph<V, E> g) {
    StringBuilder sb = new StringBuilder();
    sb.append("V").append(g.vertexSet().size()).append(':');
    sb.append(g.vertexSet().stream().map(v -> prVid(v, v.getSequenceString())).collect(java.util.stream.Collectors.joining(",")));
    sb.append(" E").append(g.edgeSet().size()).append(':');
    sb.append(g.edgeSet().stream().map(e -> PR_SEEN.get(g.getEdgeSource(e)) + ">" + PR_SEEN.get(g.getEdgeTarget(e)) + ":" + e.getMultiplicity()
            + ":" + e.getPruningMultiplicity() + (e.isRef() ? "r" : "")).collect(java.util.stream.Collectors.joining(",")));
    return sb.toString();
}

String prRun(PrCase c) throws Exception {
    StringBuilder out = new StringBuilder("k" + c.k + " q" + c.minBq);
    for (int li = 0; li < PR_LODS.length; li++) {
        PR_SEEN.clear();
        ReadThreadingGraph g = PR_RTG_CTOR.newInstance(c.k, false, (byte) c.minBq, 1, -1);
        g.setThreadingStartOnlyAtExistingVertex(false);
        g.addSequence("ref", c.ref, 1, true);
        for (PrRead r : c.reads) {
            GATKRead read = ArtificialReadUtils.createArtificialRead(r.bases, r.quals, r.bases.length + "M");
            read.setReadGroup(r.rg);
            PR_ADD_READ.invoke(g, read, PR_HEADER);
        }
        g.buildGraphIfNecessary();
        String built = prGraphText(g);
        if (li == 0) out.append(" | B ").append(built);
        String after;
        try {
            new AdaptiveChainPruner<MultiDeBruijnVertex, MultiSampleEdge>(0.001, PR_LODS[li], 9.210340371976184, 100).pruneLowWeightChains(g);
            after = prGraphText(g);
        } catch (RuntimeException e) { after = "EXC " + e.getMessage(); }
        out.append(" | P").append(li).append(' ').append(after);
    }
    return out.toString();
}

byte[] PR_ACGT = "ACGT".getBytes();
byte[] prRandomBases(FlowGen g, int n) { byte[] b = new byte[n]; for (int i = 0; i < n; i++) b[i] = PR_ACGT[g.nextInt(4)]; return b; }
byte[] prCat(byte[] a, byte[] b) { byte[] r = Arrays.copyOf(a, a.length + b.length); System.arraycopy(b, 0, r, a.length, b.length); return r; }

// The random cases (twin: flow_pruner.rs gen_case): kmer 10 or 25, a reference with periodic
// repeats one time in three, up to 3 alternative haplotypes (SNPs, insertions, deletions, extra
// heads and tails), reads with Ns, substitutions and qualities 0-4 among 10-19 and 30-39.
PrCase prGenCase(FlowGen g) {
    PrCase c = new PrCase();
    c.k = g.nextInt(2) == 0 ? 10 : 25;
    c.minBq = g.nextInt(4) == 0 ? 10 : 0;
    int refLen = c.k + 40 + g.nextInt(160);
    byte[] ref = new byte[refLen];
    int period = g.nextInt(3) == 0 ? 1 + g.nextInt(6) : 0;
    for (int i = 0; i < refLen; i++) {
        if (period > 0 && i >= period && g.nextInt(10) < 7) ref[i] = ref[i - period];
        else ref[i] = PR_ACGT[g.nextInt(4)];
    }
    c.ref = ref;
    List<byte[]> haps = new ArrayList<>();
    haps.add(ref);
    int nAlt = g.nextInt(4);
    for (int a = 0; a < nAlt; a++) {
        byte[] h = ref.clone();
        int nMut = 1 + g.nextInt(3);
        for (int m = 0; m < nMut; m++) {
            int pos = g.nextInt(h.length);
            int type = g.nextInt(3);
            if (type == 0) {
                h[pos] = PR_ACGT[g.nextInt(4)];
            } else if (type == 1) {
                byte[] ins = prRandomBases(g, 1 + g.nextInt(8));
                h = prCat(prCat(Arrays.copyOfRange(h, 0, pos), ins), Arrays.copyOfRange(h, pos, h.length));
            } else {
                int end = Math.min(h.length - 1, pos + 1 + g.nextInt(8));
                if (end > pos) h = prCat(Arrays.copyOfRange(h, 0, pos), Arrays.copyOfRange(h, end, h.length));
            }
        }
        if (g.nextInt(3) == 0) h = prCat(prRandomBases(g, 1 + g.nextInt(12)), h);
        if (g.nextInt(3) == 0) h = prCat(h, prRandomBases(g, 1 + g.nextInt(12)));
        haps.add(h);
    }
    int nReads = 5 + g.nextInt(80);
    for (int r = 0; r < nReads; r++) {
        byte[] h = g.nextInt(3) == 0 ? ref : haps.get(g.nextInt(haps.size()));
        int len = Math.min(20 + g.nextInt(80), h.length);
        int start = g.nextInt(h.length - len + 1);
        byte[] bases = Arrays.copyOfRange(h, start, start + len);
        byte[] quals = new byte[len];
        for (int i = 0; i < len; i++) {
            int x = g.nextInt(100);
            if (x == 0) bases[i] = 'N';
            else if (x < 4) bases[i] = PR_ACGT[g.nextInt(4)];
            int q = g.nextInt(40);
            quals[i] = (byte) (q < 3 ? g.nextInt(5) : (q < 6 ? 10 + g.nextInt(10) : 30 + g.nextInt(10)));
        }
        String rg = g.nextInt(5) == 0 ? "rg2" : "rg1";
        int copies = g.nextInt(4) == 0 ? 2 : 1;
        for (int i = 0; i < copies; i++) c.reads.add(new PrRead(bases, quals, rg));
    }
    return c;
}

// Hand cases: a reference, haplotypes and read tilings (written out, so the Rust side needs no
// generator for them).
class PrHand {
    String name; int k; int minBq; byte[] ref; List<byte[]> haps = new ArrayList<>(); List<int[]> tiles = new ArrayList<>();
    PrHand(String n, int kk, int q, byte[] r) { name = n; k = kk; minBq = q; ref = r; }
    PrHand hap(byte[] h) { haps.add(h); return this; }
    // {hap, len, step, offset, copies, qual}
    PrHand tile(int hap, int len, int step, int offset, int copies, int qual) { tiles.add(new int[] {hap, len, step, offset, copies, qual}); return this; }
}

PrCase prHandCase(PrHand h) {
    PrCase c = new PrCase();
    c.k = h.k; c.minBq = h.minBq; c.ref = h.ref;
    for (int[] t : h.tiles) {
        byte[] s = t[0] == 0 ? h.ref : h.haps.get(t[0] - 1);
        for (int start = t[3]; start + t[1] <= s.length; start += t[2]) {
            byte[] q = new byte[t[1]];
            Arrays.fill(q, (byte) t[5]);
            for (int i = 0; i < t[4]; i++) c.reads.add(new PrRead(Arrays.copyOfRange(s, start, start + t[1]), q, "rg1"));
        }
    }
    return c;
}

// The k-mers of s, each once, none in `seen` (which receives them); false otherwise.
boolean prUniqueKmers(byte[] s, int k, Set<String> seen) {
    for (int i = 0; i + k <= s.length; i++) if (!seen.add(new String(s, i, k))) return false;
    return true;
}

// A random sequence of n bases whose k-mers are unique and absent from `seen` (which receives them).
byte[] prUnique(FlowGen g, int n, int k, Set<String> seen) {
    while (true) {
        byte[] s = prRandomBases(g, n);
        Set<String> trial = new HashSet<>(seen);
        if (prUniqueKmers(s, k, trial)) { seen.clear(); seen.addAll(trial); return s; }
    }
}

byte[] prWithBase(byte[] s, int pos, char b) { byte[] r = s.clone(); r[pos] = (byte) b; return r; }
char prOther(byte b, int n) { String o = "ACGT".replace(Character.toString((char) b), ""); return o.charAt(n); }

List<PrHand> prHands() {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0x9A0E);
    var hands = new ArrayList<PrHand>();
    for (int k : new int[] {10, 25}) {
        // clean: error-free reads, a balanced SNP (the first pass finds no error chain: rate 0)
        Set<String> seen = new HashSet<>();
        byte[] ref = prUnique(g, 160, k, seen);
        byte[] alt = prWithBase(ref, 80, prOther(ref[80], 0));
        hands.add(new PrHand("clean.k" + k, k, 0, ref).hap(alt).tile(0, 60, 2, 0, 1, 30).tile(1, 60, 2, 1, 1, 30));
    }
    {
        // rare alleles: a well-supported SNP, a weak one and a single-read one
        Set<String> seen = new HashSet<>();
        byte[] ref = prUnique(g, 220, 10, seen);
        byte[] a1 = prWithBase(ref, 60, prOther(ref[60], 0));
        byte[] a2 = prWithBase(ref, 120, prOther(ref[120], 1));
        byte[] a3 = prWithBase(ref, 170, prOther(ref[170], 2));
        hands.add(new PrHand("rare", 10, 0, ref).hap(a1).hap(a2).hap(a3)
                .tile(0, 50, 1, 0, 1, 30).tile(1, 50, 3, 0, 1, 30).tile(2, 50, 13, 5, 1, 30).tile(3, 50, 200, 140, 1, 20));
    }
    {
        // ref-edge chains: the reference barely covered, the alternative everywhere; a reference
        // stretch no read covers
        Set<String> seen = new HashSet<>();
        byte[] ref = prUnique(g, 200, 10, seen);
        byte[] alt = prWithBase(ref, 100, prOther(ref[100], 2));
        hands.add(new PrHand("ref_edges", 10, 0, ref).hap(alt).tile(0, 50, 37, 0, 1, 30).tile(1, 60, 1, 0, 1, 30).tile(1, 40, 2, 120, 1, 30));
        byte[] ins = prCat(prCat(Arrays.copyOfRange(ref, 0, 90), "TTGACCA".getBytes()), Arrays.copyOfRange(ref, 90, ref.length));
        byte[] del = prCat(Arrays.copyOfRange(ref, 0, 140), Arrays.copyOfRange(ref, 146, ref.length));
        hands.add(new PrHand("ref_edges.indels", 10, 0, ref).hap(ins).hap(del).tile(0, 45, 50, 3, 1, 30).tile(1, 55, 2, 0, 1, 30).tile(2, 50, 2, 1, 1, 25));
    }
    {
        // more than 100 variant forks, no ties: a SNP every 40 bases (k = 25), unique k-mers
        int n = 135;
        while (true) {
            Set<String> seen = new HashSet<>();
            byte[] ref = prUnique(g, 60 + 40 * n, 25, seen);
            byte[] alt = ref.clone();
            for (int i = 0; i < n; i++) { int p = 30 + 40 * i; alt[p] = (byte) prOther(ref[p], i % 3); }
            Set<String> altSeen = new HashSet<>(seen);
            boolean ok = true;
            for (int i = 0; i + 25 <= alt.length && ok; i++) {
                String km = new String(alt, i, 25);
                if (!km.equals(new String(ref, i, 25)) && !altSeen.add(km)) ok = false;
            }
            if (!ok) continue;
            hands.add(new PrHand("over_100", 25, 0, ref).hap(alt).tile(0, 100, 3, 0, 1, 30).tile(1, 100, 4, 1, 1, 30));
            // the same graph with a lower alternative depth (other log odds, the same cut-off)
            hands.add(new PrHand("over_100.thin", 25, 0, ref).hap(alt).tile(0, 100, 2, 0, 1, 30).tile(1, 100, 9, 4, 1, 30));
            break;
        }
    }
    {
        // seeding: an island (no k-mer shared with the reference) with a 2-way fork (each fork
        // vertex has exactly 2 seedable entries: not seeded), and with a 3-way fork (seeded)
        Set<String> seen = new HashSet<>();
        byte[] ref = prUnique(g, 160, 10, seen);
        byte[] island = prUnique(g, 120, 10, seen);
        byte[] ia = prWithBase(island, 60, prOther(island[60], 0));
        byte[] ib = prWithBase(island, 60, prOther(island[60], 1));
        hands.add(new PrHand("seed_two", 10, 0, ref).hap(island).hap(ia)
                .tile(0, 50, 1, 0, 1, 30).tile(1, 40, 2, 0, 1, 30).tile(2, 40, 2, 1, 1, 30));
        hands.add(new PrHand("seed_three", 10, 0, ref).hap(island).hap(ia).hap(ib)
                .tile(0, 50, 1, 0, 1, 30).tile(1, 40, 2, 0, 1, 30).tile(2, 40, 2, 1, 1, 30).tile(3, 40, 3, 0, 1, 30));
    }
    {
        // the reference alone, and an empty-read edge (no read reaches the graph)
        Set<String> seen = new HashSet<>();
        byte[] ref = prUnique(g, 80, 10, seen);
        hands.add(new PrHand("ref_only", 10, 0, ref));
        hands.add(new PrHand("ref_only.q10", 10, 10, ref).tile(0, 30, 5, 0, 1, 5));
    }
    return hands;
}

long prFnv(String s) {
    long h = 0xcbf29ce484222325L;
    for (byte b : s.getBytes()) { h ^= (b & 0xffL); h *= 0x100000001b3L; }
    return h;
}

void writePruner() throws Exception {
    var out = new ArrayList<String>();
    for (PrHand h : prHands()) {
        out.add("hand\t" + h.name + "\t" + h.k + "\t" + h.minBq + "\t" + new String(h.ref));
        for (int i = 0; i < h.haps.size(); i++) out.add("hap\t" + h.name + "\t" + (i + 1) + "\t" + new String(h.haps.get(i)));
        for (int[] t : h.tiles) out.add("tile\t" + h.name + "\t" + t[0] + "\t" + t[1] + "\t" + t[2] + "\t" + t[3] + "\t" + t[4] + "\t" + t[5]);
        String text = prRun(prHandCase(h));
        if (text.length() <= PR_LONG) out.add("out\t" + h.name + "\t" + text);
        else out.add("outd\t" + h.name + "\t" + String.format("%016x", prFnv(text)) + "\t" + text.replaceAll("(V[0-9]+):[^ ]* (E[0-9]+):[^ ]*", "$1 $2"));
    }
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0xAC9E);
    long total = 0xcbf29ce484222325L;
    for (int i = 0; i < PR_CASES; i++) {
        String s = prRun(prGenCase(g));
        if (i < PR_EXPLICIT) out.add("rand\t" + i + "\t" + s);
        long one = 0xcbf29ce484222325L;
        for (byte b : s.getBytes()) { one ^= (b & 0xffL); one *= 0x100000001b3L; total ^= (b & 0xffL); total *= 0x100000001b3L; }
        total ^= '\n'; total *= 0x100000001b3L;
        out.add("digest\t" + i + "\t" + String.format("%016x", one));
    }
    out.add("total\t" + PR_CASES + "\t" + String.format("%016x", total));
    Files.write(Paths.get(OUT_DIR + "flow_pruner.tsv"), out);
    System.out.println("flow_pruner.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// reads: the flow keys, FlowBasedRead (the tp path) and FlowBasedHaplotype (plan 3c-1b Task 1)
// ---------------------------------------------------------------------------------------------
// Every read is a SAM text line parsed by FLOW_PARSER against FLOW_HEADER (read group rg1, FO
// TGCA), then new FlowBasedRead(record, "TGCA", mc, new FlowBasedArgumentCollection()) (the
// defaults: fill 0.001, boundary flows spread, no matrix mods), once per mc in RD_MCS (tp_big
// also at mc 0, -1 and -2).
//
// -> crates/rgatk-hc/tests/data/flow_reads.tsv (Rust side: crates/rgatk-hc/tests/flow_read.rs):
//   header\t<SAM header line>
//   read\t<case>\t<SAM line>                       a read case
//   new\t<case>\t<mc>\t<state|ERR>                 after the constructor
//   align\t<case>\t<mc>\t<state>|<probs>           after applyAlignment()
//   clip\t<case>\t<mc>\t<l>\t<r>\t<state|ERR>      a fresh read, applyAlignment(), then
//                                                  applyBaseClipping(l, r, true), for 6 (l, r)
//   key\t<bases>\t<key|ERR>\t<flow2base|ERR|->     FlowBasedKeyCodec.baseArrayToKey(bases, "TGCA"),
//                                                  then getKeyToBase of that key (- if no key)
//   hap\t<name>\t<bases>\t<start>\t<cigar>\t<key>|<flowOrder>|<start>|<end>
//                                                  new FlowBasedHaplotype(h, "TGCA"), h at 1:<start>
//   hclip\t<name>\t<c>\t<l0>,<l1>\t<r0>,<r1>       its findLeftClipping(c), findRightClipping(c)
// <state> = key|flow2base|flowOrder|valid|baseClipped|trimmedStart|trimmedEnd|length|matrix,
// matrix = rows 0..mc ';'-joined, each row's cells (flows in order) as raw bits hex, ','-joined,
// a run of n > 1 equal cells written once as <hex>*<n>;
// <probs> = per flow (';'-joined) getProb(flow, h) for h = 0..mc+1, written as a row is.
// ERR <class>: <message> marks a call that throws.
import org.broadinstitute.hellbender.tools.FlowBasedArgumentCollection;
import org.broadinstitute.hellbender.utils.read.FlowBasedRead;
import org.broadinstitute.hellbender.utils.read.FlowBasedKeyCodec;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.haplotype.FlowBasedHaplotype;

java.lang.reflect.Field RD_MATRIX, RD_F2B;
{
    RD_MATRIX = FlowBasedRead.class.getDeclaredField("flowMatrix"); RD_MATRIX.setAccessible(true);
    RD_F2B = FlowBasedRead.class.getDeclaredField("flow2base"); RD_F2B.setAccessible(true);
}
int[] RD_MCS = {12, 20};

String rdInts(int[] a) { StringBuilder sb = new StringBuilder(); for (int i = 0; i < a.length; i++) { if (i > 0) sb.append(','); sb.append(a[i]); } return sb.toString(); }
String rdErr(Throwable e) { return "ERR " + e.getClass().getName() + ": " + e.getMessage(); }

// Doubles as raw-bits hex, ','-joined, a run of n > 1 equal values written once as <hex>*<n>.
String rdRun(double[] v) {
    StringBuilder sb = new StringBuilder();
    for (int i = 0; i < v.length; ) {
        int j = i;
        while (j < v.length && Double.doubleToRawLongBits(v[j]) == Double.doubleToRawLongBits(v[i])) j++;
        if (i > 0) sb.append(',');
        sb.append(hex(v[i]));
        if (j - i > 1) sb.append('*').append(j - i);
        i = j;
    }
    return sb.toString();
}

String rdState(FlowBasedRead r) throws Exception {
    double[][] m = (double[][]) RD_MATRIX.get(r);
    StringBuilder sb = new StringBuilder();
    sb.append(rdInts(r.getKey())).append('|').append(rdInts((int[]) RD_F2B.get(r))).append('|')
      .append(new String(r.getFlowOrderArray())).append('|').append(r.isValid()).append('|').append(r.isBaseClipped()).append('|')
      .append(r.getTrimmedStart()).append('|').append(r.getTrimmedEnd()).append('|').append(r.getLength()).append('|');
    for (int i = 0; i < m.length; i++) {
        if (i > 0) sb.append(';');
        sb.append(rdRun(m[i]));
    }
    return sb.toString();
}

String rdProbs(FlowBasedRead r) {
    StringBuilder sb = new StringBuilder();
    for (int f = 0; f < r.getKeyLength(); f++) {
        if (f > 0) sb.append(';');
        double[] p = new double[r.getMaxHmer() + 2];
        for (int h = 0; h <= r.getMaxHmer() + 1; h++) p[h] = r.getProb(f, h);
        sb.append(rdRun(p));
    }
    return sb.toString();
}

// Bases in homopolymer runs (mostly 1-2, sometimes up to 6), the first base `first` if given.
String rdBases(FlowGen g, int n, char first) {
    StringBuilder sb = new StringBuilder();
    char prev = 0;
    while (sb.length() < n) {
        char b;
        if (sb.length() == 0 && first != 0) b = first;
        else do { b = "ACGT".charAt(g.nextInt(4)); } while (b == prev);
        int run = g.nextInt(10) < 7 ? 1 + g.nextInt(2) : 1 + g.nextInt(6);
        for (int i = 0; i < run && sb.length() < n; i++) sb.append(b);
        prev = b;
    }
    return sb.toString();
}

// tp values: density% of the bases get one of vals, the rest 0.
int[] rdTp(FlowGen g, int n, int density, int[] vals) {
    int[] t = new int[n];
    for (int i = 0; i < n; i++) t[i] = g.nextInt(100) < density ? vals[g.nextInt(vals.length)] : 0;
    return t;
}

// Qualities: "hi" 20..40; "q0" a quarter 0..2, the rest 20..40.
int[] rdQuals(FlowGen g, int n, String kind) {
    int[] q = new int[n];
    for (int i = 0; i < n; i++) q[i] = kind.equals("q0") && g.nextInt(4) == 0 ? g.nextInt(3) : 20 + g.nextInt(21);
    return q;
}

String rdBc(String tag, int[] v) { return tag + ":B:c," + rdInts(v); }

// A SAM line of read group rg1: RNAME 1 unless the flag has 0x4 (then RNAME *, POS 0, CIGAR *).
String rdLine(String name, int flag, int pos, String cigar, String bases, int[] quals, String... tags) {
    boolean unmapped = (flag & 4) != 0;
    var f = new ArrayList<String>(List.of(name, Integer.toString(flag), unmapped ? "*" : "1", Integer.toString(unmapped ? 0 : pos),
            "60", unmapped ? "*" : cigar, "*", "0", "0", bases));
    if (quals == null) f.add("*");
    else { StringBuilder q = new StringBuilder(); for (int x : quals) q.append((char) (x + 33)); f.add(q.toString()); }
    f.addAll(Arrays.asList(tags));
    f.add("RG:Z:rg1");
    return String.join("\t", f);
}

String[][] rdCases() {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0x7EAD);
    var cs = new ArrayList<String[]>();
    int[] pm12 = {-2, -1, 1, 2};
    int[] pm1 = {-1, 1};
    java.util.function.BiConsumer<String, String> add = (n, l) -> cs.add(new String[] {n, l});
    // forward and reverse
    { String b = rdBases(g, 60, 'T'); add.accept("fwd", rdLine("fwd", 0, 1000, "60M", b, rdQuals(g, 60, "hi"), rdBc("tp", rdTp(g, 60, 30, pm12)))); }
    { String b = rdBases(g, 60, 'T'); add.accept("rev", rdLine("rev", 16, 1000, "60M", b, rdQuals(g, 60, "hi"), rdBc("tp", rdTp(g, 60, 30, pm12)))); }
    { String b = rdBases(g, 45, 'C'); add.accept("rev_c", rdLine("rev_c", 16, 2000, "45M", b, rdQuals(g, 45, "q0"), rdBc("tp", rdTp(g, 45, 40, pm12)), "t0:Z:" + "5".repeat(45))); }
    // q≈0 bases with dense tp: cells summed above 1
    { String b = rdBases(g, 40, 'T'); add.accept("q0_sum", rdLine("q0_sum", 0, 1100, "40M", b, rdQuals(g, 40, "q0"), rdBc("tp", rdTp(g, 40, 80, pm1)))); }
    { int[] q = new int[30]; String b = "TTTTTGGGGGCCCCCAAAAATTTTTGGGGG";
      add.accept("q0_all", rdLine("q0_all", 0, 1150, "30M", b, q, rdBc("tp", rdTp(g, 30, 90, pm12)))); }
    // hard clips: left, right, both, none (the soft-clipped one has none)
    { String b = rdBases(g, 50, 'T'); add.accept("hclip_left", rdLine("hclip_left", 0, 1200, "5H50M", b, rdQuals(g, 50, "hi"), rdBc("tp", rdTp(g, 50, 30, pm12)))); }
    { String b = rdBases(g, 50, 'G'); add.accept("hclip_right", rdLine("hclip_right", 16, 1200, "50M4H", b, rdQuals(g, 50, "hi"), rdBc("tp", rdTp(g, 50, 30, pm12)))); }
    { String b = rdBases(g, 45, 'T'); add.accept("hclip_both", rdLine("hclip_both", 0, 1200, "3H45M2H", b, rdQuals(g, 45, "q0"), rdBc("tp", rdTp(g, 45, 30, pm12)))); }
    { String b = rdBases(g, 47, 'A'); add.accept("sclip", rdLine("sclip", 0, 1300, "4S40M3S", b, rdQuals(g, 47, "hi"), rdBc("tp", rdTp(g, 47, 30, pm12)))); }
    { String b = rdBases(g, 44, 'T'); add.accept("hs_clip", rdLine("hs_clip", 16, 1300, "2H3S36M5S1H", b, rdQuals(g, 44, "hi"), rdBc("tp", rdTp(g, 44, 30, pm12)))); }
    // a leading zero flow (non-T first base)
    { String b = rdBases(g, 35, 'G'); add.accept("lead_g", rdLine("lead_g", 0, 1400, "35M", b, rdQuals(g, 35, "hi"), rdBc("tp", rdTp(g, 35, 30, pm12)))); }
    { String b = rdBases(g, 35, 'A'); add.accept("lead_a", rdLine("lead_a", 16, 1400, "35M", b, rdQuals(g, 35, "hi"), rdBc("tp", rdTp(g, 35, 30, pm12)))); }
    // N bases (joining runs, at the start, in a row)
    { StringBuilder b = new StringBuilder(rdBases(g, 40, 'T')); b.setCharAt(5, 'N'); b.setCharAt(6, 'N'); b.setCharAt(20, 'N'); b.setCharAt(39, 'N');
      add.accept("n_bases", rdLine("n_bases", 0, 1500, "40M", b.toString(), rdQuals(g, 40, "hi"), rdBc("tp", rdTp(g, 40, 30, pm12)))); }
    { String b = "N" + rdBases(g, 29, 'C'); add.accept("n_first", rdLine("n_first", 0, 1500, "30M", b, rdQuals(g, 30, "hi"), rdBc("tp", rdTp(g, 30, 30, pm12)))); }
    { String b = "NNNNNNNNNNNN" + rdBases(g, 18, 'A'); add.accept("n_run", rdLine("n_run", 0, 1500, "30M", b, rdQuals(g, 30, "hi"), rdBc("tp", rdTp(g, 30, 30, pm12)))); }
    // 130-base homopolymers
    { add.accept("poly_a130", rdLine("poly_a130", 0, 1600, "130M", "A".repeat(130), rdQuals(g, 130, "hi"), rdBc("tp", rdTp(g, 130, 20, pm1)))); }
    { add.accept("poly_t130", rdLine("poly_t130", 16, 1600, "130M", "T".repeat(130), rdQuals(g, 130, "q0"), rdBc("tp", rdTp(g, 130, 30, pm12)))); }
    { String b = "TT" + "G".repeat(125) + "CAA"; add.accept("poly_g125", rdLine("poly_g125", 0, 1600, "130M", b, rdQuals(g, 130, "hi"), rdBc("tp", rdTp(g, 130, 10, pm12)))); }
    // short reads: a 12-base one (clips below 10 bases invalidate it) and a 10-base one
    { String b = rdBases(g, 12, 'T'); add.accept("short12", rdLine("short12", 0, 1700, "12M", b, rdQuals(g, 12, "hi"), rdBc("tp", rdTp(g, 12, 30, pm12)))); }
    { String b = rdBases(g, 10, 'G'); add.accept("short10", rdLine("short10", 0, 1700, "10M", b, rdQuals(g, 10, "hi"), rdBc("tp", rdTp(g, 10, 30, pm12)))); }
    // large tp values (clamped to 0 and mc), tp as H, all-zero tp, no t0, indels, unmapped
    { String b = rdBases(g, 40, 'T'); add.accept("tp_big", rdLine("tp_big", 0, 1800, "40M", b, rdQuals(g, 40, "q0"), rdBc("tp", rdTp(g, 40, 50, new int[] {5, -5, 9, -9, 30, 127, -128})))); }
    { String b = rdBases(g, 30, 'T'); int[] t = rdTp(g, 30, 40, pm12); StringBuilder h = new StringBuilder("tp:H:");
      for (int x : t) h.append(String.format("%02X", x & 0xff));
      add.accept("tp_hex", rdLine("tp_hex", 0, 1800, "30M", b, rdQuals(g, 30, "hi"), h.toString())); }
    { String b = rdBases(g, 30, 'T'); add.accept("tp_zero", rdLine("tp_zero", 0, 1800, "30M", b, rdQuals(g, 30, "hi"), rdBc("tp", new int[30]))); }
    { String b = rdBases(g, 50, 'T'); add.accept("indels", rdLine("indels", 0, 1900, "20M2D10M3I15M2N2M", b, rdQuals(g, 50, "hi"), rdBc("tp", rdTp(g, 50, 30, pm12)), "t0:Z:" + "+".repeat(50))); }
    { String b = rdBases(g, 30, 'T'); add.accept("unmapped", rdLine("unmapped", 4, 0, "*", b, rdQuals(g, 30, "hi"), rdBc("tp", rdTp(g, 30, 30, pm12)))); }
    { String b = rdBases(g, 30, 'A'); add.accept("paired", rdLine("paired", 99, 2100, "30M", b, rdQuals(g, 30, "q0"), rdBc("tp", rdTp(g, 30, 30, pm12)), "t0:Z:")); }
    // a few random reads
    for (int i = 0; i < 6; i++) {
        int n = 20 + g.nextInt(100);
        String b = rdBases(g, n, (char) 0);
        int flag = g.nextInt(2) == 0 ? 0 : 16;
        String cig = g.nextInt(2) == 0 ? n + "M" : (g.nextInt(3) + 1) + "H" + n + "M" + (g.nextInt(3) + 1) + "H";
        add.accept("rand" + i, rdLine("rand" + i, flag, 3000 + 100 * i, cig, b, rdQuals(g, n, i % 2 == 0 ? "hi" : "q0"), rdBc("tp", rdTp(g, n, 35, pm12))));
    }
    // errors
    { String b = rdBases(g, 20, 'T'); int[] q = rdQuals(g, 20, "hi"); int[] t = rdTp(g, 20, 30, pm12);
      add.accept("err_no_tp", rdLine("err_no_tp", 0, 4000, "20M", b, q));
      add.accept("err_no_tp_pair1", rdLine("err_no_tp_pair1", 67, 4000, "5H15M", b.substring(0, 15), Arrays.copyOf(q, 15)));
      add.accept("err_no_tp_pair2", rdLine("err_no_tp_pair2", 131, 4000, "20M", b, q));
      add.accept("err_no_tp_unmapped", rdLine("err_no_tp_unmapped", 4, 0, "*", b, q));
      add.accept("err_tp_unsigned", rdLine("err_tp_unsigned", 0, 4000, "20M", b, q, "tp:B:C," + rdInts(new int[20])));
      add.accept("err_tp_short_type", rdLine("err_tp_short_type", 0, 4000, "20M", b, q, "tp:B:s," + rdInts(t)));
      add.accept("err_tp_int_type", rdLine("err_tp_int_type", 0, 4000, "20M", b, q, "tp:B:i," + rdInts(t)));
      add.accept("err_tp_string", rdLine("err_tp_string", 0, 4000, "20M", b, q, "tp:Z:abc"));
      add.accept("err_tp_scalar", rdLine("err_tp_scalar", 0, 4000, "20M", b, q, "tp:i:3"));
      add.accept("err_t0_int", rdLine("err_t0_int", 0, 4000, "20M", b, q, rdBc("tp", t), "t0:i:5"));
      add.accept("err_t0_char", rdLine("err_t0_char", 0, 4000, "20M", b, q, rdBc("tp", t), "t0:A:x"));
      add.accept("err_t0_array", rdLine("err_t0_array", 0, 4000, "20M", b, q, rdBc("tp", t), rdBc("t0", t)));
      add.accept("err_t0_space", rdLine("err_t0_space", 0, 4000, "20M", b, q, rdBc("tp", t), "t0:Z:AB CD"));
      add.accept("err_bad_base", rdLine("err_bad_base", 0, 4000, "20M", b.substring(0, 7) + "R" + b.substring(8), q, rdBc("tp", t)));
      add.accept("err_bad_base_and_type", rdLine("err_bad_base_and_type", 0, 4000, "20M", b.substring(0, 7) + "R" + b.substring(8), q, "tp:B:C," + rdInts(new int[20])));
      add.accept("err_no_seq", rdLine("err_no_seq", 0, 4000, "20M", "*", null, rdBc("tp", t)));
      add.accept("err_tp_short", rdLine("err_tp_short", 0, 4000, "20M", b, q, rdBc("tp", Arrays.copyOf(t, 15))));
      add.accept("err_no_qual", rdLine("err_no_qual", 0, 4000, "20M", b, null, rdBc("tp", t)));
      add.accept("no_qual_zero_tp", rdLine("no_qual_zero_tp", 0, 4000, "20M", b, null, rdBc("tp", new int[20])));
      add.accept("err_all_clipped", rdLine("err_all_clipped", 0, 4000, "4H20S", b, q, rdBc("tp", t)));
      add.accept("err_one_clip", rdLine("err_one_clip", 0, 4000, "20S", b, q, rdBc("tp", t)));
      add.accept("err_no_cigar", rdLine("err_no_cigar", 0, 4000, "*", b, q, rdBc("tp", t)));
    }
    return cs.toArray(new String[0][]);
}

FlowBasedRead rdRead(String line, int mc) {
    return new FlowBasedRead(FLOW_PARSER.parseLine(line), "TGCA", mc, new FlowBasedArgumentCollection());
}

void writeReads() throws Exception {
    var out = new ArrayList<String>();
    for (String h : FLOW_HEADER) out.add("header\t" + h);
    for (String[] c : rdCases()) {
        out.add("read\t" + c[0] + "\t" + c[1]);
        int[] mcs = c[0].equals("tp_big") ? new int[] {12, 20, 0, -1, -2} : RD_MCS;
        for (int mc : mcs) {
            FlowBasedRead r;
            try { r = rdRead(c[1], mc); }
            catch (RuntimeException e) { out.add("new\t" + c[0] + "\t" + mc + "\t" + rdErr(e)); continue; }
            out.add("new\t" + c[0] + "\t" + mc + "\t" + rdState(r));
            r.applyAlignment();
            out.add("align\t" + c[0] + "\t" + mc + "\t" + rdState(r) + "|" + rdProbs(r));
            int n = r.getLength();
            int[][] pairs = {{0, 0}, {1 + n / 7, 2 + n / 9}, {n / 3, Math.max(0, n - n / 3 - 10)}, {n / 3, Math.max(0, n - n / 3 - 9)}, {0, 1 + n / 5}, {3, 0}};
            for (int[] p : pairs) {
                String s;
                try {
                    FlowBasedRead x = rdRead(c[1], mc);
                    x.applyAlignment();
                    x.applyBaseClipping(p[0], p[1], true);
                    s = rdState(x);
                } catch (RuntimeException e) { s = rdErr(e); }
                out.add("clip\t" + c[0] + "\t" + mc + "\t" + p[0] + "\t" + p[1] + "\t" + s);
            }
        }
    }
    // keys of byte arrays
    String[] keyCases = {"", "T", "G", "A", "N", "NNNN", "NNNNNNNNN", "ACGT", "TGCA", "TTTTGGA", "GGAAT", "TNGA", "ANNT",
        "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC", "R", "TGCAR", "AAAAAAAAN", "acgt", "TTTt", "AC-GT", "TTGGXX"};
    for (String k : keyCases) {
        String key, f2b;
        int[] kk = null;
        try { kk = FlowBasedKeyCodec.baseArrayToKey(k.getBytes(), "TGCA"); key = rdInts(kk); } catch (RuntimeException e) { key = rdErr(e); }
        if (kk == null) f2b = "-";
        else try { f2b = rdInts(FlowBasedKeyCodec.getKeyToBase(kk)); } catch (RuntimeException e) { f2b = rdErr(e); }
        out.add("key\t" + k + "\t" + key + "\t" + f2b);
    }
    // haplotypes
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0x4A9E);
    var haps = new ArrayList<String[]>();
    haps.add(new String[] {"plain", rdBases(g, 50, 'T')});
    haps.add(new String[] {"lead_c", rdBases(g, 40, 'C')});
    haps.add(new String[] {"hmer20", rdBases(g, 15, 'T') + "A".repeat(20) + rdBases(g, 15, 'C')});
    haps.add(new String[] {"hmer260", "TG" + "C".repeat(260) + "AT"});
    haps.add(new String[] {"n_mid", rdBases(g, 20, 'G') + "NN" + rdBases(g, 20, 'T')});
    haps.add(new String[] {"one", "A"});
    for (int i = 0; i < 4; i++) haps.add(new String[] {"rand" + i, rdBases(g, 10 + g.nextInt(60), (char) 0)});
    for (String[] h : haps) {
        byte[] bases = h[1].getBytes();
        Haplotype hap = new Haplotype(bases, h[0].equals("plain"));
        int start = 500 + bases.length;
        hap.setGenomeLocation(new SimpleInterval("1", start, start + bases.length - 1));
        hap.setCigar(TextCigarCodec.decode(bases.length + "M"));
        FlowBasedHaplotype fh = new FlowBasedHaplotype(hap, "TGCA");
        out.add("hap\t" + h[0] + "\t" + h[1] + "\t" + start + "\t" + TextCigarCodec.encode(fh.getCigar()) + "\t"
            + rdInts(fh.getKey()) + "|" + new String(fh.getFlowOrderArray()) + "|" + fh.getStart() + "|" + fh.getEnd());
        for (int c = 0; c <= bases.length + 2; c++) {
            out.add("hclip\t" + h[0] + "\t" + c + "\t" + rdInts(fh.findLeftClipping(c)) + "\t" + rdInts(fh.findRightClipping(c)));
        }
    }
    Files.write(Paths.get(OUT_DIR + "flow_reads.tsv"), out);
    System.out.println("flow_reads.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// engine: FlowBasedAlignmentLikelihoodEngine (plan 3c-1b Task 2)
// ---------------------------------------------------------------------------------------------
// The engine of --flow-mode ADVANCED: new FlowBasedAlignmentLikelihoodEngine(fbargs, -4.5, 0.02,
// dynamic, 10.0), fbargs a FlowBasedAlignmentArgumentCollection with the mode's
// flowLikelihoodParallelThreads 2 and flowLikelihoodOptimizedComp true (the rest GATK's defaults).
//
// -> crates/rgatk-hc/tests/data/flow_likelihood.tsv (Rust side: crates/rgatk-hc/tests/flow_likelihood.rs):
//   Scores, over section "reads"' reads (rdCases, FLOW_HEADER, order TGCA) that GATK can build,
//   each with haplotypes on contig 1 around its alignment (the reference under it with 8 random
//   bases each side: as is, a SNP, a 2-base deletion 3 bases into the read, a 2-base insertion,
//   one more base in a homopolymer, a 260-base C insertion; and the inner one, 6 bases in at
//   each end):
//     shap\t<read>\t<hap>\t<bases>\t<start>\t<end>\t<cigar>
//     score\t<read>\t<mc>\t<trim>\t<hap>\t<bits|ERR>
//       new FlowBasedRead(rec, "TGCA", mc, fbargs), applyAlignment(), then
//       applyBaseClipping(max(0, trim.start - getStart()), max(0, getEnd() - trim.end), true) (a
//       row with hap "-" and ERR when that throws), then
//       haplotypeReadMatching(new FlowBasedHaplotype(hap, "TGCA"), read).
//   Disqualification thresholds of a read of <len> A bases with the qualities given ("-": none):
//     thr\t<len>\t<quals hex|->\t<static>\t<static capped>\t<dynamic>\t<dynamic on>\t<dynamic off>
//       log10MinTrueLikelihood(0.02, false), (0.02, true),
//       ReadLikelihoodCalculationEngine.calculateLog10DynamicReadQualThreshold(read, 10.0), and
//       what filterPoorlyModeledEvidence applies: daynamicLog10MinLiklihoodModel(10.0,
//       log10MinTrueLikelihood(0.02, false)) with dynamic disqualification, else
//       log10MinTrueLikelihood(0.02, true).
//   Regions, against ENG_HEADER:
//     eheader\t<SAM header line>
//     eregion\t<region>
//     ehap\t<region>\t<bases>\t<isRef>\t<start>\t<end>\t<cigar>   the haplotype list, in order
//     eread\t<region>\t<SAM line>                                  the reads, in order
//     ematrix\t<region>\t<dynamic>\t<kept|ERR ...>\t<filtered>\t<rows>
//       computeReadLikelihoods(haps, ENG_HDR, samples [S], {S: reads}, true) on a new engine and
//       freshly parsed reads: the kept read names (','-joined, in order), the filtered ones, and
//       per haplotype its likelihoods over the kept reads (raw bits ','-joined, rows ';'-joined).
// ERR <class>: <message> marks a call that throws.
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedAlignmentLikelihoodEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedAlignmentArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReadLikelihoodCalculationEngine;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;

String[] ENG_HEADER = {
    "@HD\tVN:1.6\tSO:coordinate",
    "@SQ\tSN:1\tLN:1000000",
    "@RG\tID:fe12\tSM:S\tPL:ULTIMA\tFO:TGCATGCA",
    "@RG\tID:fe20\tSM:S\tPL:ULTIMA\tFO:TGCA\tmc:20",
    "@RG\tID:feil\tSM:S\tPL:ILLUMINA\tFO:TGCA",
    "@RG\tID:feshort\tSM:S\tPL:ULTIMA\tFO:TGC",
};
SAMFileHeader ENG_HDR = new SAMTextHeaderCodec().decode(
        BufferedLineReader.fromString(String.join("\n", ENG_HEADER) + "\n"), null);
SAMLineParser ENG_PARSER = new SAMLineParser(new DefaultSAMRecordFactory(), ValidationStringency.SILENT, ENG_HDR, null, null);

FlowBasedAlignmentArgumentCollection engArgs() {
    var a = new FlowBasedAlignmentArgumentCollection();
    a.flowLikelihoodParallelThreads = 2;
    a.flowLikelihoodOptimizedComp = true;
    return a;
}

FlowBasedAlignmentLikelihoodEngine engEngine(boolean dynamic) {
    return new FlowBasedAlignmentLikelihoodEngine(engArgs(), -4.5, 0.02, dynamic, 10.0);
}

// A haplotype's bases, the reference position of each base (-1 inserted) and its CIGAR.
class EngHap { String bases; int[] refPos; String cigar; }

// The CIGAR of positions [from, to) of refPos: M, I for -1, D for a jump; with clipEnds the -1s
// before the first and after the last aligned base are S.
String engCigar(int[] rp, int from, int to, boolean clipEnds) {
    var ops = new ArrayList<Character>();
    var lens = new ArrayList<Integer>();
    int first = -1, last = -1;
    for (int i = from; i < to; i++) if (rp[i] >= 0) { if (first < 0) first = i; last = i; }
    int prev = -1;
    for (int i = from; i < to; i++) {
        char op;
        int n = 1;
        if (rp[i] < 0) op = clipEnds && (first < 0 || i < first || i > last) ? 'S' : 'I';
        else {
            if (prev >= 0 && rp[i] > prev + 1) {
                int k = ops.size() - 1;
                if (k >= 0 && ops.get(k) == 'D') lens.set(k, lens.get(k) + rp[i] - prev - 1);
                else { ops.add('D'); lens.add(rp[i] - prev - 1); }
            }
            op = 'M';
            prev = rp[i];
        }
        int k = ops.size() - 1;
        if (k >= 0 && ops.get(k) == op) lens.set(k, lens.get(k) + n);
        else { ops.add(op); lens.add(n); }
    }
    StringBuilder sb = new StringBuilder();
    for (int k = 0; k < ops.size(); k++) sb.append(lens.get(k)).append(ops.get(k));
    return sb.toString();
}

// ref (at refStart) with one event at offset pos: none, snp, del (len bases), ins (the bases ins).
EngHap engHap(String ref, int refStart, String kind, int pos, int len, String ins) {
    StringBuilder b = new StringBuilder();
    var rp = new ArrayList<Integer>();
    switch (kind) {
        case "none": case "snp":
            b.append(ref);
            for (int i = 0; i < ref.length(); i++) rp.add(refStart + i);
            if (kind.equals("snp")) b.setCharAt(pos, "ACGT".charAt(("ACGT".indexOf(ref.charAt(pos)) + 2 + 4) % 4));
            break;
        case "del":
            for (int i = 0; i < ref.length(); i++) if (i < pos || i >= pos + len) { b.append(ref.charAt(i)); rp.add(refStart + i); }
            break;
        case "ins":
            for (int i = 0; i < ref.length(); i++) {
                if (i == pos) for (int k = 0; k < ins.length(); k++) { b.append(ins.charAt(k)); rp.add(-1); }
                b.append(ref.charAt(i));
                rp.add(refStart + i);
            }
            break;
        default: throw new IllegalArgumentException(kind);
    }
    var h = new EngHap();
    h.bases = b.toString();
    h.refPos = rp.stream().mapToInt(Integer::intValue).toArray();
    h.cigar = engCigar(h.refPos, 0, h.refPos.length, false);
    return h;
}

Haplotype engHaplotype(String bases, boolean isRef, int start, int end, String cigar) {
    Haplotype h = new Haplotype(bases.getBytes(), isRef);
    h.setGenomeLocation(new SimpleInterval("1", start, end));
    h.setCigar(TextCigarCodec.decode(cigar));
    return h;
}

// The reference under a read's alignment: its aligned bases, a random base for each D/N base.
String engRefOf(SAMRecord rec, FlowGen g) {
    StringBuilder sb = new StringBuilder();
    byte[] b = rec.getReadBases();
    int p = 0;
    for (CigarElement e : rec.getCigar()) {
        CigarOperator op = e.getOperator();
        if (op == CigarOperator.H || op == CigarOperator.P) continue;
        if (op == CigarOperator.S || op == CigarOperator.I) { p += e.getLength(); continue; }
        if (op == CigarOperator.D || op == CigarOperator.N) { for (int i = 0; i < e.getLength(); i++) sb.append("ACGT".charAt(g.nextInt(4))); continue; }
        for (int i = 0; i < e.getLength(); i++) sb.append((char) b[p++]);
    }
    return sb.toString();
}

String engErr(Throwable e) { return "ERR " + e.getClass().getName() + ": " + e.getMessage(); }

void engScores(List<String> out) {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0xE5C0);
    var eng = engEngine(true);
    for (String[] c : rdCases()) {
        SAMRecord rec = FLOW_PARSER.parseLine(c[1]);
        if (rec.getReadUnmappedFlag()) continue;
        try { rdRead(c[1], 12); } catch (RuntimeException e) { continue; }
        String core = engRefOf(rec, g);
        int s = rec.getAlignmentStart(), e = rec.getAlignmentEnd();
        String ref = rdBases(g, 8, (char) 0) + core + rdBases(g, 8, (char) 0);
        int start = s - 8, end = e + 8, mid = 8 + core.length() / 2;
        var names = new ArrayList<String>();
        var haps = new ArrayList<Haplotype>();
        java.util.function.BiConsumer<String, EngHap> add = (n, h) -> {
            names.add(n);
            haps.add(engHaplotype(h.bases, n.equals("exact"), start, end, h.cigar));
        };
        add.accept("exact", engHap(ref, start, "none", 0, 0, null));
        add.accept("snp", engHap(ref, start, "snp", mid, 0, null));
        add.accept("del", engHap(ref, start, "del", 8 + 3, 2, null));
        add.accept("ins", engHap(ref, start, "ins", mid, 0, "GT"));
        add.accept("hmer", engHap(ref, start, "ins", mid, 0, String.valueOf(ref.charAt(mid))));
        add.accept("hmer260", engHap(ref, start, "ins", mid, 0, "C".repeat(260)));
        if (core.length() >= 24) {
            String inner = core.substring(6, core.length() - 6);
            EngHap h = engHap(inner, s + 6, "none", 0, 0, null);
            names.add("inner");
            haps.add(engHaplotype(h.bases, false, s + 6, e - 6, h.cigar));
        }
        for (int j = 0; j < haps.size(); j++) {
            Haplotype h = haps.get(j);
            out.add("shap\t" + c[0] + "\t" + names.get(j) + "\t" + new String(h.getBases()) + "\t" + h.getStart() + "\t"
                + h.getEnd() + "\t" + TextCigarCodec.encode(h.getCigar()));
        }
        var fhs = new ArrayList<FlowBasedHaplotype>();
        for (Haplotype h : haps) fhs.add(new FlowBasedHaplotype(h, "TGCA"));
        for (int mc : RD_MCS) {
            for (int t = 0; t < haps.size(); t++) {
                if (t != 0 && !names.get(t).equals("inner")) continue;
                Haplotype trim = haps.get(t);
                FlowBasedRead r = rdRead(c[1], mc);
                r.applyAlignment();
                try {
                    r.applyBaseClipping(Math.max(0, trim.getStart() - r.getStart()), Math.max(0, r.getEnd() - trim.getEnd()), true);
                } catch (RuntimeException x) {
                    out.add("score\t" + c[0] + "\t" + mc + "\t" + names.get(t) + "\t-\t" + engErr(x));
                    continue;
                }
                for (int j = 0; j < haps.size(); j++) {
                    String v;
                    try { v = hex(eng.haplotypeReadMatching(fhs.get(j), r)); } catch (RuntimeException x) { v = engErr(x); }
                    out.add("score\t" + c[0] + "\t" + mc + "\t" + names.get(t) + "\t" + names.get(j) + "\t" + v);
                }
            }
        }
    }
}

void engThresholds(List<String> out) {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0x7E51);
    var dynOn = ReadLikelihoodCalculationEngine.daynamicLog10MinLiklihoodModel(10.0, engEngine(true).log10MinTrueLikelihood(0.02, false));
    var eng = engEngine(false);
    var cases = new ArrayList<Object[]>();
    for (int n : new int[] {1, 2, 9, 10, 49, 50, 51, 99, 100, 101, 149, 150, 151, 250, 999, 1000, 1001, 2500}) {
        byte[] q = new byte[n];
        Arrays.fill(q, (byte) 30);
        cases.add(new Object[] {n, q});
    }
    for (int v : new int[] {0, 1, 2, 3, 39, 40, 41, 60, 93, 127, 128, 200, 254, 255}) {
        byte[] q = new byte[100];
        Arrays.fill(q, (byte) v);
        cases.add(new Object[] {100, q});
    }
    for (int k = 0; k < 12; k++) {
        int n = 20 + g.nextInt(280);
        byte[] q = new byte[n];
        for (int i = 0; i < n; i++) q[i] = (byte) (k % 3 == 0 ? g.nextInt(13) : k % 3 == 1 ? g.nextInt(61) : 15 + g.nextInt(26));
        cases.add(new Object[] {n, q});
    }
    cases.add(new Object[] {50, new byte[0]});
    for (Object[] c : cases) {
        int n = (Integer) c[0];
        byte[] q = (byte[]) c[1];
        byte[] bases = new byte[n];
        Arrays.fill(bases, (byte) 'A');
        SAMRecord rec = new SAMRecord(ENG_HDR);
        rec.setReadName("thr");
        rec.setReferenceIndex(0);
        rec.setAlignmentStart(10000);
        rec.setCigarString(n + "M");
        rec.setReadBases(bases);
        rec.setBaseQualities(q.length == 0 ? SAMRecord.NULL_QUALS : q);
        GATKRead read = new SAMRecordToGATKReadAdapter(rec);
        out.add("thr\t" + n + "\t" + (q.length == 0 ? "-" : hexBytes(q)) + "\t"
            + hex(eng.log10MinTrueLikelihood(0.02, false).applyAsDouble(read)) + "\t"
            + hex(eng.log10MinTrueLikelihood(0.02, true).applyAsDouble(read)) + "\t"
            + hex(ReadLikelihoodCalculationEngine.calculateLog10DynamicReadQualThreshold(read, 10.0)) + "\t"
            + hex(dynOn.applyAsDouble(read)) + "\t"
            + hex(eng.log10MinTrueLikelihood(0.02, true).applyAsDouble(read)));
    }
}

// A region: its haplotypes (all over the window [refStart, refStart + len(w) - 1], the first the
// reference) and their copies with 30 flanking bases each side, which the reads are cut from.
class EngRegion {
    String name;
    String rg;
    List<Haplotype> haps = new ArrayList<>();
    List<EngHap> ext = new ArrayList<>();
    List<String> reads = new ArrayList<>();
}

// events: {kind, pos, len, ins} per haplotype (offsets into w); fl/fr the flanks (null: random).
EngRegion engRegion(String name, String rg, int refStart, String w, String fl, String fr, String[][] events, FlowGen g) {
    var r = new EngRegion();
    r.name = name;
    r.rg = rg;
    if (fl == null) fl = rdBases(g, 30, (char) 0);
    if (fr == null) fr = rdBases(g, 30, (char) 0);
    String ext = fl + w + fr;
    for (String[] ev : events) {
        EngHap e = engHap(ext, refStart - 30, ev[0], Integer.parseInt(ev[1]) + 30, Integer.parseInt(ev[2]), ev[3]);
        r.ext.add(e);
        String bases = e.bases.substring(30, e.bases.length() - 30);
        r.haps.add(engHaplotype(bases, ev[0].equals("none"), refStart, refStart + w.length() - 1,
            engCigar(e.refPos, 30, e.refPos.length - 30, false)));
    }
    return r;
}

// A read of positions [o, o + len) of extended haplotype j: `subs` substitutions, the first `hard`
// bases hard clipped, the next `soft` and the last `softEnd` soft clipped; qualities hi (20-40),
// low (2-12) or mix; tp c (random -2..2 on 30% of the bases), C (unsigned, zeros) or null (none).
void engRead(EngRegion r, String name, int flag, int j, int o, int len, int subs, int hard, int soft, int softEnd,
             String quals, String tp, FlowGen g) {
    EngHap eh = r.ext.get(j);
    int from = o + hard, to = o + len;
    int[] rp = Arrays.copyOfRange(eh.refPos, from, to);
    for (int i = 0; i < soft && i < rp.length; i++) rp[i] = -1;
    for (int i = 0; i < softEnd && i < rp.length; i++) rp[rp.length - 1 - i] = -1;
    String cig = engCigar(rp, 0, rp.length, true);
    int start = -1;
    for (int x : rp) if (x >= 0) { start = x; break; }
    if (start < 0) throw new IllegalStateException("no aligned base: " + name);
    if (hard > 0) cig = hard + "H" + cig;
    StringBuilder b = new StringBuilder(eh.bases.substring(from, to));
    for (int i = 0; i < subs; i++) {
        int p = g.nextInt(b.length());
        b.setCharAt(p, "ACGT".charAt(("ACGT".indexOf(b.charAt(p)) + 1 + g.nextInt(3) + 4) % 4));
    }
    int n = to - from;
    StringBuilder q = new StringBuilder();
    for (int i = 0; i < n; i++) {
        int v = quals.equals("hi") ? 20 + g.nextInt(21) : quals.equals("low") ? 2 + g.nextInt(11)
            : g.nextInt(10) < 3 ? 2 + g.nextInt(7) : 20 + g.nextInt(21);
        q.append((char) (v + 33));
    }
    var f = new ArrayList<String>(List.of(name, Integer.toString(flag), "1", Integer.toString(start), "60", cig, "*", "0", "0",
        b.toString(), q.toString()));
    if ("c".equals(tp)) f.add(rdBc("tp", rdTp(g, n, 30, new int[] {-2, -1, 1, 2})));
    else if ("C".equals(tp)) f.add("tp:B:C," + rdInts(new int[n]));
    f.add("RG:Z:" + r.rg);
    r.reads.add(String.join("\t", f));
}

// `count` random reads of 30 to maxLen bases from random haplotypes (drawn again when inside an
// insertion).
void engRandomReads(EngRegion r, String prefix, int count, int maxLen, String quals, int maxSubs, FlowGen g) {
    for (int i = 0; i < count; i++) {
        int j, o, len;
        boolean aligned;
        do {
            j = g.nextInt(r.ext.size());
            int extLen = r.ext.get(j).bases.length();
            len = 30 + g.nextInt(Math.min(maxLen, extLen) - 29);
            o = g.nextInt(extLen - len + 1);
            aligned = false;
            for (int k = o; k < o + len; k++) if (r.ext.get(j).refPos[k] >= 0) aligned = true;
        } while (!aligned);
        engRead(r, prefix + i, g.nextInt(2) == 0 ? 0 : 16, j, o, len, g.nextInt(maxSubs + 1), 0, 0, 0, quals, "c", g);
    }
}

List<EngRegion> engRegions() {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0xE6E1);
    var rs = new ArrayList<EngRegion>();
    String[] none = {"none", "0", "0", null};
    {   // basic, mc 12: a SNP, a deletion, an insertion, one more base in a homopolymer
        String w = rdBases(g, 120, 'T');
        var r = engRegion("basic12", "fe12", 10001, w, null, null, new String[][] {
            none, {"snp", "40", "0", null}, {"del", "55", "2", null}, {"ins", "30", "0", "GT"},
            {"ins", "80", "0", String.valueOf(w.charAt(80))}}, g);
        engRandomReads(r, "b", 16, 110, "mix", 2, g);
        engRead(r, "noisy", 0, 0, 40, 90, 9, 0, 0, 0, "low", "c", g);
        engRead(r, "short", 16, 1, 24, 14, 0, 0, 0, 0, "hi", "c", g);     // 8 bases left after trimming: invalid
        engRead(r, "soft", 0, 2, 35, 80, 1, 0, 4, 3, "hi", "c", g);
        engRead(r, "hard", 16, 3, 32, 85, 0, 5, 0, 0, "hi", "c", g);
        engRead(r, "outside", 0, 0, 0, 30, 0, 0, 0, 0, "hi", "c", g);     // in the left flank only
        rs.add(r);
    }
    {   // a 25-base poly-A at mc 20: 24 and 26 bases, and a SNP
        String w = rdBases(g, 40, 'C') + "A".repeat(25) + rdBases(g, 45, 'G');
        var r = engRegion("hmer20", "fe20", 20001, w, null, null, new String[][] {
            none, {"del", "40", "1", null}, {"ins", "40", "0", "A"}, {"snp", "90", "0", null}}, g);
        engRandomReads(r, "a", 14, 120, "hi", 1, g);
        engRead(r, "polylow", 16, 1, 50, 70, 3, 0, 0, 0, "low", "c", g);
        rs.add(r);
    }
    {   // a 260-base C insertion and a 3-base deletion near the window start
        String w = rdBases(g, 100, 'A');
        var r = engRegion("hmer260", "fe12", 30001, w, null, null, new String[][] {
            none, {"ins", "50", "0", "C".repeat(260)}, {"del", "4", "3", null}}, g);
        engRandomReads(r, "c", 12, 110, "mix", 1, g);
        engRead(r, "delstart", 0, 2, 26, 60, 0, 0, 0, 0, "hi", "c", g);
        rs.add(r);
    }
    {   // low qualities and mismatches: the dynamic threshold differs from the static one
        String w = rdBases(g, 100, 'G');
        var r = engRegion("dynamic", "fe12", 40001, w, null, null, new String[][] {none, {"snp", "50", "0", null}}, g);
        engRandomReads(r, "lo", 8, 110, "low", 6, g);
        engRandomReads(r, "hi", 6, 110, "hi", 3, g);
        rs.add(r);
    }
    // The window ends in a 40-base poly-T (20 bases in, 20 out); mc 12.
    String wt = rdBases(g, 60, 'C') + "T".repeat(20);
    String frt = "T".repeat(20) + rdBases(g, 10, 'G');
    String[][] snpOnly = {none, {"snp", "30", "0", null}};
    {   // a read 18 bases past the window end: trimToHaplotype's "Weird read clip"
        var r = engRegion("weird_clip", "fe12", 50001, wt, null, frt, snpOnly, g);
        engRead(r, "w0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "w1", 0, 1, 50, 78, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "w2", 16, 0, 35, 40, 0, 0, 0, 0, "hi", "c", g);
        rs.add(r);
    }
    {   // the first read without tp: getReadGroupInfo's "read must be flow based"
        var r = engRegion("no_tp_first", "fe12", 60001, rdBases(g, 80, 'T'), null, null, snpOnly, g);
        engRead(r, "n0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", null, g);
        engRead(r, "n1", 0, 1, 35, 50, 0, 0, 0, 0, "hi", "c", g);
        rs.add(r);
    }
    {   // a trim error at read 1, no tp at read 4, unsigned tp at read 5: the constructor's error
        var r = engRegion("later_errors", "fe12", 70001, wt, null, frt, snpOnly, g);
        engRead(r, "l0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "l1", 0, 1, 50, 78, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "l2", 16, 0, 35, 40, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "l3", 0, 1, 31, 45, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "l4", 16, 0, 33, 45, 0, 0, 0, 0, "hi", null, g);
        engRead(r, "l5", 0, 0, 34, 45, 0, 0, 0, 0, "hi", "C", g);
        rs.add(r);
    }
    {   // a trim error at read 1 and unsigned tp at read 3
        var r = engRegion("trim_then_unsigned", "fe12", 80001, wt, null, frt, snpOnly, g);
        engRead(r, "u0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "u1", 0, 1, 50, 78, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "u2", 16, 0, 35, 40, 0, 0, 0, 0, "hi", "c", g);
        engRead(r, "u3", 0, 0, 34, 45, 0, 0, 0, 0, "hi", "C", g);
        rs.add(r);
    }
    {   // PL ILLUMINA: no flow order
        var r = engRegion("illumina", "feil", 90001, rdBases(g, 80, 'T'), null, null, snpOnly, g);
        engRead(r, "i0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", "c", g);
        rs.add(r);
    }
    {   // FO TGC: shorter than the cycle
        var r = engRegion("fo_short", "feshort", 100001, rdBases(g, 80, 'T'), null, null, snpOnly, g);
        engRead(r, "s0", 0, 0, 30, 50, 0, 0, 0, 0, "hi", "c", g);
        rs.add(r);
    }
    {   // no reads: the flow order of the first read group with one
        rs.add(engRegion("no_reads", "fe12", 110001, rdBases(g, 60, 'T'), null, null, snpOnly, g));
    }
    return rs;
}

void engMatrices(List<String> out) {
    for (String h : ENG_HEADER) out.add("eheader\t" + h);
    for (EngRegion r : engRegions()) {
        out.add("eregion\t" + r.name);
        for (Haplotype h : r.haps)
            out.add("ehap\t" + r.name + "\t" + new String(h.getBases()) + "\t" + h.isReference() + "\t" + h.getStart() + "\t"
                + h.getEnd() + "\t" + TextCigarCodec.encode(h.getCigar()));
        for (String l : r.reads) out.add("eread\t" + r.name + "\t" + l);
        for (boolean dynamic : new boolean[] {true, false}) {
            var reads = new ArrayList<GATKRead>();
            for (String l : r.reads) reads.add(new SAMRecordToGATKReadAdapter(ENG_PARSER.parseLine(l)));
            String row;
            try {
                AlleleLikelihoods<GATKRead, Haplotype> res = engEngine(dynamic).computeReadLikelihoods(
                    r.haps, ENG_HDR, new IndexedSampleList("S"), Map.of("S", reads), true);
                var kept = new ArrayList<String>();
                for (GATKRead x : res.sampleEvidence(0)) kept.add(x.getName());
                var filtered = new ArrayList<String>();
                for (GATKRead x : res.filteredSampleEvidence(0)) filtered.add(x.getName());
                LikelihoodMatrix<GATKRead, Haplotype> m = res.sampleMatrix(0);
                var rows = new ArrayList<String>();
                for (int a = 0; a < m.numberOfAlleles(); a++) {
                    var cells = new ArrayList<String>();
                    for (int e = 0; e < m.evidenceCount(); e++) cells.add(hex(m.get(a, e)));
                    rows.add(String.join(",", cells));
                }
                row = String.join(",", kept) + "\t" + String.join(",", filtered) + "\t" + String.join(";", rows);
            } catch (RuntimeException x) {
                row = engErr(x) + "\t\t";
            }
            out.add("ematrix\t" + r.name + "\t" + dynamic + "\t" + row);
        }
    }
}

void writeEngine() throws Exception {
    var out = new ArrayList<String>();
    engScores(out);
    engThresholds(out);
    engMatrices(out);
    Files.write(Paths.get(OUT_DIR + "flow_likelihood.tsv"), out);
    System.out.println("flow_likelihood.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// uncollapse: LongHomopolymerHaplotypeCollapsingEngine after the likelihoods (plan 3c-1b Task 3)
// ---------------------------------------------------------------------------------------------
// HaplotypeCallerEngine.possiblyUncollapseHaplotypesInReadLikelihoods on hand-built haplotype
// lists: new LongHomopolymerHaplotypeCollapsingEngine(t, false, fullRef, 1:<refStart>-<refEnd>,
// logger, false, the JAVA Smith-Waterman aligner, NEW_SW_PARAMETERS), then
// uncollapseHmersInHaplotypes(lk.alleles(), false, null), identicalBySequence, changeAlleles and
// marginalize, exactly as HCE does. The haplotypes are on contig 1 at <locStart>-<locEnd>; the
// reference haplotype has the CIGAR <len>M and offset locStart - refStart; each haplotype's score
// is set; the likelihood matrix (one sample, reads r0, r1, ...) is set cell by cell.
//
// -> crates/rgatk-hc/tests/data/flow_uncollapse.tsv (Rust side: crates/rgatk-hc/tests/flow_uncollapse.rs):
//   ucase\t<case>\t<t>\t<refStart>\t<locStart>\t<locEnd>\t<fullRef>
//   uhap\t<case>\t<i>\t<bases>\t<isRef>\t<score bits>                the input list, in order
//   uvals\t<case>\t<rows>          input likelihoods: per haplotype the reads' bits ','-joined,
//                                  rows ';'-joined
//   ubyref\t<case>\t<i>\t<fwd|rev>\t<bases>\t<offset>\t<collapsed>
//                                  the private uncollapseByRef(bases, ref at the location, rev)
//                                  of each non-reference input haplotype (by reflection)
//   uout\t<case>\t<i>\t<bases>\t<isRef>\t<cigar|->\t<offset>\t<collapsed>\t<uniqueness>\t<score bits>\t<start>\t<end>
//                                  uncollapseHmersInHaplotypes' list, in order
//   ugroup\t<case>\t<key>\t<members>   identicalBySequence's map, in order: the key's index in the
//                                  uncollapsed list and its group's indexes (','-joined)
//   umarg\t<case>\t<rows>          the marginalised likelihoods, as uvals
//   uerr\t<case>\t<ERR class: message>   a step threw (no later rows for the case)
//   onhp\t<t>\t<ref>\t<ofs>\t<base>\t<true|false>   the private onHomoPolymer(ref, ofs, base, t)
//                                  on an engine of threshold t (by reflection)
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import org.apache.logging.log4j.LogManager;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.LongHomopolymerHaplotypeCollapsingEngine;
import org.broadinstitute.hellbender.utils.genotyper.IndexedAlleleList;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;

Method UC_BYREF;
Method UC_ONHP;
Field UC_RB;
Field UC_RO;
Field UC_RC;

void ucReflect() throws Exception {
    var c = LongHomopolymerHaplotypeCollapsingEngine.class;
    UC_BYREF = c.getDeclaredMethod("uncollapseByRef", byte[].class, byte[].class, boolean.class);
    UC_BYREF.setAccessible(true);
    UC_ONHP = c.getDeclaredMethod("onHomoPolymer", byte[].class, int.class, byte.class, int.class);
    UC_ONHP.setAccessible(true);
    var r = Class.forName(c.getName() + "$UncollapseResult");
    UC_RB = r.getDeclaredField("bases");
    UC_RB.setAccessible(true);
    UC_RO = r.getDeclaredField("offset");
    UC_RO.setAccessible(true);
    UC_RC = r.getDeclaredField("collapsed");
    UC_RC.setAccessible(true);
}

LongHomopolymerHaplotypeCollapsingEngine ucEngine(int t, byte[] fullRef, int refStart) {
    return new LongHomopolymerHaplotypeCollapsingEngine(t, false, fullRef,
            new SimpleInterval("1", refStart, refStart + fullRef.length - 1),
            LogManager.getLogger("uncollapse"), false,
            SmithWatermanAligner.getAligner(SmithWatermanAligner.Implementation.JAVA),
            SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS);
}

String ucErr(Throwable x) {
    Throwable c = x instanceof java.lang.reflect.InvocationTargetException ? x.getCause() : x;
    return "ERR " + c.getClass().getName() + ": " + c.getMessage();
}

String ucRows(LikelihoodMatrix<GATKRead, Haplotype> m) {
    var rows = new ArrayList<String>();
    for (int a = 0; a < m.numberOfAlleles(); a++) {
        var cells = new ArrayList<String>();
        for (int e = 0; e < m.evidenceCount(); e++) cells.add(hex(m.get(a, e)));
        rows.add(String.join(",", cells));
    }
    return String.join(";", rows);
}

// One case: the haplotype list (null bases = the reference haplotype; refPos >= 0 puts it there)
// and the reads' likelihoods (vals[allele][read]).
void ucCase(List<String> out, String name, int t, String fullRef, int refStart, int locStart,
            int locEnd, List<String> nonRefs, int refPos, double[][] vals) throws Exception {
    byte[] full = fullRef.getBytes();
    out.add("ucase\t" + name + "\t" + t + "\t" + refStart + "\t" + locStart + "\t" + locEnd + "\t" + fullRef);
    String refBases = fullRef.substring(locStart - refStart, locEnd - refStart + 1);
    var names = new ArrayList<String>(nonRefs);
    if (refPos >= 0) names.add(refPos, null);
    var haps = new ArrayList<Haplotype>();
    for (int i = 0; i < names.size(); i++) {
        boolean isRef = names.get(i) == null;
        String b = isRef ? refBases : names.get(i);
        var h = new Haplotype(b.getBytes(), isRef);
        h.setGenomeLocation(new SimpleInterval("1", locStart, locEnd));
        h.setScore(-1.25 * i - 0.5);
        if (isRef) {
            h.setCigar(TextCigarCodec.decode(b.length() + "M"));
            h.setAlignmentStartHapwrtRef(locStart - refStart);
        }
        haps.add(h);
        out.add("uhap\t" + name + "\t" + i + "\t" + b + "\t" + isRef + "\t" + hex(h.getScore()));
    }
    int nReads = vals[0].length;
    var reads = new ArrayList<GATKRead>();
    for (int r = 0; r < nReads; r++) {
        GATKRead read = ArtificialReadUtils.createArtificialRead(TextCigarCodec.decode("10M"));
        read.setName("r" + r);
        reads.add(read);
    }
    Map<String, List<GATKRead>> evidence = new HashMap<>();
    evidence.put("S", reads);
    var lk = new AlleleLikelihoods<GATKRead, Haplotype>(new IndexedSampleList("S"),
            new IndexedAlleleList<>(haps), evidence);
    for (int a = 0; a < haps.size(); a++)
        for (int r = 0; r < nReads; r++) lk.sampleMatrix(0).set(a, r, vals[a][r]);
    out.add("uvals\t" + name + "\t" + ucRows(lk.sampleMatrix(0)));
    var eng = ucEngine(t, full, refStart);
    byte[] locRef = Arrays.copyOfRange(full, locStart - refStart, locEnd - refStart + 1);
    for (int i = 0; i < haps.size(); i++) {
        if (haps.get(i).isReference()) continue;
        for (boolean rev : new boolean[] {false, true}) {
            Object res = UC_BYREF.invoke(eng, haps.get(i).getBases(), locRef, rev);
            out.add("ubyref\t" + name + "\t" + i + "\t" + (rev ? "rev" : "fwd") + "\t"
                    + new String((byte[]) UC_RB.get(res)) + "\t" + UC_RO.get(res) + "\t" + UC_RC.get(res));
        }
    }
    List<Haplotype> unc;
    Map<Haplotype, List<Haplotype>> groups;
    try {
        unc = eng.uncollapseHmersInHaplotypes(lk.alleles(), false, null);
        for (int i = 0; i < unc.size(); i++) {
            Haplotype h = unc.get(i);
            out.add("uout\t" + name + "\t" + i + "\t" + h.getBaseString() + "\t" + h.isReference() + "\t"
                    + (h.getCigar() == null ? "-" : h.getCigar().toString()) + "\t"
                    + h.getAlignmentStartHapwrtRef() + "\t" + h.isCollapsed() + "\t"
                    + h.getUniquenessValue() + "\t" + hex(h.getScore()) + "\t" + h.getStart() + "\t" + h.getEnd());
        }
        groups = LongHomopolymerHaplotypeCollapsingEngine.identicalBySequence(unc);
    } catch (RuntimeException x) {
        out.add("uerr\t" + name + "\t" + ucErr(x));
        return;
    }
    for (var e : groups.entrySet()) {
        var members = new ArrayList<String>();
        for (Haplotype m : e.getValue()) members.add(String.valueOf(m.getUniquenessValue()));
        out.add("ugroup\t" + name + "\t" + e.getKey().getUniquenessValue() + "\t" + String.join(",", members));
    }
    lk.changeAlleles(unc);
    var marg = lk.marginalize(groups);
    out.add("umarg\t" + name + "\t" + ucRows(marg.sampleMatrix(0)));
}

String ucRandomBases(Random rnd, int n) {
    StringBuilder sb = new StringBuilder();
    for (int i = 0; i < n; i++) sb.append("ACGT".charAt(rnd.nextInt(4)));
    return sb.toString();
}

double[][] ucRandomVals(Random rnd, int alleles, int reads) {
    double[][] v = new double[alleles][reads];
    double[] specials = {Double.NEGATIVE_INFINITY, 0.0, -0.0, -3.5, -3.5, -12.25};
    for (int a = 0; a < alleles; a++)
        for (int r = 0; r < reads; r++) {
            int k = rnd.nextInt(10);
            v[a][r] = k < 3 ? specials[rnd.nextInt(specials.length)]
                    : k == 3 && rnd.nextInt(8) == 0 ? Double.NaN
                    : -rnd.nextDouble() * 40.0;
        }
    return v;
}

// A random edit of s: a deletion, insertion or substitution in or around a homopolymer run of
// at least minRun bases (or anywhere).
String ucEdit(Random rnd, String s, int minRun) {
    // find the runs
    var runs = new ArrayList<int[]>();
    for (int i = 0; i < s.length(); ) {
        int j = i;
        while (j < s.length() && s.charAt(j) == s.charAt(i)) j++;
        if (j - i >= minRun) runs.add(new int[] {i, j});
        i = j;
    }
    int len = s.length();
    int kind = rnd.nextInt(9);
    int[] run = runs.isEmpty() ? null : runs.get(rnd.nextInt(runs.size()));
    switch (kind) {
        case 0: case 1: case 2: { // deletion inside a run
            if (run == null) break;
            int rl = run[1] - run[0];
            int k = 1 + rnd.nextInt(Math.max(1, Math.min(rl - 1, 10)));
            int at = run[0] + rnd.nextInt(Math.max(1, rl - k + 1));
            return s.substring(0, at) + s.substring(Math.min(len, at + k));
        }
        case 3: { // deletion just before a run
            if (run == null || run[0] == 0) break;
            int k = 1 + rnd.nextInt(Math.min(run[0], 4));
            return s.substring(0, run[0] - k) + s.substring(run[0]);
        }
        case 4: { // deletion just after a run
            if (run == null || run[1] >= len) break;
            int k = 1 + rnd.nextInt(Math.min(len - run[1], 4));
            return s.substring(0, run[1]) + s.substring(run[1] + k);
        }
        case 5: { // insertion into a run
            if (run == null) break;
            int at = run[0] + rnd.nextInt(run[1] - run[0] + 1);
            String ins = rnd.nextBoolean() ? String.valueOf(s.charAt(run[0])).repeat(1 + rnd.nextInt(3))
                    : ucRandomBases(rnd, 1 + rnd.nextInt(3));
            return s.substring(0, at) + ins + s.substring(at);
        }
        default: break;
    }
    // a substitution, deletion or insertion anywhere
    int at = rnd.nextInt(len);
    int what = rnd.nextInt(3);
    if (what == 0) {
        char c = "ACGT".charAt(rnd.nextInt(4));
        return s.substring(0, at) + c + s.substring(at + 1);
    } else if (what == 1 && len > 2) {
        int k = 1 + rnd.nextInt(Math.min(3, len - at));
        return s.substring(0, at) + s.substring(at + k);
    } else {
        return s.substring(0, at) + ucRandomBases(rnd, 1 + rnd.nextInt(3)) + s.substring(at);
    }
}

void ucHandCases(List<String> out) throws Exception {
    Random rnd = new Random(31);
    String l = "CGTACGGTCATGCAGTCAGGCTACGTCATG";      // 30 bases, no run of 3
    String r = "GTCAGCTAGCATGCGTACTGCAGTCGATGC";      // 30 bases
    String a25 = "A".repeat(25), a20 = "A".repeat(20);
    String full = l + a25 + r;
    int rs = 1001, re = rs + full.length() - 1;
    // a ref run of 25 at t 20; deletions inside the run (one to 20, one to 19, one to 22)
    ucCase(out, "inside", 20, full, rs, rs + 5, re - 5,
            List.of(l.substring(5) + a20 + r.substring(0, 25),
                    l.substring(5) + "A".repeat(19) + r.substring(0, 25),
                    l.substring(5) + "A".repeat(22) + r.substring(0, 25)),
            3, ucRandomVals(rnd, 4, 5));
    // deletions before and after the run, the run itself collapsed to 20
    ucCase(out, "before_after", 20, full, rs, rs + 5, re - 5,
            List.of(l.substring(5, 28) + a20 + r.substring(0, 25),
                    l.substring(5) + a20 + r.substring(3, 25),
                    l.substring(5, 29) + a25 + r.substring(0, 25),
                    l.substring(5) + a25 + r.substring(2, 25)),
            0, ucRandomVals(rnd, 5, 4));
    // an uncollapsed non-reference haplotype equal to the reference, before it (the reference
    // group moves to the end) and after it
    String collapsedRef = l.substring(5) + a20 + r.substring(0, 25);
    String snp = l.substring(5, 10) + "G" + l.substring(11) + a20 + r.substring(0, 25);
    ucCase(out, "equal_ref_first", 20, full, rs, rs + 5, re - 5,
            List.of(snp, collapsedRef, l.substring(5) + a25 + "T" + r.substring(1, 25)), 2, ucRandomVals(rnd, 4, 6));
    ucCase(out, "equal_ref_after", 20, full, rs, rs + 5, re - 5,
            List.of(snp, collapsedRef), 0, ucRandomVals(rnd, 3, 6));
    // the same SNP on a collapsed and on a plain haplotype, in both orders
    String snpPlain = l.substring(5, 10) + "G" + l.substring(11) + a25 + r.substring(0, 25);
    ucCase(out, "snp_shared", 20, full, rs, rs + 5, re - 5,
            List.of(snp, snpPlain), 2, ucRandomVals(rnd, 3, 3));
    // the haplotype starts inside the run: a deletion at its first base
    ucCase(out, "first_base", 20, full, rs, rs + 30, re - 5,
            List.of(a20 + r.substring(0, 25), "A".repeat(21) + r.substring(0, 25), "C" + a20 + r.substring(0, 25)),
            3, ucRandomVals(rnd, 4, 4));
    // the haplotype ends inside the run
    ucCase(out, "last_base", 20, full, rs, rs + 5, rs + 54,
            List.of(l.substring(5) + a20, l.substring(5) + "A".repeat(18), l.substring(5) + "A".repeat(21) + "G"),
            1, ucRandomVals(rnd, 4, 4));
    // two runs, one deletion in each, at t 12
    String full2 = l + "C".repeat(15) + "GTAG" + "T".repeat(16) + r;
    int re2 = rs + full2.length() - 1;
    ucCase(out, "two_runs", 12, full2, rs, rs + 2, re2 - 2,
            List.of(l.substring(2) + "C".repeat(12) + "GTAG" + "T".repeat(12) + r.substring(0, 28),
                    l.substring(2) + "C".repeat(12) + "GTAG" + "T".repeat(16) + r.substring(0, 28),
                    l.substring(2) + "C".repeat(15) + "GTG" + "T".repeat(12) + r.substring(0, 28)),
            3, ucRandomVals(rnd, 4, 3));
    // a run of exactly t + 1 and of t at the threshold
    String full3 = l + "G".repeat(13) + r;
    ucCase(out, "threshold", 12, full3, rs, rs, rs + full3.length() - 1,
            List.of(l + "G".repeat(12) + r, l + "G".repeat(11) + r, l + "G".repeat(10) + r),
            1, ucRandomVals(rnd, 4, 2));
    // a tie between forward and reverse: a deletion of a G between two runs
    String full4 = l + "A".repeat(14) + "G" + "A".repeat(14) + r;
    ucCase(out, "tie", 12, full4, rs, rs, rs + full4.length() - 1,
            List.of(l + "A".repeat(28) + r, l + "A".repeat(12) + "G" + "A".repeat(12) + r), 2, ucRandomVals(rnd, 3, 3));
    // no reference haplotype: identicalBySequence throws
    ucCase(out, "no_ref", 20, full, rs, rs + 5, re - 5,
            List.of(collapsedRef, snp), -1, ucRandomVals(rnd, 2, 2));
    // a non-reference haplotype with the reference's bases (before uncollapsing)
    ucCase(out, "nonref_is_ref", 20, full, rs, rs + 5, re - 5,
            List.of(l.substring(5) + a25 + r.substring(0, 25), collapsedRef), 1, ucRandomVals(rnd, 3, 3));
}

void ucRandomCases(List<String> out) throws Exception {
    Random rnd = new Random(20261212);
    int[] ts = {20, 12, 5, 3};
    for (int c = 0; c < 160; c++) {
        int t = ts[rnd.nextInt(ts.length)];
        StringBuilder sb = new StringBuilder(ucRandomBases(rnd, 5 + rnd.nextInt(20)));
        int nRuns = 1 + rnd.nextInt(2);
        for (int k = 0; k < nRuns; k++) {
            char b = "ACGT".charAt(rnd.nextInt(4));
            sb.append(String.valueOf(b).repeat(Math.max(1, t - 2 + rnd.nextInt(10))));
            sb.append(ucRandomBases(rnd, rnd.nextInt(12)));
        }
        sb.append(ucRandomBases(rnd, 5 + rnd.nextInt(20)));
        String full = sb.toString();
        int rs = 1 + rnd.nextInt(5000);
        int padL = rnd.nextInt(6), padR = rnd.nextInt(6);
        int ls = rs + padL, le = rs + full.length() - 1 - padR;
        String ref = full.substring(padL, full.length() - padR);
        var set = new LinkedHashSet<String>();
        int n = 1 + rnd.nextInt(5);
        for (int k = 0; k < n * 3 && set.size() < n; k++) {
            String h = ucEdit(rnd, ref, Math.max(2, t - 3));
            if (rnd.nextInt(3) == 0) h = ucEdit(rnd, h, Math.max(2, t - 3));
            if (!h.isEmpty() && !h.equals(ref)) set.add(h);
        }
        if (set.isEmpty()) set.add(ref.substring(1));
        var list = new ArrayList<>(set);
        int refPos = rnd.nextInt(list.size() + 1);
        ucCase(out, "rnd" + c, t, full, rs, ls, le, list, refPos,
                ucRandomVals(rnd, list.size() + 1, 1 + rnd.nextInt(6)));
    }
}

// Cases where uncollapseByRef forward and reverse give results of one length but different bases
// (the forward one wins the tie), found by search: up to 6, from small references at t 3 to 5.
void ucTieCases(List<String> out) throws Exception {
    Random rnd = new Random(77);
    int found = 0;
    for (int attempt = 0; attempt < 200000 && found < 6; attempt++) {
        int t = 3 + rnd.nextInt(3);
        StringBuilder sb = new StringBuilder(ucRandomBases(rnd, 2 + rnd.nextInt(5)));
        for (int k = 0; k < 2; k++) {
            sb.append(String.valueOf("ACGT".charAt(rnd.nextInt(4))).repeat(t - 1 + rnd.nextInt(4)));
            sb.append(ucRandomBases(rnd, rnd.nextInt(4)));
        }
        sb.append(ucRandomBases(rnd, 2 + rnd.nextInt(5)));
        String ref = sb.toString();
        String h = ucEdit(rnd, ref, Math.max(2, t - 1));
        if (rnd.nextBoolean()) h = ucEdit(rnd, h, Math.max(2, t - 1));
        if (h.isEmpty() || h.equals(ref)) continue;
        var eng = ucEngine(t, ref.getBytes(), 1);
        byte[] f = (byte[]) UC_RB.get(UC_BYREF.invoke(eng, h.getBytes(), ref.getBytes(), false));
        byte[] r = (byte[]) UC_RB.get(UC_BYREF.invoke(eng, h.getBytes(), ref.getBytes(), true));
        if (f.length != r.length || Arrays.equals(f, r)) continue;
        found++;
        ucCase(out, "tie" + found, t, ref, 1, 1, ref.length(), List.of(h), rnd.nextInt(2),
                ucRandomVals(rnd, 2, 3));
    }
    System.out.println("tie cases: " + found);
}

void ucOnHomopolymer(List<String> out) throws Exception {
    String[] refs = {"AAAAACGT", "CAAAAA", "AAAA", "GGGGGGGGGG", "ACGTACGT", "TTTCCCC"};
    for (int t : new int[] {1, 3, 4, 5}) {
        var eng = ucEngine(t, "ACGT".getBytes(), 1);
        for (String ref : refs)
            for (int ofs = -6; ofs <= ref.length() + 1; ofs++)
                for (char b : new char[] {'A', 'C', 'G', 'T'}) {
                    Object v = UC_ONHP.invoke(eng, ref.getBytes(), ofs, (byte) b, t);
                    out.add("onhp\t" + t + "\t" + ref + "\t" + ofs + "\t" + b + "\t" + v);
                }
    }
}

void writeUncollapse() throws Exception {
    ucReflect();
    var out = new ArrayList<String>();
    ucHandCases(out);
    ucRandomCases(out);
    ucTieCases(out);
    ucOnHomopolymer(out);
    Files.write(Paths.get(OUT_DIR + "flow_uncollapse.tsv"), out);
    System.out.println("flow_uncollapse.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// Section "filter" (plan 3c-1b): AlleleFilteringHC.filterAlleles, built as
// HaplotypeCallerEngine.java:926-938 builds it (the ADVANCED arguments: filterAlleles, SOR
// threshold 3, applyFRD; one sample "S" at ploidy 2, or 3 where a case says so), on hand-built
// AlleleLikelihoods<GATKRead, Haplotype>. The haplotypes' event maps are built first with
// EventMap.buildEventMapsForHaplotypes(..., maxMnp 0), as HCE does. The per-iteration values come
// from AlleleFiltering's own debug log (captured by an appender on its logger): GATK's private
// RPL/SOR methods are not reachable otherwise.
//
// -> crates/rgatk-hc/tests/data/flow_allele_filter.tsv (Rust side:
//    crates/rgatk-hc/tests/flow_allele_filter.rs):
//   fcase\t<case>\t<ploidy>\t<refStart>\t<locStart>\t<locEnd>\t<fullRef>
//   fhap\t<case>\t<i>\t<bases>\t<isRef>\t<cigar>      the input list, in order (contig 1, the
//                                  location <locStart>-<locEnd>, offset locStart - refStart)
//   fev\t<case>\t<i>\t<events>     haplotype i's events: <start>:<ref>:<alt>, ','-joined (or -)
//   freads\t<case>\t<strands>      F/R per read (reverse strand), in order
//   fvals\t<case>\t<rows>          the likelihoods: per haplotype the reads' bits ','-joined,
//                                  rows ';'-joined
//   flog\t<case>\t<kind>\t...      AlleleFiltering's debug lines, in order:
//       it                          GAL::start of iteration
//       m\t<start>\t<ref>\t<alt>\t<n alt haps>\t<n not haps>
//                                   GALM (getAlleleLikelihoodMatrix), activeAlleles order
//       pl\t<pl0>,<pl1>,<pl2>       GAL: the [notAllele, allele] genotype PLs (the first three)
//       sor\t<t00>,<t01>,<t10>,<t11>\t<%f>  GAS: the WrtAll table and the SOR as %f
//       rm\t<start>\t<ref>\t<alt>   GAL:: Remove
//   fout\t<case>\t<indexes>        the output alleles, as input indexes (','-joined), in order
//   fref\t<case>\t<index|->        the output's reference allele index
//   fsusp\t<case>\t<starts>        suspiciousLocations, sorted (','-joined, or -)
//   ffilt\t<case>\t<before>\t<filtered>   numberOfAlleles before, getFilteredHaplotypeCount
//   ferr\t<case>\t<ERR class: message>    filterAlleles threw
//   hmer\t<a>\t<b>\t<true|false>  BaseUtils.equalUpToHmerChange(a, b)
//   ins\t<bases>\t<cigar>\t<hapStart>\t<ref>\t<alt>\t<loc>\t<result bases|null|ERR ...>
//                                  new Haplotype(bases, true) at <hapStart> with <cigar>,
//                                  .insertAllele(Allele.create(ref, true), Allele.create(alt), loc)
import org.apache.logging.log4j.Level;
import org.apache.logging.log4j.core.LogEvent;
import org.apache.logging.log4j.core.appender.AbstractAppender;
import org.apache.logging.log4j.core.config.Property;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFiltering;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFilteringHC;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerGenotypingEngine;
import org.broadinstitute.hellbender.utils.BaseUtils;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.EventMap;
import htsjdk.variant.variantcontext.Allele;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

class AfCapture extends AbstractAppender {
    final List<String> lines = new ArrayList<>();
    AfCapture() { super("afcap", null, null, true, Property.EMPTY_ARRAY); }
    @Override public void append(LogEvent e) { lines.add(e.getMessage().getFormattedMessage()); }
}

AfCapture AF_CAP;

void afCaptureOn() {
    AF_CAP = new AfCapture();
    AF_CAP.start();
    var lg = (org.apache.logging.log4j.core.Logger) LogManager.getLogger(AlleleFiltering.class);
    lg.addAppender(AF_CAP);
    lg.setAdditive(false);
    lg.setLevel(Level.DEBUG);
}

AlleleFilteringHC afFilter(int ploidy) {
    var a = new HaplotypeCallerArgumentCollection();
    a.flowMode = HaplotypeCallerArgumentCollection.FlowMode.ADVANCED;
    a.filterAlleles = true;
    a.prefilterSorThreshold = 3.0f;
    a.applyFRD = true;
    a.standardArgs.genotypeArgs.samplePloidy = ploidy;
    var eng = new HaplotypeCallerGenotypingEngine(a, new IndexedSampleList("S"), false, false);
    return new AlleleFilteringHC(a, null, eng);
}

// A haplotype from the reference haplotype and an edit spec: '+'-joined edits in offset order,
// S<off><base> (substitution at offset off), D<off>:<k> (delete the k bases after off),
// I<off>:<bases> (insert after off). Returns {bases, cigar}.
void afOp(List<Object[]> cig, int n, char op) {
    if (n <= 0) return;
    if (!cig.isEmpty() && (char) cig.get(cig.size() - 1)[1] == op) {
        cig.get(cig.size() - 1)[0] = (int) cig.get(cig.size() - 1)[0] + n;
    } else {
        cig.add(new Object[] {n, op});
    }
}

String[] afApply(String ref, String spec) {
    StringBuilder b = new StringBuilder();
    var cig = new ArrayList<Object[]>();
    int pos = 0;
    if (!spec.isEmpty()) for (String e : spec.split("\\+")) {
        char k = e.charAt(0);
        if (k == 'S') {
            int off = Integer.parseInt(e.substring(1, e.length() - 1));
            b.append(ref, pos, off);
            afOp(cig, off - pos, 'M');
            b.append(e.charAt(e.length() - 1));
            afOp(cig, 1, 'M');
            pos = off + 1;
        } else {
            String[] p = e.substring(1).split(":");
            int off = Integer.parseInt(p[0]);
            b.append(ref, pos, off + 1);
            afOp(cig, off + 1 - pos, 'M');
            pos = off + 1;
            if (k == 'D') {
                int n = Integer.parseInt(p[1]);
                afOp(cig, n, 'D');
                pos += n;
            } else {
                b.append(p[1]);
                afOp(cig, p[1].length(), 'I');
            }
        }
    }
    b.append(ref.substring(pos));
    afOp(cig, ref.length() - pos, 'M');
    StringBuilder c = new StringBuilder();
    for (Object[] x : cig) c.append((int) x[0]).append((char) x[1]);
    return new String[] {b.toString(), c.toString()};
}

String afEvents(Haplotype h) {
    var parts = new ArrayList<String>();
    for (Event e : h.getEventMap().getEvents())
        parts.add(e.getStart() + ":" + e.refAllele().getBaseString() + ":" + e.altAllele().getBaseString());
    return parts.isEmpty() ? "-" : String.join(",", parts);
}

Pattern AF_EV = Pattern.compile("\\[Event @ [^:]+:(\\d+)(?:-\\d+)?, ([ACGTN]+)\\*->([ACGTN]+), .*\\]");
Pattern AF_GALM = Pattern.compile("GALM: (.*) (\\d+) (\\d+)");
Pattern AF_GAL = Pattern.compile("GAL \\(S\\):: .*: (-?\\d+) (-?\\d+) (-?\\d+)");
Pattern AF_GAS = Pattern.compile("GAS:: .*: (\\S+) \\((-?\\d+) (-?\\d+) (-?\\d+) (-?\\d+)\\)");

String afEv(String s) {
    Matcher m = AF_EV.matcher(s);
    if (!m.matches()) throw new IllegalStateException("event text: " + s);
    return m.group(1) + "\t" + m.group(2) + "\t" + m.group(3);
}

void afLog(List<String> out, String name) {
    for (String l : AF_CAP.lines) {
        Matcher m;
        if (l.equals("GAL::start of iteration")) out.add("flog\t" + name + "\tit");
        else if ((m = AF_GALM.matcher(l)).matches())
            out.add("flog\t" + name + "\tm\t" + afEv(m.group(1)) + "\t" + m.group(2) + "\t" + m.group(3));
        else if ((m = AF_GAL.matcher(l)).matches())
            out.add("flog\t" + name + "\tpl\t" + m.group(1) + "," + m.group(2) + "," + m.group(3));
        else if ((m = AF_GAS.matcher(l)).matches())
            out.add("flog\t" + name + "\tsor\t" + m.group(2) + "," + m.group(3) + "," + m.group(4) + ","
                    + m.group(5) + "\t" + m.group(1));
        else if (l.startsWith("GAL:: Remove "))
            out.add("flog\t" + name + "\trm\t" + afEv(l.substring("GAL:: Remove ".length())));
    }
}

// One case. specs: the non-reference haplotypes' edit specs; refPos: where the reference goes;
// vals[allele][read] in the final list order; rev[read]: reverse strand.
void afCase(List<String> out, String name, int ploidy, String fullRef, int refStart, int locStart,
            int locEnd, List<String> specs, int refPos, double[][] vals, boolean[] rev) {
    out.add("fcase\t" + name + "\t" + ploidy + "\t" + refStart + "\t" + locStart + "\t" + locEnd + "\t" + fullRef);
    String refBases = fullRef.substring(locStart - refStart, locEnd - refStart + 1);
    var all = new ArrayList<String>(specs);
    all.add(refPos, null);
    var haps = new ArrayList<Haplotype>();
    for (int i = 0; i < all.size(); i++) {
        boolean isRef = all.get(i) == null;
        String[] bc = isRef ? new String[] {refBases, refBases.length() + "M"} : afApply(refBases, all.get(i));
        var h = new Haplotype(bc[0].getBytes(), isRef);
        h.setGenomeLocation(new SimpleInterval("1", locStart, locEnd));
        h.setCigar(TextCigarCodec.decode(bc[1]));
        h.setAlignmentStartHapwrtRef(locStart - refStart);
        haps.add(h);
        out.add("fhap\t" + name + "\t" + i + "\t" + bc[0] + "\t" + isRef + "\t" + bc[1]);
    }
    var refLoc = new SimpleInterval("1", refStart, refStart + fullRef.length() - 1);
    EventMap.buildEventMapsForHaplotypes(haps, fullRef.getBytes(), refLoc, false, 0);
    for (int i = 0; i < haps.size(); i++) out.add("fev\t" + name + "\t" + i + "\t" + afEvents(haps.get(i)));
    int nReads = vals[0].length;
    var reads = new ArrayList<GATKRead>();
    StringBuilder strands = new StringBuilder();
    for (int r = 0; r < nReads; r++) {
        GATKRead read = ArtificialReadUtils.createArtificialRead(TextCigarCodec.decode("10M"));
        read.setName("r" + r);
        read.setIsReverseStrand(rev[r]);
        reads.add(read);
        strands.append(rev[r] ? 'R' : 'F');
    }
    out.add("freads\t" + name + "\t" + strands);
    Map<String, List<GATKRead>> evidence = new HashMap<>();
    evidence.put("S", reads);
    var lk = new AlleleLikelihoods<GATKRead, Haplotype>(new IndexedSampleList("S"),
            new IndexedAlleleList<>(haps), evidence);
    for (int a = 0; a < haps.size(); a++)
        for (int r = 0; r < nReads; r++) lk.sampleMatrix(0).set(a, r, vals[a][r]);
    out.add("fvals\t" + name + "\t" + ucRows(lk.sampleMatrix(0)));
    var susp = new HashSet<Integer>();
    AF_CAP.lines.clear();
    AlleleLikelihoods<GATKRead, Haplotype> sub;
    try {
        sub = afFilter(ploidy).filterAlleles(lk, refStart, susp);
    } catch (RuntimeException x) {
        afLog(out, name);
        out.add("ferr\t" + name + "\t" + ucErr(x));
        return;
    }
    afLog(out, name);
    var idx = new ArrayList<String>();
    String refIdx = "-";
    for (int k = 0; k < sub.numberOfAlleles(); k++) {
        Haplotype h = sub.alleles().get(k);
        int at = -1;
        for (int i = 0; i < haps.size(); i++) if (haps.get(i) == h) at = i;
        idx.add(String.valueOf(at));
        if (h.isReference() && refIdx.equals("-")) refIdx = String.valueOf(k);
    }
    out.add("fout\t" + name + "\t" + String.join(",", idx));
    out.add("fref\t" + name + "\t" + refIdx);
    var s = new ArrayList<Integer>(susp);
    Collections.sort(s);
    var ss = new ArrayList<String>();
    for (int v : s) ss.add(String.valueOf(v));
    out.add("fsusp\t" + name + "\t" + (ss.isEmpty() ? "-" : String.join(",", ss)));
    out.add("ffilt\t" + name + "\t" + lk.numberOfAlleles() + "\t" + lk.getFilteredHaplotypeCount());
}

// The events (as specs) of each haplotype in final list order, for the likelihood model below.
List<Set<String>> afEventSets(List<String> specs, int refPos) {
    var all = new ArrayList<Set<String>>();
    for (String s : specs) all.add(s.isEmpty() ? new HashSet<>() : new HashSet<>(Arrays.asList(s.split("\\+"))));
    all.add(refPos, new HashSet<>());
    return all;
}

// Likelihoods: read r comes from haplotype src[r]; haplotype h scores
// -pen * |events(h) xor events(src)| - noise (noise 0 when rnd is null).
double[][] afVals(List<Set<String>> ev, int[] src, double pen, Random rnd) {
    double[][] v = new double[ev.size()][src.length];
    for (int r = 0; r < src.length; r++) {
        double noise = rnd == null ? 0.0 : rnd.nextDouble() * 0.5;
        for (int h = 0; h < ev.size(); h++) {
            var x = new HashSet<String>(ev.get(h));
            var y = new HashSet<String>(ev.get(src[r]));
            int d = 0;
            for (String e : x) if (!y.contains(e)) d++;
            for (String e : y) if (!x.contains(e)) d++;
            v[h][r] = -pen * d - noise - (rnd == null ? 0.0 : rnd.nextDouble() * 0.25);
        }
    }
    return v;
}

// src from per-haplotype read counts (haplotype order), strands from per-haplotype reverse counts.
int[] afSrc(int[] counts) {
    int n = 0;
    for (int c : counts) n += c;
    int[] s = new int[n];
    int k = 0;
    for (int h = 0; h < counts.length; h++) for (int c = 0; c < counts[h]; c++) s[k++] = h;
    return s;
}

boolean[] afRev(int[] counts, int[] revCounts) {
    int n = 0;
    for (int c : counts) n += c;
    boolean[] r = new boolean[n];
    int k = 0;
    for (int h = 0; h < counts.length; h++) for (int c = 0; c < counts[h]; c++) r[k++] = c < revCounts[h];
    return r;
}

String AF_LOC = "CGTAGCTTGACCTAGGCATCGAAAAAAAAAAAAAAAACTGACGTTAGCCATGGTACGTTTTGCATGCAGTCCGATCGATCAGGTACCTAGCTTACGATCGAT";
String AF_FULL = "GATTACAGGCTCGATCCAGT" + AF_LOC + "TTGACCGATCAGGCATCAGA";
int AF_LS = 21;
int AF_LE = 20 + AF_LOC.length();

void afRun(List<String> out, String name, int ploidy, List<String> specs, int refPos, int[] counts,
           int[] revCounts, double pen, Random rnd) {
    var ev = afEventSets(specs, refPos);
    afCase(out, name, ploidy, AF_FULL, 1, AF_LS, AF_LE, specs, refPos,
            afVals(ev, afSrc(counts), pen, rnd), afRev(counts, revCounts));
}

// k substitutions at offsets 46-55 (one set: each within 3 of the next), the reference in the
// middle; the reference haplotype has 20 reads, every third substitution 6, the others 3.
void afCap(List<String> out, String name, int k, Random rnd) {
    var specs = new ArrayList<String>();
    for (int o = 46; o <= 55 && specs.size() < k; o++)
        for (char b : "ACGT".toCharArray())
            if (b != AF_LOC.charAt(o) && specs.size() < k) specs.add("S" + o + b);
    int refPos = k / 2;
    int[] counts = new int[k + 1];
    int[] revs = new int[k + 1];
    for (int h = 0; h <= k; h++) {
        counts[h] = h == refPos ? 20 : h % 3 == 0 ? 6 : 3;
        revs[h] = counts[h] / 2;
    }
    afRun(out, name, 2, specs, refPos, counts, revs, 1.0, rnd);
}

void afHandCases(List<String> out) {
    // a lone weak allele (-30 < RPL < -1): flagged (suspicious) and kept
    afRun(out, "lone", 2, List.of("S50C"), 0, new int[] {20, 8}, new int[] {10, 3}, 1.0, null);
    // a lone allele with too little support (RPL > -1): the stringent rule removes it
    afRun(out, "loneWeak", 2, List.of("S50C"), 0, new int[] {20, 2}, new int[] {10, 1}, 1.0, null);
    // a lone allele without support
    afRun(out, "loneNone", 2, List.of("S50C"), 1, new int[] {0, 20}, new int[] {0, 10}, 1.0, null);
    // two close alleles, one strong, one weak: the weak one goes
    afRun(out, "close", 2, List.of("S50C", "S52A"), 0, new int[] {12, 12, 2}, new int[] {6, 6, 1}, 2.0, null);
    // an hmer-change pair 15 apart (delete the run's first A; insert one A at its end), one weak
    afRun(out, "hmer15", 2, List.of("D20:1", "I35:A"), 1, new int[] {10, 14, 2}, new int[] {5, 7, 1}, 2.0, null);
    // two substitutions 15 apart: not equal up to an hmer change, so separate sets
    afRun(out, "far15", 2, List.of("S62T", "S77T"), 0, new int[] {10, 14, 2}, new int[] {5, 7, 1}, 2.0, null);
    // equal RPLs: two weak alleles of identical support; the later one is the first candidate
    afRun(out, "tie", 2, List.of("S50C", "S52A"), 0, new int[] {20, 3, 3}, new int[] {10, 1, 1}, 1.0, null);
    afRun(out, "tie2", 2, List.of("S52A", "S50C", "S51T"), 2, new int[] {20, 3, 3, 3}, new int[] {10, 1, 1, 1}, 1.0, null);
    // SOR > 3: a strong allele whose reads are all forward, with a close second allele
    afRun(out, "sor", 2, List.of("S50C", "S52A"), 0, new int[] {14, 14, 8}, new int[] {7, 0, 4}, 3.0, null);
    // SOR > 3 on a lone allele: flagged, kept
    afRun(out, "sorLone", 2, List.of("S50C"), 0, new int[] {14, 14}, new int[] {7, 0}, 3.0, null);
    // a reference haplotype mid-list, several clusters
    afRun(out, "refMid", 2, List.of("S10A", "S12G+S50C", "D20:1", "I35:A", "S50C", "S77T+S80C", "S80C"), 3,
            new int[] {4, 2, 6, 3, 9, 8, 1, 2}, new int[] {2, 1, 3, 0, 5, 4, 1, 1}, 1.5, new Random(5));
    // exactly 12 and 24 haplotypes: activeHaplotypes' table (tableSizeFor(n / 0.75 + 1)) is twice
    // the one growth alone gives, so its order differs; one set of close substitutions, mostly
    // equal support (RPL ties)
    afCap(out, "cap12", 11, null);
    afCap(out, "cap24", 23, null);
    afCap(out, "cap24n", 23, new Random(9));
    // ploidy 3
    afRun(out, "triploid", 3, List.of("S50C", "S52A"), 1, new int[] {12, 12, 2}, new int[] {6, 6, 1}, 2.0, null);
}

// A pool of non-overlapping edits on AF_LOC (offsets at least 4 apart, deletions of 1-2 bases).
List<String> afPool(Random rnd, int n) {
    var offs = new TreeSet<Integer>();
    for (int k = 0; k < 400 && offs.size() < n; k++) {
        int o = 3 + rnd.nextInt(AF_LOC.length() - 8);
        boolean ok = true;
        for (int x : offs) if (Math.abs(x - o) < 4) ok = false;
        if (ok) offs.add(o);
    }
    var pool = new ArrayList<String>();
    for (int o : offs) {
        int kind = rnd.nextInt(5);
        if (kind <= 2) {
            char b;
            do { b = "ACGT".charAt(rnd.nextInt(4)); } while (b == AF_LOC.charAt(o));
            pool.add("S" + o + b);
        } else if (kind == 3) {
            pool.add("D" + o + ":" + (1 + rnd.nextInt(2)));
        } else {
            StringBuilder ins = new StringBuilder();
            int len = 1 + rnd.nextInt(2);
            for (int i = 0; i < len; i++) ins.append(rnd.nextBoolean() ? AF_LOC.charAt(o) : "ACGT".charAt(rnd.nextInt(4)));
            pool.add("I" + o + ":" + ins);
        }
    }
    return pool;
}

int afOff(String e) {
    String s = e.substring(1);
    if (e.charAt(0) == 'S') return Integer.parseInt(s.substring(0, s.length() - 1));
    return Integer.parseInt(s.split(":")[0]);
}

// n non-reference haplotypes of distinct bases from random subsets (1-3 edits) of the pool.
List<String> afRandomSpecs(Random rnd, List<String> pool, int n) {
    var specs = new ArrayList<String>();
    var seen = new HashSet<String>();
    seen.add(AF_LOC);
    for (int k = 0; k < n * 50 && specs.size() < n; k++) {
        var pick = new TreeSet<String>((a, b) -> Integer.compare(afOff(a), afOff(b)));
        int m = 1 + rnd.nextInt(3);
        for (int i = 0; i < m; i++) pick.add(pool.get(rnd.nextInt(pool.size())));
        String spec = String.join("+", pick);
        String bases = afApply(AF_LOC, spec)[0];
        if (seen.add(bases)) specs.add(spec);
    }
    return specs;
}

void afRandomCase(List<String> out, String name, Random rnd, int nHaps, int ploidy, boolean specials) {
    var pool = afPool(rnd, 4 + rnd.nextInt(8));
    var specs = afRandomSpecs(rnd, pool, nHaps);
    int refPos = rnd.nextInt(specs.size() + 1);
    int haps = specs.size() + 1;
    int[] counts = new int[haps];
    int[] revs = new int[haps];
    int strong = rnd.nextInt(haps);
    for (int h = 0; h < haps; h++) {
        counts[h] = h == strong || h == refPos ? 6 + rnd.nextInt(15) : rnd.nextInt(4) == 0 ? 0 : rnd.nextInt(6);
        revs[h] = rnd.nextInt(5) == 0 ? 0 : rnd.nextInt(counts[h] + 1);
    }
    var ev = afEventSets(specs, refPos);
    double[][] v = afVals(ev, afSrc(counts), 0.5 + rnd.nextDouble() * 2.5, rnd);
    if (specials) {
        double[] sp = {Double.NEGATIVE_INFINITY, 0.0, -0.0, Double.NaN, -3.5};
        for (int k = 0; k < 4; k++) {
            int h = rnd.nextInt(v.length), r = rnd.nextInt(v[0].length);
            v[h][r] = sp[rnd.nextInt(sp.length)];
        }
    }
    afCase(out, name, ploidy, AF_FULL, 1, AF_LS, AF_LE, specs, refPos, v, afRev(counts, revs));
}

void afRandomCases(List<String> out) {
    Random rnd = new Random(2024);
    afRandomCase(out, "big13", rnd, 12, 2, false);
    afRandomCase(out, "big25", rnd, 24, 2, false);
    afRandomCase(out, "big25b", rnd, 24, 2, false);
    for (int c = 0; c < 60; c++) {
        int n = 1 + rnd.nextInt(c < 40 ? 10 : 30);
        afRandomCase(out, "rnd" + c, rnd, n, c % 10 == 9 ? 3 : 2, c % 7 == 3);
    }
}

void afHmer(List<String> out) {
    String a127 = "A".repeat(127), a128 = "A".repeat(128), a200 = "A".repeat(200);
    String[][] pairs = {
        {"ACGT", "ACGT"}, {"ACGT", "AACGT"}, {"AACGT", "ACGGT"}, {"ACGT", "ACG"}, {"ACGT", "ACGTT"},
        {"ACGT", "TCGT"}, {"", ""}, {"", "A"}, {"A", ""}, {"AAAC", "AC"}, {"AAACCC", "ACCCC"},
        {"CA" + a127 + "G", "CA" + a127 + "G"},
        {"C" + a127 + "G" + a127, "C" + a127 + "G" + a127},
        {"C" + a128 + "G", "C" + a128 + "G"},
        {"C" + a128 + "G" + a128, "C" + a128 + "G" + a128},
        {"C" + a128 + "GG", "C" + a128 + "GGG"},
        {"C" + a128 + "GG", "C" + a128 + "GG"},
        {"C" + a127 + "GG", "C" + a127 + "GGG"},
        {"C" + a200 + "T", "C" + a200 + "T"},
        {"C" + a200 + "T", "C" + "A".repeat(201) + "T"},
        {"C" + a200 + "TT", "C" + a200 + "T"},
        {"C" + a128 + "T", "C" + a127 + "T"},
        {"G" + a128, "G" + a128},
        {a128 + a128.replace('A', 'C'), a128 + a128.replace('A', 'C')},
    };
    for (String[] p : pairs)
        out.add("hmer\t" + p[0] + "\t" + p[1] + "\t" + BaseUtils.equalUpToHmerChange(p[0].getBytes(), p[1].getBytes()));
    Random rnd = new Random(11);
    for (int k = 0; k < 300; k++) {
        StringBuilder a = new StringBuilder();
        int n = 1 + rnd.nextInt(6);
        for (int i = 0; i < n; i++) a.append(String.valueOf("ACGT".charAt(rnd.nextInt(4))).repeat(1 + rnd.nextInt(4)));
        String b = a.toString();
        int kind = rnd.nextInt(4);
        if (kind == 0 && b.length() > 1) { int at = rnd.nextInt(b.length()); b = b.substring(0, at) + b.substring(at + 1); }
        else if (kind == 1) { int at = rnd.nextInt(b.length() + 1); b = b.substring(0, at) + "ACGT".charAt(rnd.nextInt(4)) + b.substring(at); }
        else if (kind == 2) { int at = rnd.nextInt(b.length()); b = b.substring(0, at) + b.charAt(at) + b.substring(at); }
        out.add("hmer\t" + a + "\t" + b + "\t" + BaseUtils.equalUpToHmerChange(a.toString().getBytes(), b.getBytes()));
    }
}

void afIns(List<String> out, String bases, String cigar, int start, String ref, String alt, int loc) {
    String res;
    try {
        var h = new Haplotype(bases.getBytes(), true);
        h.setGenomeLocation(new SimpleInterval("1", start, start + 1000));
        h.setCigar(TextCigarCodec.decode(cigar));
        Haplotype r = h.insertAllele(Allele.create(ref, true), Allele.create(alt, false), loc);
        res = r == null ? "null" : r.getBaseString() + "|" + r.isReference();
    } catch (RuntimeException x) {
        res = ucErr(x);
    }
    out.add("ins\t" + bases + "\t" + cigar + "\t" + start + "\t" + ref + "\t" + alt + "\t" + loc + "\t" + res);
}

void afInsCases(List<String> out) {
    String b = "ACGTTGCAAC";
    afIns(out, b, "10M", 100, "G", "T", 102);       // SNP
    afIns(out, b, "10M", 100, "T", "TAA", 103);     // insertion
    afIns(out, b, "10M", 100, "TTG", "T", 103);     // deletion
    afIns(out, b, "10M", 100, "A", "C", 100);       // first base
    afIns(out, b, "10M", 100, "C", "G", 109);       // last base
    afIns(out, b, "10M", 100, "CA", "C", 109);      // runs past the end
    afIns(out, b, "10M", 100, "A", "C", 99);        // before the start
    afIns(out, b, "10M", 100, "A", "C", 110);       // after the end
    afIns(out, b, "10M", 100, "GA", "G", 99);       // the zeroth-base deletion (delSize 1)
    afIns(out, b, "10M", 100, "GACG", "G", 99);     // the zeroth-base deletion (delSize 3)
    afIns(out, b, "10M", 100, "G" + b, "G", 99);    // delSize = length
    afIns(out, b, "10M", 100, "GA" + b, "G", 99);   // delSize > length
    afIns(out, b, "10M", 100, "GA", "GAT", 99);     // an insertion at start - 1 (not the special case)
    afIns(out, b, "4M2D6M", 100, "A", "C", 105);    // inside a deletion
    afIns(out, b, "4M2D6M", 100, "G", "C", 106);    // after the deletion
    afIns(out, b, "3M2I5M", 100, "T", "A", 103);    // after an insertion
    afIns(out, b, "10M", 100, "TGCAAC", "T", 104);  // deletion to the last base
    afIns(out, b, "10M", 100, "TGCAACA", "T", 104); // one past
}

void writeFilter() throws Exception {
    afCaptureOn();
    var out = new ArrayList<String>();
    afHandCases(out);
    afRandomCases(out);
    afHmer(out);
    afInsCases(out);
    Files.write(Paths.get(OUT_DIR + "flow_allele_filter.tsv"), out);
    System.out.println("flow_allele_filter.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// Section "frd" (plan 3c-1b): DRAGENGenotypesModel(false, true, 2, 0, null).calculateLikelihoods,
// as HaplotypeCallerGenotypingEngine builds it under --apply-frd, on hand-built
// AlleleLikelihoods<GATKRead, Allele> (one sample "S", contig "1"). Each case's reads get their
// likelihoods, then filterPoorlyModeledEvidence(r -> -100.0) moves the reads whose best likelihood
// is below -100 to the filtered evidence (the disqualified reads). Each event of a case then runs,
// in turn, on that one object, as HCGE's event loop does: marginalize(mapping) (sharing the
// filtered list), retainEvidence(HCGE's private softUnclippedReadOverlapsInterval(read, window),
// by reflection), setVariantCallingSubsetUsed(window), and the genotype likelihoods. The baseline
// is GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods (protected, by reflection).
//
// -> crates/rgatk-hc/tests/data/flow_frd.tsv (Rust side: crates/rgatk-hc/tests/flow_frd.rs):
//   phredmq\t<mq>\t<bits|ERR ...>  DRAGENMappingQualityReadTransformer
//                                  .mapMappingQualityToPhredLikelihoodScore(mq), mq = 0..257
//   pred\t<start>\t<cigar>\t<winStart>\t<winEnd>\t<soft>\t<overlaps>
//                                  softUnclippedReadOverlapsInterval(read, window) and
//                                  window.overlaps(read), true/false
//   dcase\t<case>\t<ploidy>\t<alleles>    alleles ','-joined, the reference marked '*'
//   dread\t<case>\t<name>\t<F|R>\t<start>\t<cigar>\t<mq>\t<quals>   quals unsigned, ','-joined;
//                                  bases are all 'A' (read length = the cigar's)
//   dvals\t<case>\t<rows>          per allele the reads' bits ','-joined, rows ';'-joined
//   dfilt\t<case>\t<names>         the filtered evidence after filterPoorlyModeledEvidence
//   devent\t<case>\t<k>\t<mapping>\t<winStart>\t<winEnd>\t<reads>\t<filtered>\t<baseline>\t<gls>
//       mapping: per new allele the old indexes ','-joined, ';'-joined (the new allele is the
//       old allele of its first index); reads/filtered: names after retainEvidence ('-' if
//       none); baseline/gls: bits ','-joined (or ERR ...)
//   dnonref\t<case>\t<k>\t<bits>  plan 3c-2: a case whose alleles end with <NON_REF> holds
//       likelihoods for the other (concrete) alleles only (dvals has their rows, mappings index
//       them); each event, after retainEvidence, gets addNonReferenceAllele(NON_REF_ALLELE), as
//       HaplotypeCallerGenotypingEngine does under -ERC GVCF, and this row (written just before
//       the event's devent row) holds the <NON_REF> row it filled, per retained read ','-joined
//       ('-' if none). The event's baseline and GLs then include <NON_REF>.
import htsjdk.samtools.util.Locatable;
import org.broadinstitute.hellbender.tools.walkers.genotyper.DRAGENGenotypesModel;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeLikelihoodCalculator;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypingData;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypingLikelihoods;
import org.broadinstitute.hellbender.tools.walkers.genotyper.HomogeneousPloidyModel;
import org.broadinstitute.hellbender.transformers.DRAGENMappingQualityReadTransformer;

SAMFileHeader FRD_HEADER = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000000);
double FRD_DISQ = -100.0;
double NINF = Double.NEGATIVE_INFINITY;

HaplotypeCallerGenotypingEngine frdEngine() {
    var a = new HaplotypeCallerArgumentCollection();
    a.flowMode = HaplotypeCallerArgumentCollection.FlowMode.ADVANCED;
    a.applyFRD = true;
    return new HaplotypeCallerGenotypingEngine(a, new IndexedSampleList("S"), false, false);
}

HaplotypeCallerGenotypingEngine FRD_ENGINE;
Method FRD_SOFT;
Method FRD_BASELINE;

void frdReflect() throws Exception {
    FRD_ENGINE = frdEngine();
    FRD_SOFT = HaplotypeCallerGenotypingEngine.class.getDeclaredMethod("softUnclippedReadOverlapsInterval",
            GATKRead.class, Locatable.class);
    FRD_SOFT.setAccessible(true);
    FRD_BASELINE = GenotypeLikelihoodCalculator.class.getDeclaredMethod("computeLog10GenotypeLikelihoods",
            int.class, LikelihoodMatrix.class);
    FRD_BASELINE.setAccessible(true);
}

boolean frdSoft(GATKRead r, SimpleInterval w) {
    try { return (Boolean) FRD_SOFT.invoke(FRD_ENGINE, r, w); }
    catch (Exception e) { throw new RuntimeException(e); }
}

int frdReadLen(String cigar) { return TextCigarCodec.decode(cigar).getReadLength(); }

// quals: one value per base (q[i % q.length])
GATKRead frdRead(String name, boolean rev, int start, String cigar, int mq, int... q) {
    int n = frdReadLen(cigar);
    byte[] bases = new byte[n];
    byte[] quals = new byte[n];
    for (int i = 0; i < n; i++) { bases[i] = 'A'; quals[i] = (byte) q[i % q.length]; }
    GATKRead r = ArtificialReadUtils.createArtificialRead(FRD_HEADER, name, 0, start, bases, quals, cigar);
    r.setIsReverseStrand(rev);
    r.setMappingQuality(mq);
    return r;
}

String frdBits(double[] v) {
    var s = new ArrayList<String>();
    for (double d : v) s.add(hex(d));
    return String.join(",", s);
}

String frdNames(List<GATKRead> reads) {
    if (reads.isEmpty()) return "-";
    var s = new ArrayList<String>();
    for (GATKRead r : reads) s.add(r.getName());
    return String.join(",", s);
}

String frdAlleleText(Allele a) { return a.getBaseString() + (a.isReference() ? "*" : ""); }

// One case: alleles (the reference first, marked '*'), reads, vals[allele][read], events as
// {mapping, winStart, winEnd} (mapping as in the file).
void frdCase(List<String> out, String name, int ploidy, String alleleSpec, List<GATKRead> reads,
             double[][] vals, String[][] events) {
    var alleles = new ArrayList<Allele>();
    for (String a : alleleSpec.split(","))
        alleles.add(Allele.create(a.replace("*", ""), a.endsWith("*")));
    // a last <NON_REF> is added per event (addNonReferenceAllele); the likelihoods are the others'
    boolean nonRef = alleleSpec.endsWith(",<NON_REF>");
    if (nonRef) alleles.remove(alleles.size() - 1);
    out.add("dcase\t" + name + "\t" + ploidy + "\t" + alleleSpec);
    for (GATKRead r : reads) {
        var q = new ArrayList<String>();
        for (byte b : r.getBaseQualities()) q.add(String.valueOf(b & 0xff));
        out.add("dread\t" + name + "\t" + r.getName() + "\t" + (r.isReverseStrand() ? "R" : "F") + "\t"
                + r.getStart() + "\t" + r.getCigar() + "\t" + r.getMappingQuality() + "\t" + String.join(",", q));
    }
    Map<String, List<GATKRead>> evidence = new HashMap<>();
    evidence.put("S", new ArrayList<>(reads));
    var lk = new AlleleLikelihoods<GATKRead, Allele>(new IndexedSampleList("S"), new IndexedAlleleList<>(alleles), evidence);
    var rows = new ArrayList<String>();
    for (int a = 0; a < alleles.size(); a++) {
        var cells = new ArrayList<String>();
        for (int r = 0; r < reads.size(); r++) {
            lk.sampleMatrix(0).set(a, r, vals[a][r]);
            cells.add(hex(vals[a][r]));
        }
        rows.add(String.join(",", cells));
    }
    out.add("dvals\t" + name + "\t" + String.join(";", rows));
    lk.filterPoorlyModeledEvidence(r -> FRD_DISQ);
    out.add("dfilt\t" + name + "\t" + frdNames(lk.filteredSampleEvidence(0)));
    for (int k = 0; k < events.length; k++) {
        String mapping = events[k][0];
        int ws = Integer.parseInt(events[k][1]);
        int we = Integer.parseInt(events[k][2]);
        Map<Allele, List<Allele>> m = new LinkedHashMap<>();
        for (String part : mapping.split(";")) {
            var olds = new ArrayList<Allele>();
            for (String i : part.split(",")) olds.add(alleles.get(Integer.parseInt(i)));
            m.put(olds.get(0), olds);
        }
        String prefix = "devent\t" + name + "\t" + k + "\t" + mapping + "\t" + ws + "\t" + we + "\t";
        AlleleLikelihoods<GATKRead, Allele> ev = lk.marginalize(m);
        var win = new SimpleInterval("1", ws, we);
        ev.retainEvidence(r -> frdSoft(r, win));
        ev.setVariantCallingSubsetUsed(win);
        if (nonRef) {
            ev.addNonReferenceAllele(Allele.NON_REF_ALLELE);
            int nr = ev.indexOfAllele(Allele.NON_REF_ALLELE);
            var cells = new ArrayList<String>();
            for (int r = 0; r < ev.sampleEvidenceCount(0); r++) cells.add(hex(ev.sampleMatrix(0).get(nr, r)));
            out.add("dnonref\t" + name + "\t" + k + "\t" + (cells.isEmpty() ? "-" : String.join(",", cells)));
        }
        String head = prefix + frdNames(ev.sampleEvidence(0)) + "\t" + frdNames(ev.filteredSampleEvidence(0)) + "\t";
        String baseline;
        try {
            baseline = frdBits((double[]) FRD_BASELINE.invoke(null, ploidy, ev.sampleMatrix(0)));
        } catch (Exception x) {
            baseline = ucErr(x);
        }
        String gls;
        try {
            var model = new DRAGENGenotypesModel(false, true, 2, 0, null);
            var data = new GenotypingData<>(new HomogeneousPloidyModel(new IndexedSampleList("S"), ploidy), ev);
            GenotypingLikelihoods<Allele> g = model.calculateLikelihoods(ev, data, null, 0, null);
            gls = frdBits(g.sampleLikelihoods(0).getAsVector());
        } catch (RuntimeException x) {
            gls = ucErr(x);
        }
        out.add(head + baseline + "\t" + gls);
    }
}

String[][] frdOne(int ws, int we, int nAlleles) {
    var idx = new ArrayList<String>();
    for (int a = 0; a < nAlleles; a++) idx.add(String.valueOf(a));
    return new String[][] {{String.join(";", idx), String.valueOf(ws), String.valueOf(we)}};
}

// vals for reads that support allele sup[r] (-1 = disqualified): the supported allele `hi`, the
// others `lo`, a disqualified read -500 everywhere.
double[][] frdVals(int nAlleles, int[] sup, double hi, double lo) {
    double[][] v = new double[nAlleles][sup.length];
    for (int r = 0; r < sup.length; r++)
        for (int a = 0; a < nAlleles; a++)
            v[a][r] = sup[r] < 0 ? -500.0 - r : (a == sup[r] ? hi - 0.01 * r : lo - 0.37 * r);
    return v;
}

void frdHandCases(List<String> out) {
    // basic: soft clips, hard clips, every MQ class, an offset -1 read (soft range reaches the
    // window, the base does not), a soft-clip-only overlap, a read dropped by the soft predicate,
    // disqualified reads near and far
    for (int ploidy : new int[] {2, 1}) {
        var reads = List.of(
            frdRead("f1", false, 90, "20M", 60, 30),
            frdRead("f2", false, 85, "3S20M", 19, 25, 31),
            frdRead("f3", false, 95, "2H10M", 1, 30),
            frdRead("f4", false, 80, "21M", 255, 20, 40),
            frdRead("r1", true, 92, "15M5S", 60, 33),
            frdRead("r2", true, 99, "10M", 0, 12),
            frdRead("r3", true, 88, "13M", 60, 30),
            frdRead("x1", false, 103, "4S10M", 30, 30),
            frdRead("x2", true, 80, "18M3S", 45, 30),
            frdRead("x3", false, 80, "17M", 60, 30),
            frdRead("d1", false, 90, "20M", 45, 30),
            frdRead("d2", true, 95, "10M", 5, 30),
            frdRead("d3", false, 200, "10M", 7, 30));
        int[] sup = {1, 1, 0, 0, 0, 1, 0, 1, 0, 0, -1, -1, -1};
        frdCase(out, "basic" + ploidy, ploidy, "A*,C", reads, frdVals(2, sup, -0.3, -12.0), frdOne(98, 102, 2));
    }
    // only disqualified reverse reads: the reverse model has 0/0 (NaN beta), never consumed;
    // the disqualified reads still give thresholds (MQ 0 gives 0.0 for the reference)
    for (int ploidy : new int[] {2, 1}) {
        var reads = List.of(
            frdRead("f1", false, 90, "20M", 60, 30),
            frdRead("f2", false, 91, "20M", 60, 31),
            frdRead("f3", false, 92, "20M", 60, 32),
            frdRead("f4", false, 93, "20M", 60, 33),
            frdRead("f5", false, 94, "20M", 1, 34),
            frdRead("f6", false, 95, "20M", 1, 35),
            frdRead("d1", true, 90, "20M", 3, 30),
            frdRead("d2", true, 91, "20M", 33, 30),
            frdRead("d3", true, 92, "20M", 70, 30),
            frdRead("d4", true, 93, "20M", 0, 30));
        int[] sup = {0, 0, 0, 0, 1, 1, -1, -1, -1, -1};
        frdCase(out, "only_disqualified_reverse" + ploidy, ploidy, "A*,C", reads, frdVals(2, sup, -0.1, -10.0), frdOne(98, 102, 2));
    }
    // the shared filtered list shrinks event by event: dB (MQ 0) is disqualified, fails event 0's
    // window and so is gone by event 1, which it overlaps. A disqualified read's critical value
    // can change a GL only where no scored read bounds it: here dB's 0.0 (MQ 0, the reference as
    // the foreign allele) makes FRD's all-excluded value, the hom-alt reads summed in feather-end
    // order (-1.0), beat the baseline summed in matrix order (-1.0000000000000002).
    // shared_list_fresh runs event 1 alone, dB still in the list. dA (disqualified, overlapping
    // both events) stays in the list throughout.
    {
        var reads = List.of(
            frdRead("r0", false, 95, "50M", 60, 30),
            frdRead("r1", false, 96, "50M", 60, 30),
            frdRead("r2", false, 90, "50M", 60, 30),
            frdRead("dA", true, 95, "40M", 60, 30),
            frdRead("dB", false, 120, "15M", 0, 30));
        double[][] v = {
            {-10.0, -10.0, -10.0, -500.0, -500.0},
            {-1e-16, -1e-16, -1.0, -500.0, -500.0},
            {-1e-16, -1e-16, -1.0, -500.0, -500.0}};
        String[][] two = {{"0;1", "98", "102"}, {"0;2", "128", "132"}};
        String[][] second = {{"0;2", "128", "132"}};
        for (int ploidy : new int[] {2, 1}) {
            frdCase(out, "shared_list_shrinks" + ploidy, ploidy, "A*,C,T", reads, v, two);
            frdCase(out, "shared_list_fresh" + ploidy, ploidy, "A*,C,T", reads, v, second);
        }
    }
    // multi-allelic, an indel allele among them
    for (int ploidy : new int[] {2, 1}) {
        var reads = List.of(
            frdRead("m1", false, 90, "20M", 60, 30),
            frdRead("m2", true, 91, "2S18M", 19, 30, 20),
            frdRead("m3", false, 92, "20M", 1, 30),
            frdRead("m4", true, 93, "1H20M", 0, 30),
            frdRead("m5", false, 94, "20M", 255, 30),
            frdRead("m6", true, 95, "20M", 30, 30),
            frdRead("m7", false, 96, "20M", 31, 30),
            frdRead("m8", true, 97, "20M", 99, 30),
            frdRead("m9", false, 85, "5M2D15M", 100, 30),
            frdRead("dq", true, 90, "20M", 2, 30));
        int[] sup = {0, 1, 2, 2, 0, 1, 2, 0, 1, -1};
        frdCase(out, "multi" + ploidy, ploidy, "A*,C,AT", reads, frdVals(3, sup, -0.2, -9.0), frdOne(98, 102, 3));
    }
    // ties: equal feather ends broken by BQ, a BQ above 127 (a negative byte), offsets -1
    {
        var reads = List.of(
            frdRead("t1", false, 90, "20M", 60, 30),
            frdRead("t2", false, 90, "20M", 59, 200),
            frdRead("t3", false, 90, "20M", 61, 10),
            frdRead("t4", true, 90, "20M", 60, 30),
            frdRead("t5", true, 90, "20M", 20, 130),
            frdRead("t6", true, 90, "20M", 10, 5),
            frdRead("t7", false, 101, "1S10M", 60, 30),
            frdRead("t8", false, 102, "10M", 60, 30),
            frdRead("t9", true, 80, "19M", 60, 30));
        int[] sup = {0, 1, 0, 1, 0, 1, 1, 0, 1};
        frdCase(out, "ties", 2, "A*,G", reads, frdVals(2, sup, -0.4, -7.5), frdOne(98, 102, 2));
    }
    // -Infinity likelihoods
    {
        var reads = List.of(
            frdRead("i1", false, 90, "20M", 60, 30),
            frdRead("i2", true, 90, "20M", 5, 30),
            frdRead("i3", false, 90, "20M", 1, 30),
            frdRead("i4", true, 90, "20M", 0, 30));
        double[][] v = {{-0.1, NINF, NINF, -3.0}, {NINF, -0.2, NINF, -1.0}};
        frdCase(out, "neg_inf2", 2, "A*,C", reads, v, frdOne(98, 102, 2));
        frdCase(out, "neg_inf1", 1, "A*,C", reads, v, frdOne(98, 102, 2));
    }
    // a scored read at -Infinity for both the foreign and the homozygous allele: its ratio term
    // is NaN, so beta is Java's Math.min(NaN, 0.5) = NaN (the read's own -Infinity hides it)
    {
        var reads = List.of(
            frdRead("n1", false, 90, "20M", 60, 30),
            frdRead("n2", true, 91, "20M", 1, 30),
            frdRead("n3", false, 92, "20M", 19, 30),
            frdRead("n4", true, 93, "20M", 45, 30));
        double[][] v = {{NINF, -0.2, -3.0, -0.1}, {NINF, -4.0, -0.3, -2.0}, {-0.1, -6.0, -0.5, -5.0}};
        frdCase(out, "nan_beta2", 2, "A*,C,G", reads, v, frdOne(98, 102, 3));
        frdCase(out, "nan_beta1", 1, "A*,C,G", reads, v, frdOne(98, 102, 3));
        // a NaN foreign likelihood with a finite homozygous one: beta NaN reaches the sum
        double NAN = Double.NaN;
        double[][] w = {{NAN, -0.2, -3.0, -0.1}, {-0.4, -4.0, -0.3, -2.0}, {-0.1, -6.0, NAN, -5.0}};
        frdCase(out, "nan_lik2", 2, "A*,C,G", reads, w, frdOne(98, 102, 3));
        frdCase(out, "nan_lik1", 1, "A*,C,G", reads, w, frdOne(98, 102, 3));
        // forward reads only, one critical value: the forward and both-strand models are NaN at
        // the reference as foreign allele, so hom-alt keeps its baseline
        var fwd = List.of(
            frdRead("f1", false, 90, "20M", 60, 30),
            frdRead("f2", false, 91, "20M", 60, 30),
            frdRead("f3", false, 92, "20M", 60, 30));
        double[][] x = {{NAN, -0.1, -0.1}, {-5.0, -8.0, -8.0}};
        frdCase(out, "nan_fwd2", 2, "A*,C", fwd, x, frdOne(98, 102, 2));
        frdCase(out, "nan_fwd1", 1, "A*,C", fwd, x, frdOne(98, 102, 2));
    }
    // every read disqualified; no reads at all
    {
        var reads = List.of(
            frdRead("d1", false, 90, "20M", 0, 30),
            frdRead("d2", true, 90, "20M", 40, 30));
        frdCase(out, "all_disqualified", 2, "A*,C", reads, frdVals(2, new int[] {-1, -1}, 0, 0), frdOne(98, 102, 2));
        frdCase(out, "no_reads", 2, "A*,C", List.of(), new double[][] {{}, {}}, frdOne(98, 102, 2));
    }
}

int[] FRD_MQS = {0, 1, 2, 19, 20, 29, 30, 31, 45, 59, 60, 61, 99, 100, 101, 150, 199, 200, 201, 254, 255};
String[] FRD_ALLELES = {"C", "G", "T", "AC", "ACG"};

String frdRandomCigar(Random rnd) {
    StringBuilder c = new StringBuilder();
    if (rnd.nextInt(5) == 0) c.append(1 + rnd.nextInt(3)).append('H');
    if (rnd.nextInt(3) == 0) c.append(1 + rnd.nextInt(5)).append('S');
    int k = rnd.nextInt(4);
    if (k == 0) {
        c.append(3 + rnd.nextInt(15)).append('M').append(1 + rnd.nextInt(3)).append('D').append(3 + rnd.nextInt(15)).append('M');
    } else if (k == 1) {
        c.append(3 + rnd.nextInt(15)).append('M').append(1 + rnd.nextInt(3)).append('I').append(3 + rnd.nextInt(15)).append('M');
    } else {
        c.append(5 + rnd.nextInt(30)).append('M');
    }
    if (rnd.nextInt(3) == 0) c.append(1 + rnd.nextInt(5)).append('S');
    if (rnd.nextInt(5) == 0) c.append(1 + rnd.nextInt(3)).append('H');
    return c.toString();
}

void frdRandomCases(List<String> out) {
    var rnd = new Random(20261212);
    for (int c = 0; c < 80; c++) {
        int ploidy = 1 + rnd.nextInt(2);
        int nAlleles = 2 + rnd.nextInt(3);
        var spec = new ArrayList<String>();
        spec.add("A*");
        var pool = new ArrayList<>(Arrays.asList(FRD_ALLELES));
        Collections.shuffle(pool, rnd);
        for (int a = 1; a < nAlleles; a++) spec.add(pool.get(a - 1));
        int nReads = rnd.nextInt(26);
        var reads = new ArrayList<GATKRead>();
        double[][] v = new double[nAlleles][nReads];
        for (int r = 0; r < nReads; r++) {
            int nq = 1 + rnd.nextInt(3);
            int[] q = new int[nq];
            for (int i = 0; i < nq; i++) q[i] = rnd.nextInt(20) == 0 ? 128 + rnd.nextInt(100) : rnd.nextInt(45);
            reads.add(frdRead("q" + r, rnd.nextBoolean(), 75 + rnd.nextInt(32), frdRandomCigar(rnd),
                    FRD_MQS[rnd.nextInt(FRD_MQS.length)], q));
            boolean disq = rnd.nextInt(5) == 0;
            int sup = rnd.nextInt(nAlleles);
            for (int a = 0; a < nAlleles; a++) {
                double x;
                if (disq) x = -200.0 - 50 * rnd.nextDouble();
                else if (a == sup) x = -rnd.nextDouble();
                else if (rnd.nextInt(25) == 0) x = NINF;
                else x = -20.0 * rnd.nextDouble();
                v[a][r] = x;
            }
        }
        String[][] events;
        if (nAlleles >= 3 && rnd.nextBoolean()) {
            String rest = "";
            for (int a = 2; a < nAlleles; a++) rest += ";" + a;
            int w2 = 98 + rnd.nextInt(10);
            events = new String[][] {{"0;1", "98", "102"}, {"0" + rest, String.valueOf(w2), String.valueOf(w2 + 4)}};
        } else {
            events = frdOne(98, 102, nAlleles);
        }
        frdCase(out, "rnd" + c, ploidy, String.join(",", spec), reads, v, events);
    }
}

void frdPhred(List<String> out) {
    for (int mq = 0; mq <= 257; mq++) {
        String v;
        try { v = hex(DRAGENMappingQualityReadTransformer.mapMappingQualityToPhredLikelihoodScore(mq)); }
        catch (RuntimeException x) { v = ucErr(x); }
        out.add("phredmq\t" + mq + "\t" + v);
    }
}

void frdPred(List<String> out) {
    String[] cigars = {"10M", "3S10M", "10M3S", "2H3S10M3S2H", "5S", "2H10M", "4M3D4M", "4M3I4M", "1S1M1S"};
    for (String cigar : cigars)
        for (int start = 85; start <= 106; start++) {
            GATKRead r = frdRead("p", false, start, cigar, 60, 30);
            var w = new SimpleInterval("1", 98, 102);
            out.add("pred\t" + start + "\t" + cigar + "\t98\t102\t" + frdSoft(r, w) + "\t" + w.overlaps(r));
        }
}

// plan 3c-2 Task 4: <NON_REF> as the last allele (-ERC GVCF), FRD treating it as a full allele:
// biallelic, multi-allelic (one event and two on one object) and only REF,<NON_REF> (its row NaN:
// at most one concrete allele), at ploidy 2 and 1, with disqualified reads; concrete likelihoods
// tied (<NON_REF> = the best) and -Infinity; then random cases.
void frdNonRefCases(List<String> out) {
    for (int ploidy : new int[] {2, 1}) {
        var reads = List.of(
            frdRead("f1", false, 90, "20M", 60, 30),
            frdRead("f2", false, 85, "3S20M", 19, 25, 31),
            frdRead("f3", false, 95, "2H10M", 1, 30),
            frdRead("f4", false, 80, "21M", 255, 20, 40),
            frdRead("r1", true, 92, "15M5S", 60, 33),
            frdRead("r2", true, 99, "10M", 0, 12),
            frdRead("r3", true, 88, "13M", 60, 30),
            frdRead("x1", false, 103, "4S10M", 30, 30),
            frdRead("x2", true, 80, "18M3S", 45, 30),
            frdRead("d1", false, 90, "20M", 45, 30),
            frdRead("d2", true, 95, "10M", 5, 30),
            frdRead("d3", false, 200, "10M", 7, 30));
        int[] sup = {1, 1, 0, 0, 0, 1, 0, 1, 0, -1, -1, -1};
        frdCase(out, "nonref_bi" + ploidy, ploidy, "A*,C,<NON_REF>", reads,
                frdVals(2, sup, -0.3, -12.0), frdOne(98, 102, 2));
        int[] refSup = {0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1};
        frdCase(out, "nonref_refonly" + ploidy, ploidy, "A*,<NON_REF>", reads,
                frdVals(1, refSup, -0.3, -12.0), frdOne(98, 102, 1));
    }
    for (int ploidy : new int[] {2, 1}) {
        var reads = List.of(
            frdRead("m1", false, 90, "20M", 60, 30),
            frdRead("m2", true, 91, "2S18M", 19, 30, 20),
            frdRead("m3", false, 92, "20M", 1, 30),
            frdRead("m4", true, 93, "1H20M", 0, 30),
            frdRead("m5", false, 94, "20M", 255, 30),
            frdRead("m6", true, 95, "20M", 30, 30),
            frdRead("m7", false, 96, "20M", 31, 30),
            frdRead("m8", true, 97, "20M", 99, 30),
            frdRead("m9", false, 85, "5M2D15M", 100, 30),
            frdRead("dq", true, 90, "20M", 2, 30),
            frdRead("dr", false, 94, "20M", 60, 30));
        int[] sup = {0, 1, 2, 2, 0, 1, 2, 0, 1, -1, -1};
        frdCase(out, "nonref_multi" + ploidy, ploidy, "A*,C,AT,<NON_REF>", reads,
                frdVals(3, sup, -0.2, -9.0), frdOne(98, 102, 3));
        String[][] two = {{"0;1", "98", "102"}, {"0;2", "99", "103"}};
        frdCase(out, "nonref_two" + ploidy, ploidy, "A*,C,AT,<NON_REF>", reads,
                frdVals(3, sup, -0.2, -9.0), two);
    }
    {
        var reads = List.of(
            frdRead("t1", false, 90, "20M", 60, 30),
            frdRead("t2", true, 91, "20M", 20, 30),
            frdRead("t3", false, 92, "20M", 1, 30),
            frdRead("t4", true, 93, "20M", 0, 30),
            frdRead("t5", false, 94, "20M", 60, 30),
            frdRead("dt", true, 90, "20M", 40, 30));
        double[][] v = {{-0.5, -0.5, -1.0, NINF, -0.2, -300.0}, {-0.5, -2.0, -1.0, -0.1, NINF, -400.0},
                        {-0.5, -4.0, -1.0, NINF, -3.0, -500.0}};
        for (int ploidy : new int[] {2, 1})
            frdCase(out, "nonref_ties" + ploidy, ploidy, "A*,C,G,<NON_REF>", reads, v, frdOne(98, 102, 3));
    }
}

void frdNonRefRandomCases(List<String> out) {
    var rnd = new Random(20261213);
    for (int c = 0; c < 40; c++) {
        int ploidy = 1 + rnd.nextInt(2);
        int nAlleles = 1 + rnd.nextInt(4);
        var spec = new ArrayList<String>();
        spec.add("A*");
        var pool = new ArrayList<>(Arrays.asList(FRD_ALLELES));
        Collections.shuffle(pool, rnd);
        for (int a = 1; a < nAlleles; a++) spec.add(pool.get(a - 1));
        spec.add("<NON_REF>");
        int nReads = rnd.nextInt(26);
        var reads = new ArrayList<GATKRead>();
        double[][] v = new double[nAlleles][nReads];
        for (int r = 0; r < nReads; r++) {
            int nq = 1 + rnd.nextInt(3);
            int[] q = new int[nq];
            for (int i = 0; i < nq; i++) q[i] = rnd.nextInt(20) == 0 ? 128 + rnd.nextInt(100) : rnd.nextInt(45);
            reads.add(frdRead("q" + r, rnd.nextBoolean(), 75 + rnd.nextInt(32), frdRandomCigar(rnd),
                    FRD_MQS[rnd.nextInt(FRD_MQS.length)], q));
            boolean disq = rnd.nextInt(5) == 0;
            int sup = rnd.nextInt(nAlleles);
            for (int a = 0; a < nAlleles; a++) {
                double x;
                if (disq) x = -200.0 - 50 * rnd.nextDouble();
                else if (a == sup) x = -rnd.nextDouble();
                else if (rnd.nextInt(25) == 0) x = NINF;
                else if (a > 0 && rnd.nextInt(8) == 0) x = v[0][r];
                else x = -20.0 * rnd.nextDouble();
                v[a][r] = x;
            }
        }
        String[][] events;
        if (nAlleles >= 3 && rnd.nextBoolean()) {
            String rest = "";
            for (int a = 2; a < nAlleles; a++) rest += ";" + a;
            int w2 = 98 + rnd.nextInt(10);
            events = new String[][] {{"0;1", "98", "102"}, {"0" + rest, String.valueOf(w2), String.valueOf(w2 + 4)}};
        } else {
            events = frdOne(98, 102, nAlleles);
        }
        frdCase(out, "nonref_rnd" + c, ploidy, String.join(",", spec), reads, v, events);
    }
}

void writeFrd() throws Exception {
    frdReflect();
    var out = new ArrayList<String>();
    frdPhred(out);
    frdPred(out);
    frdHandCases(out);
    frdRandomCases(out);
    frdNonRefCases(out);
    frdNonRefRandomCases(out);
    Files.write(Paths.get(OUT_DIR + "flow_frd.tsv"), out);
    System.out.println("flow_frd.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// legacy: FlowBasedRead's vestigial kr and ti paths (plan 3c-1b Task 10)
// ---------------------------------------------------------------------------------------------
// Reads without tp, built as section "reads" builds its reads: SAM lines parsed against
// FLOW_HEADER, then new FlowBasedRead(record, "TGCA", mc, new FlowBasedArgumentCollection()) at
// each mc of RD_MCS (kr_fwd and ti_fwd also at mc 0, -1 and -2). kr reads follow
// readVestigialFlowMatrixFromKR (the key in the synthesis direction, flipped for a reverse read
// and clipped by the CIGAR's hard clips in applyAlignment), ti reads readVestigialFlowMatrixFromTI.
// The cases: hand-made reads (lgCases: both strands, hard and soft clips, every array type of
// kr/kh/kf/kd and ti, kr with ti or tp, edge values, errors), then every LG_FIXTURE_STEP-th read of
// tests/fixtures/hc/flow/flow_legacy_{kr,ti,mixed}.sam (scripts/oracle/make-hc-flow-fixtures.py)
// at mc 12 (without clip rows), its RNAME made 1 and its name prefixed by the fixture's.
//
// -> crates/rgatk-hc/tests/data/flow_legacy_reads.tsv (Rust side: crates/rgatk-hc/tests/flow_read.rs):
//   the rows of flow_reads.tsv (header, read, new, align, clip; <state>, <probs> and ERR as
//   there), except that an align row may be ERR too (then the clip rows repeat that error), and
//   that the clip rows are written at a read's first mc only.
import htsjdk.samtools.util.SequenceUtil;

// 37: not a multiple of flow_legacy_mixed's 4-format cycle, so every format is sampled.
int LG_FIXTURE_STEP = 37;

int[] lgKey(String bases) { return FlowBasedKeyCodec.baseArrayToKey(bases.getBytes(), "TGCA"); }
String lgRc(String bases) { return SequenceUtil.reverseComplement(bases); }
String lgArr(String tag, String type, int[] v) {
    if (type.equals("H")) {
        StringBuilder h = new StringBuilder(tag + ":H:");
        for (int x : v) h.append(String.format("%02X", x & 0xff));
        return h.toString();
    }
    return tag + ":B:" + type + "," + rdInts(v);
}

// The sparse kh/kf/kd of a key: density% of the flows get an hmer other than the call (one
// more, or one less when the call is not 0) at a phred of 8..30.
int[][] lgSparse(FlowGen g, int[] key, int density) {
    var kh = new ArrayList<Integer>(); var kf = new ArrayList<Integer>(); var kd = new ArrayList<Integer>();
    for (int f = 0; f < key.length; f++) {
        if (g.nextInt(100) >= density) continue;
        int k = key[f];
        kh.add(k > 0 && g.nextInt(2) == 0 ? k - 1 : k + 1); kf.add(f); kd.add(8 + g.nextInt(23));
    }
    int[][] r = new int[3][kh.size()];
    for (int i = 0; i < kh.size(); i++) { r[0][i] = kh.get(i); r[1][i] = kf.get(i); r[2][i] = kd.get(i); }
    return r;
}

// kr of `full` (the read's bases before its hard clips, reference direction; reverse-complemented
// for a reverse read) with its sparse matrix, in the types given (null type: the tag left out).
String[] lgKr(FlowGen g, String full, boolean rev, String krT, String khT, String kfT, String kdT) {
    int[] key = lgKey(rev ? lgRc(full) : full);
    int[][] s = lgSparse(g, key, 25);
    var t = new ArrayList<String>();
    t.add(lgArr("kr", krT, key));
    if (khT != null) t.add(lgArr("kh", khT, s[0]));
    if (kfT != null) t.add(lgArr("kf", kfT, s[1]));
    if (kdT != null) t.add(lgArr("kd", kdT, s[2]));
    return t.toArray(new String[0]);
}

// Qualities for ti reads: half 40 (no error reported), the rest 2..39.
int[] lgQuals(FlowGen g, int n) {
    int[] q = new int[n];
    for (int i = 0; i < n; i++) q[i] = g.nextInt(2) == 0 ? 40 : 2 + g.nextInt(38);
    return q;
}
int[] lgTi(FlowGen g, int n) { int[] t = new int[n]; for (int i = 0; i < n; i++) t[i] = g.nextInt(2); return t; }
String[] lgCat(String[] a, String... b) {
    String[] r = Arrays.copyOf(a, a.length + b.length);
    System.arraycopy(b, 0, r, a.length, b.length);
    return r;
}

String[][] lgCases() {
    var g = new FlowGen(0x9E3779B97F4A7C15L ^ 0x1E6A);
    var cs = new ArrayList<String[]>();
    java.util.function.BiConsumer<String, String> add = (n, l) -> cs.add(new String[] {n, l});
    // kr: both strands; hard clips (kr covers the clipped bases); soft clips
    { String b = rdBases(g, 60, 'T'); add.accept("kr_fwd", rdLine("kr_fwd", 0, 1000, "60M", b, rdQuals(g, 60, "hi"), lgKr(g, b, false, "c", "c", "C", "c"))); }
    { String b = rdBases(g, 60, 'G'); add.accept("kr_rev", rdLine("kr_rev", 16, 1000, "60M", b, rdQuals(g, 60, "hi"), lgKr(g, b, true, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 55, 'T'); add.accept("kr_hclip_left", rdLine("kr_hclip_left", 0, 1200, "5H50M", f.substring(5), rdQuals(g, 50, "hi"), lgKr(g, f, false, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 54, 'C'); add.accept("kr_hclip_right_rev", rdLine("kr_hclip_right_rev", 16, 1200, "50M4H", f.substring(0, 50), rdQuals(g, 50, "hi"), lgKr(g, f, true, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 50, 'A'); add.accept("kr_hclip_both", rdLine("kr_hclip_both", 0, 1200, "3H45M2H", f.substring(3, 48), rdQuals(g, 45, "hi"), lgKr(g, f, false, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 50, 'T'); add.accept("kr_hclip_both_rev", rdLine("kr_hclip_both_rev", 16, 1200, "3H45M2H", f.substring(3, 48), rdQuals(g, 45, "hi"), lgKr(g, f, true, "c", "c", "C", "c"))); }
    { String b = rdBases(g, 47, 'G'); add.accept("kr_sclip_rev", rdLine("kr_sclip_rev", 16, 1300, "4S40M3S", b, rdQuals(g, 47, "hi"), lgKr(g, b, true, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 47, 'T'); add.accept("kr_hs_clip", rdLine("kr_hs_clip", 0, 1300, "2H3S36M5S1H", f.substring(2, 46), rdQuals(g, 44, "hi"), lgKr(g, f, false, "c", "c", "C", "c"))); }
    { String f = rdBases(g, 47, 'A'); add.accept("kr_hs_clip_rev", rdLine("kr_hs_clip_rev", 16, 1300, "2H3S36M5S1H", f.substring(2, 46), rdQuals(g, 44, "hi"), lgKr(g, f, true, "c", "c", "C", "c"))); }
    // the CIGAR's hard clip longer than kr's bases: applyAlignment's "Weird read clip"
    { String f = rdBases(g, 25, 'T'); add.accept("kr_hclip_big", rdLine("kr_hclip_big", 0, 1400, "30H20M", rdBases(g, 20, 'T'), rdQuals(g, 20, "hi"), lgKr(g, f, false, "c", "c", "C", "c"))); }
    // array types: kr/kh/kf/kd as B:C, B:s, B:S, B:i, B:I, H; values past a signed byte
    { String b = rdBases(g, 40, 'T'); add.accept("kr_types_a", rdLine("kr_types_a", 0, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, false, "C", "C", "c", "C"))); }
    { String b = rdBases(g, 40, 'G'); add.accept("kr_types_b", rdLine("kr_types_b", 16, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, true, "s", "s", "s", "s"))); }
    { String b = rdBases(g, 40, 'C'); add.accept("kr_types_c", rdLine("kr_types_c", 0, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, false, "S", "S", "S", "S"))); }
    { String b = rdBases(g, 40, 'A'); add.accept("kr_types_d", rdLine("kr_types_d", 16, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, true, "i", "i", "i", "i"))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_types_e", rdLine("kr_types_e", 0, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, false, "I", "I", "I", "I"))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_types_hex", rdLine("kr_types_hex", 16, 1500, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, true, "H", "H", "H", "H"))); }
    // kf past 127 as B:c (negative, & 0xff), kh 200 and -1 (& 0xff: above mc), kd 200 as B:C
    // (signed: -56, not quantized, a probability above 1)
    { String b = rdBases(g, 120, 'T'); int[] key = lgKey(b);
      int n = key.length; int[] kh = {key[n - 1] + 1, 200, -1, 0, 13, 19, 25};
      int[] kf = {n - 1, 5, 6, n - 2, n - 3, n - 4, 2};
      int[] kd = {12, 200, 20, 30, 15, 17, 25};
      add.accept("kr_wide", rdLine("kr_wide", 0, 1600, "120M", b, rdQuals(g, 120, "hi"), lgArr("kr", "c", key), lgArr("kh", "i", kh),
          "kf:B:c," + rdInts(Arrays.stream(kf).map(x -> (byte) x).toArray()), lgArr("kd", "C", kd))); }
    // kd edges: 0 and negative (not quantized), 1, 2, 59..61, 120, 127, -128; repeated cells
    { String b = rdBases(g, 40, 'T'); int[] key = lgKey(b);
      int[] kd = {0, -3, 1, 2, 59, 60, 61, 120, 127, -128, 10, 30};
      int[] kf = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 3, 3};
      int[] kh = new int[kd.length];
      for (int i = 0; i < kh.length; i++) kh[i] = key[kf[i]] + 1;
      kh[11] = key[3];
      add.accept("kr_kd_edges", rdLine("kr_kd_edges", 0, 1700, "40M", b, rdQuals(g, 40, "hi"), lgArr("kr", "c", key), lgArr("kh", "c", kh), lgArr("kf", "c", kf), lgArr("kd", "c", kd))); }
    // kr alone (no kh/kf/kd); kr without qualities; long hmers (calls above mc)
    { String b = rdBases(g, 40, 'A'); add.accept("kr_only", rdLine("kr_only", 0, 1800, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, false, "c", null, null, null))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_no_qual", rdLine("kr_no_qual", 16, 1800, "40M", b, null, lgKr(g, b, true, "c", "c", "C", "c"))); }
    { String b = "TT" + "G".repeat(16) + "C".repeat(25) + "AT"; add.accept("kr_poly", rdLine("kr_poly", 0, 1800, "45M", b, rdQuals(g, 45, "hi"), lgKr(g, b, false, "c", "c", "C", "c"))); }
    { String b = "A".repeat(14) + rdBases(g, 30, 'G'); add.accept("kr_poly_rev", rdLine("kr_poly_rev", 16, 1800, "44M", b, rdQuals(g, 44, "hi"), lgKr(g, b, true, "c", "c", "C", "c"))); }
    // kr with ti (the base format: applyAlignment does not clip the CIGAR's hard clips), kr with
    // tp (the tp path), unmapped (forward and reverse), paired, a kr of other bases than SEQ
    { String f = rdBases(g, 50, 'T'); add.accept("kr_ti", rdLine("kr_ti", 16, 1900, "5H45M", f.substring(5), rdQuals(g, 45, "hi"), lgCat(lgKr(g, f, true, "c", "c", "C", "c"), lgArr("ti", "c", lgTi(g, 45))))); }
    { String b = rdBases(g, 50, 'G'); add.accept("kr_tp", rdLine("kr_tp", 16, 1900, "50M", b, rdQuals(g, 50, "hi"), lgCat(lgKr(g, b, true, "c", "c", "C", "c"), rdBc("tp", rdTp(g, 50, 30, new int[] {-1, 1}))))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_unmapped", rdLine("kr_unmapped", 4, 0, "*", b, rdQuals(g, 40, "hi"), lgKr(g, b, false, "c", "c", "C", "c"))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_unmapped_rev", rdLine("kr_unmapped_rev", 20, 0, "*", b, rdQuals(g, 40, "hi"), lgKr(g, b, true, "c", "c", "C", "c"))); }
    { String b = rdBases(g, 40, 'C'); add.accept("kr_paired", rdLine("kr_paired", 83, 2000, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, b, true, "c", "c", "C", "c"))); }
    { String b = rdBases(g, 40, 'T'); add.accept("kr_other", rdLine("kr_other", 0, 2000, "40M", b, rdQuals(g, 40, "hi"), lgKr(g, rdBases(g, 46, 'G'), false, "c", "c", "C", "c"))); }
    // ti: both strands, hard and soft clips, B:C (a value past a signed byte), H, q 0-1, long
    // hmers, N bases, unmapped, with kh/kf/kd (ignored)
    { String b = rdBases(g, 60, 'T'); add.accept("ti_fwd", rdLine("ti_fwd", 0, 3000, "60M", b, lgQuals(g, 60), lgArr("ti", "c", lgTi(g, 60)))); }
    { String b = rdBases(g, 60, 'A'); add.accept("ti_rev", rdLine("ti_rev", 16, 3000, "60M", b, lgQuals(g, 60), lgArr("ti", "c", lgTi(g, 60)))); }
    { String b = rdBases(g, 50, 'T'); add.accept("ti_hclip", rdLine("ti_hclip", 16, 3100, "5H50M2H", b, lgQuals(g, 50), lgArr("ti", "c", lgTi(g, 50)))); }
    { String b = rdBases(g, 50, 'G'); add.accept("ti_hclip_fwd", rdLine("ti_hclip_fwd", 0, 3100, "3H50M", b, lgQuals(g, 50), lgArr("ti", "c", lgTi(g, 50)))); }
    { String b = rdBases(g, 47, 'C'); add.accept("ti_sclip", rdLine("ti_sclip", 0, 3200, "4S40M3S", b, lgQuals(g, 47), lgArr("ti", "c", lgTi(g, 47)))); }
    { String b = rdBases(g, 40, 'T'); int[] t = lgTi(g, 40); t[0] = 200; t[3] = 255; add.accept("ti_unsigned", rdLine("ti_unsigned", 0, 3300, "40M", b, lgQuals(g, 40), lgArr("ti", "C", t))); }
    { String b = rdBases(g, 40, 'A'); add.accept("ti_hex", rdLine("ti_hex", 16, 3300, "40M", b, lgQuals(g, 40), lgArr("ti", "H", lgTi(g, 40)))); }
    { String b = rdBases(g, 40, 'T'); int[] q = lgQuals(g, 40); for (int i = 0; i < 40; i += 3) q[i] = i % 2; add.accept("ti_q01", rdLine("ti_q01", 0, 3400, "40M", b, q, lgArr("ti", "c", lgTi(g, 40)))); }
    { String b = "T" + "G".repeat(15) + "CC" + "A".repeat(21) + "T"; int[] q = lgQuals(g, b.length()); q[1] = 20; q[18] = 25;
      add.accept("ti_poly", rdLine("ti_poly", 0, 3500, b.length() + "M", b, q, lgArr("ti", "c", lgTi(g, b.length())))); }
    { StringBuilder b = new StringBuilder(rdBases(g, 40, 'T')); b.setCharAt(5, 'N'); b.setCharAt(20, 'N');
      add.accept("ti_n_bases", rdLine("ti_n_bases", 0, 3600, "40M", b.toString(), lgQuals(g, 40), lgArr("ti", "c", lgTi(g, 40)))); }
    { String b = rdBases(g, 40, 'G'); add.accept("ti_unmapped", rdLine("ti_unmapped", 4, 0, "*", b, lgQuals(g, 40), lgArr("ti", "c", lgTi(g, 40)))); }
    { String b = rdBases(g, 40, 'T'); int[] key = lgKey(b); int[][] s = lgSparse(g, key, 30);
      add.accept("ti_sparse", rdLine("ti_sparse", 0, 3700, "40M", b, lgQuals(g, 40), lgArr("ti", "c", lgTi(g, 40)), lgArr("kh", "c", s[0]), lgArr("kf", "C", s[1]), lgArr("kd", "c", s[2]))); }
    // errors
    { String b = rdBases(g, 30, 'T'); int[] q = rdQuals(g, 30, "hi"); int[] key = lgKey(b); int n = key.length;
      int[][] s = lgSparse(g, key, 40); int m = s[0].length;
      add.accept("err_kr_string", rdLine("err_kr_string", 0, 4000, "30M", b, q, "kr:Z:abc"));
      add.accept("err_kr_int", rdLine("err_kr_int", 0, 4000, "30M", b, q, "kr:i:3"));
      add.accept("err_kr_float", rdLine("err_kr_float", 0, 4000, "30M", b, q, "kr:B:f,1,0,2"));
      add.accept("err_kh_string", rdLine("err_kh_string", 0, 4000, "30M", b, q, lgArr("kr", "c", key), "kh:Z:x", lgArr("kf", "C", s[1]), lgArr("kd", "c", s[2])));
      add.accept("err_kf_float", rdLine("err_kf_float", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), "kf:B:f,1.5", lgArr("kd", "c", s[2])));
      add.accept("err_kd_char", rdLine("err_kd_char", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "C", s[1]), "kd:A:x"));
      int[] kfr = s[1].clone(); kfr[m - 1] = n;
      add.accept("err_kf_range", rdLine("err_kf_range", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "C", kfr), lgArr("kd", "c", s[2])));
      int[] kfn = s[1].clone(); kfn[0] = -1;
      add.accept("err_kf_neg", rdLine("err_kf_neg", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "s", kfn), lgArr("kd", "c", s[2])));
      add.accept("err_kf_short", rdLine("err_kf_short", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "C", Arrays.copyOf(s[1], m - 1)), lgArr("kd", "c", s[2])));
      add.accept("err_kd_short", rdLine("err_kd_short", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "C", s[1]), lgArr("kd", "c", Arrays.copyOf(s[2], m - 1))));
      add.accept("err_kd_missing", rdLine("err_kd_missing", 0, 4000, "30M", b, q, lgArr("kr", "c", key), lgArr("kh", "c", s[0]), lgArr("kf", "C", s[1])));
      add.accept("err_kr_all_clipped", rdLine("err_kr_all_clipped", 0, 4000, "4H30S", b, q, lgArr("kr", "c", key)));
      int[] lq = lgQuals(g, 30); lq[29] = 20; int[] t = lgTi(g, 30);
      String bt = b.substring(0, 29) + (b.charAt(28) == 'T' ? 'G' : 'T');
      add.accept("err_ti_short", rdLine("err_ti_short", 0, 4000, "30M", bt, lq, lgArr("ti", "c", Arrays.copyOf(t, 29))));
      add.accept("err_ti_short_type", rdLine("err_ti_short_type", 0, 4000, "30M", b, lq, lgArr("ti", "s", t)));
      add.accept("err_ti_string", rdLine("err_ti_string", 0, 4000, "30M", b, lq, "ti:Z:abc"));
      add.accept("err_ti_int", rdLine("err_ti_int", 0, 4000, "30M", b, lq, "ti:i:1"));
      add.accept("err_ti_no_qual", rdLine("err_ti_no_qual", 0, 4000, "30M", b, null, lgArr("ti", "c", t)));
      add.accept("err_ti_bad_base", rdLine("err_ti_bad_base", 0, 4000, "30M", b.substring(0, 7) + "R" + b.substring(8), lq, lgArr("ti", "c", t)));
    }
    return cs.toArray(new String[0][]);
}

// Every LG_FIXTURE_STEP-th read of the three legacy VCF fixtures, RNAME 1, named <fixture>.<read>.
String[][] lgFixtureCases() throws Exception {
    var cs = new ArrayList<String[]>();
    for (String fx : new String[] {"kr", "ti", "mixed"}) {
        int n = 0;
        for (String l : Files.readAllLines(Paths.get("tests/fixtures/hc/flow/flow_legacy_" + fx + ".sam"))) {
            if (l.startsWith("@")) continue;
            if (n++ % LG_FIXTURE_STEP != 0) continue;
            String[] f = l.split("\t");
            f[0] = fx + "." + f[0];
            f[2] = "1";
            cs.add(new String[] {f[0], String.join("\t", f)});
        }
    }
    return cs.toArray(new String[0][]);
}

void lgRows(List<String> out, String name, String line, int[] mcs, boolean withClips) {
    out.add("read\t" + name + "\t" + line);
    for (int mc : mcs) {
        boolean clips = withClips && mc == mcs[0];
        FlowBasedRead r;
        try { r = rdRead(line, mc); }
        catch (RuntimeException e) { out.add("new\t" + name + "\t" + mc + "\t" + rdErr(e)); continue; }
        try {
            out.add("new\t" + name + "\t" + mc + "\t" + rdState(r));
            r.applyAlignment();
            out.add("align\t" + name + "\t" + mc + "\t" + rdState(r) + "|" + rdProbs(r));
        } catch (RuntimeException e) { out.add("align\t" + name + "\t" + mc + "\t" + rdErr(e)); }
        catch (Exception e) { throw new RuntimeException(e); }
        int n = r.getLength();
        int[][] pairs = {{0, 0}, {1 + n / 7, 2 + n / 9}, {n / 3, Math.max(0, n - n / 3 - 10)}, {n / 3, Math.max(0, n - n / 3 - 9)}, {0, 1 + n / 5}, {3, 0}};
        for (int[] p : clips ? pairs : new int[0][]) {
            String s;
            try {
                FlowBasedRead x = rdRead(line, mc);
                x.applyAlignment();
                x.applyBaseClipping(p[0], p[1], true);
                s = rdState(x);
            } catch (RuntimeException e) { s = rdErr(e); }
            catch (Exception e) { throw new RuntimeException(e); }
            out.add("clip\t" + name + "\t" + mc + "\t" + p[0] + "\t" + p[1] + "\t" + s);
        }
    }
}

void writeLegacy() throws Exception {
    var out = new ArrayList<String>();
    for (String h : FLOW_HEADER) out.add("header\t" + h);
    for (String[] c : lgCases()) {
        int[] mcs = c[0].equals("kr_fwd") || c[0].equals("ti_fwd") ? new int[] {12, 20, 0, -1, -2} : RD_MCS;
        lgRows(out, c[0], c[1], mcs, true);
    }
    for (String[] c : lgFixtureCases()) lgRows(out, c[0], c[1], new int[] {12}, false);
    Files.write(Paths.get(OUT_DIR + "flow_legacy_reads.tsv"), out);
    System.out.println("flow_legacy_reads.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// Section "refmodel" (plan 3c-2 Task 2): ReferenceConfidenceModel with the flow flags
// ---------------------------------------------------------------------------------------------
// The model is built as HaplotypeCallerEngine.java:310-317 builds it, once per flag pair:
//   new ReferenceConfidenceModel(samples, FLOW_HDR, 10, 0, (byte) 30, useSoftClippedBases, flowBased)
// at (useSoftClippedBases, flowBased) = (true, false) ("normal") and (false, true) ("flow"), and
// run as referenceModelForNoVariation runs it (HaplotypeCallerEngine.java:1078-1104), minus
// finalizeRegion and the read filters: region = new AssemblyRegion(span, padded, true, FLOW_HDR)
// with the case's reads (in start order), refHaplotype = createReferenceHaplotype(region, padded
// reference, padded), readLikelihoods = createDummyStratifiedReadMap, then
// calculateRefConfidence(refHap, List.of(refHap), padded, region, readLikelihoods,
// HomogeneousPloidyModel(ploidy), List.of()) at ploidy 1 and 2. Every run parses the reads afresh
// (an exception leaves the indel-informativeness cache on them).
//
// The reads are SAM lines on contig 1 of RM_REF (rmLine), parsed by FLOW_PARSER. os/oe are set
// explicitly, as finalizeRegion's revert would set them (Integer), unless the case says otherwise.
// After parsing, the SEQ text is set back as the read's bases (htsjdk's SAMLineParser upper-cases
// it; a BAM read cannot hold a lower-case base, so del_next_lower is unit-level only), and the
// qualities listed in "ZQ:Z:<offset>:<qual>,..." are set (values above 93).
//
// -> crates/rgatk-hc/tests/data/flow_refmodel.tsv (Rust side: crates/rgatk-hc/tests/flow_refmodel.rs):
//   header\t<SAM header line>                           FLOW_HEADER
//   ref\t<bases>                                        contig 1 from position 1
//   case\t<case>\t<span start>\t<span end>\t<padded start>\t<padded end>
//   read\t<case>\t<SAM line>                            the case's reads, in order
//   site\t<case>\t<normal|flow>\t<ploidy>\t<pos>\t<ref>\t<AD>\t<DP>\t<GQ>\t<PL>
//                                                        one per returned VariantContext, in order
//   exc\t<case>\t<normal|flow>\t<ploidy>\t<class>: <message>   calculateRefConfidence threw
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;

String RM_REF = "TGACGTCAAAAAGTCCAGAGTACGNATGCTTGCAGGCATCTGAC";

// A read on RM_REF starting at `start`: its bases follow the reference along `cigar` (inserted
// bases 'T'), then `sub` ("<offset>:<base>,...") replaces bases; its qualities are 30 except as
// `q` says ("<offset>:<qual>,..." or "*:<qual>" for all), qualities above 93 going to ZQ. `tags`
// null gives os:i:<start> and oe:i:<end>; otherwise `tags` (tab-separated, maybe "") is used.
String rmLine(String name, int start, String cigar, String sub, String q, String tags) {
    Cigar c = TextCigarCodec.decode(cigar);
    StringBuilder b = new StringBuilder();
    int pos = start;
    for (CigarElement e : c.getCigarElements()) {
        for (int i = 0; i < e.getLength(); i++) {
            if (e.getOperator() == CigarOperator.I) b.append('T');
            else if (e.getOperator().consumesReadBases()) { b.append(RM_REF.charAt(pos - 1)); pos++; }
            else pos++;
        }
    }
    int end = pos - 1;
    char[] bases = b.toString().toCharArray();
    if (!sub.isEmpty()) for (String s : sub.split(",")) { String[] p = s.split(":"); bases[Integer.parseInt(p[0])] = p[1].charAt(0); }
    int[] quals = new int[bases.length];
    Arrays.fill(quals, 30);
    if (!q.isEmpty()) for (String s : q.split(",")) {
        String[] p = s.split(":");
        if (p[0].equals("*")) Arrays.fill(quals, Integer.parseInt(p[1]));
        else quals[Integer.parseInt(p[0])] = Integer.parseInt(p[1]);
    }
    StringBuilder qs = new StringBuilder();
    StringJoiner zq = new StringJoiner(",");
    for (int i = 0; i < quals.length; i++) {
        if (quals[i] > 93) { qs.append('~'); zq.add(i + ":" + quals[i]); }
        else qs.append((char) (quals[i] + 33));
    }
    String t = tags == null ? "os:i:" + start + "\toe:i:" + end : tags;
    String line = name + "\t0\t1\t" + start + "\t60\t" + cigar + "\t*\t0\t0\t" + new String(bases) + "\t" + qs + "\tRG:Z:rg1";
    if (!t.isEmpty()) line += "\t" + t;
    if (zq.length() > 0) line += "\tZQ:Z:" + zq;
    return line;
}

GATKRead rmParse(String line) {
    SAMRecord rec = FLOW_PARSER.parseLine(line);
    rec.setReadBases(line.split("\t")[9].getBytes());
    Object zq = rec.getAttribute("ZQ");
    if (zq != null) {
        byte[] q = rec.getBaseQualities().clone();
        for (String e : ((String) zq).split(",")) {
            String[] p = e.split(":");
            q[Integer.parseInt(p[0])] = (byte) Integer.parseInt(p[1]);
        }
        rec.setBaseQualities(q);
    }
    return new SAMRecordToGATKReadAdapter(rec);
}

class RmCase {
    String name; int[] span; int[] padded; List<String> reads = new ArrayList<>();
    RmCase(String name, int s, int e, int ps, int pe) { this.name = name; span = new int[] {s, e}; padded = new int[] {ps, pe}; }
    RmCase r(String n, int start, String cigar, String sub, String q, String tags) { reads.add(rmLine(n, start, cigar, sub, q, tags)); return this; }
    RmCase r(String n, int start, String cigar, String sub, String q) { return r(n, start, cigar, sub, q, null); }
}

// RM_REF: C at 7, the A run 8-12, G at 13; C A G A G at 16-20; G N A at 24-26; G C T T at 28-31,
// G C A G at 32-35.
List<RmCase> rmCases() {
    var cs = new ArrayList<RmCase>();
    // A left-aligned 1D in the A run: the next read base (offset 6, position 9) is A = refBase.
    for (String[] v : new String[][] {{"del_next_equal_q25", "25"}, {"del_q6", "6"}, {"del_q7", "7"}})
        cs.add(new RmCase(v[0], 5, 15, 1, 20)
            .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "").r("ref3", 2, "16M", "", "")
            .r("del1", 2, "6M1D9M", "", "6:" + v[1]).r("del2", 2, "6M1D9M", "", "6:" + v[1]));
    // C at 29 deleted (next T), C A at 33-34 deleted (next G): 30.
    cs.add(new RmCase("del_non_hmer", 27, 38, 22, 44)
        .r("ref1", 26, "14M", "", "").r("ref2", 26, "14M", "", "")
        .r("del1", 26, "3M1D10M", "", "3:20").r("del2", 26, "7M2D5M", "", "7:20"));
    // The A run's last A deleted (next G): 30; one left-aligned read for contrast.
    cs.add(new RmCase("del_right_aligned", 5, 15, 1, 20)
        .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "")
        .r("right1", 2, "10M1D5M", "", "10:20").r("right2", 2, "10M1D5M", "", "10:20")
        .r("left", 2, "6M1D9M", "", "6:20"));
    // D then I: the next base is the first inserted base (offset 6).
    cs.add(new RmCase("del_then_ins", 5, 15, 1, 20)
        .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "")
        .r("di_equal", 2, "6M1D2I8M", "6:A,7:C", "6:15,7:40")
        .r("di_differ", 2, "6M1D2I8M", "6:G,7:A", "6:15,7:40")
        .r("di_low", 2, "6M1D2I8M", "6:A,7:A", "6:5,7:40")
        .r("d2i_equal", 2, "6M2D1I7M", "6:A", "6:11"));
    // I then D: the deletion's offset is the last inserted base; the next base follows the D.
    cs.add(new RmCase("ins_then_del", 5, 15, 1, 20)
        .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "")
        .r("id_equal", 2, "6M2I1D8M", "6:C,7:A", "6:40,7:40,8:12")
        .r("id_differ", 2, "6M2I1D8M", "6:A,7:A,8:T", "6:40,7:40,8:12")
        .r("id_low", 2, "6M1I1D9M", "6:A", "6:40,7:3"));
    // Every deleted locus compares its own reference base with the same next read base.
    cs.add(new RmCase("multi_base_del", 6, 22, 1, 26)
        .r("ref1", 2, "22M", "", "").r("ref2", 2, "22M", "", "")
        .r("del3", 2, "6M3D7M", "", "6:18").r("del4", 2, "6M4D5M", "", "6:8")
        .r("del2", 12, "5M2D6M", "", "5:20"));
    // Q200 is Java's -56: the flow deletion is skipped.
    cs.add(new RmCase("del_next_q200", 5, 15, 1, 20)
        .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "")
        .r("del1", 2, "6M1D9M", "", "6:200").r("del2", 2, "6M1D9M", "", "6:200"));
    // A lower-case next base never equals refBase.
    cs.add(new RmCase("del_next_lower", 5, 15, 1, 20)
        .r("ref1", 2, "16M", "", "").r("ref2", 2, "16M", "", "")
        .r("lower", 2, "6M1D9M", "6:a", "6:25").r("upper", 2, "6M1D9M", "", "6:25"));
    // N as the next base: unequal to A, equal to the reference's N at 25.
    cs.add(new RmCase("del_next_n", 5, 30, 1, 34)
        .r("ref1", 2, "30M", "", "").r("ref2", 2, "30M", "", "")
        .r("n_vs_a", 2, "6M1D9M", "6:N", "6:25")
        .r("n_vs_n", 20, "5M1D7M", "5:N", "5:22").r("a_vs_n", 20, "5M1D7M", "", "5:22"));
    // Tails of quality 2..9: 7-9 counted, <= 6 skipped, whatever the model's flags.
    cs.add(new RmCase("tails_q2_9", 2, 17, 1, 20)
        .r("head", 2, "16M", "", "0:2,1:3,2:4,3:5,4:6,5:7,6:8,7:9")
        .r("tail", 2, "16M", "", "8:9,9:8,10:7,11:6,12:5,13:4,14:3,15:2")
        .r("head_alt", 2, "16M", "0:A,1:T,2:G,3:A,4:T,5:A,6:G,7:C", "0:2,1:3,2:4,3:5,4:6,5:7,6:8,7:9")
        .r("plain", 2, "16M", "", ""));
    // os/oe inside the read (reverted soft clips, mismatching): flow skips the loci outside.
    cs.add(new RmCase("os_inside", 2, 17, 1, 20)
        .r("clipped", 2, "16M", "0:A,1:A,2:T,13:A,14:A,15:T", "", "os:i:5\toe:i:14")
        .r("plain", 2, "16M", "", "")
        .r("wide", 2, "16M", "", "", "os:i:1\toe:i:20"));
    // The loci os-1, os, oe, oe+1 (5, 6, 12, 13), all mismatching in "edges"; a deletion at os-1.
    cs.add(new RmCase("os_boundaries", 5, 13, 1, 20)
        .r("edges", 2, "16M", "3:A,4:A,10:C,11:C", "", "os:i:6\toe:i:12")
        .r("plain", 2, "16M", "", "")
        .r("del_at_os_minus_1", 2, "3M1D12M", "", "", "os:i:6\toe:i:17"));
    // No os: flow throws at the first element past the quality skip.
    cs.add(new RmCase("os_missing", 5, 15, 1, 20)
        .r("plain", 2, "16M", "", "").r("untagged", 2, "16M", "", "", ""));
    // No os, but every element skipped on quality first (a base, and a deletion in flow).
    cs.add(new RmCase("os_missing_qual_skip", 5, 15, 1, 20)
        .r("plain", 2, "16M", "", "").r("low", 2, "16M", "", "*:2", "")
        .r("low_del", 2, "6M1D9M", "", "*:2", ""));
    // os past every locus of the read: the os skip comes first, so the missing oe is never read.
    cs.add(new RmCase("oe_missing_after_start_skip", 2, 17, 1, 20)
        .r("plain", 2, "16M", "", "").r("os_only", 2, "10M", "", "", "os:i:30"));
    // os at 5 with no oe: loci 2-4 skip on os, locus 5 reads oe and throws.
    cs.add(new RmCase("oe_missing", 2, 17, 1, 20)
        .r("plain", 2, "16M", "", "").r("os_only", 2, "10M", "", "", "os:i:5"));
    return cs;
}

String rmJoin(int[] v) { return rdInts(v); }

void writeRefmodel() throws Exception {
    var out = new ArrayList<String>();
    for (String h : FLOW_HEADER) out.add("header\t" + h);
    out.add("ref\t" + RM_REF);
    SampleList samples = new IndexedSampleList("S");
    for (RmCase c : rmCases()) {
        out.add("case\t" + c.name + "\t" + c.span[0] + "\t" + c.span[1] + "\t" + c.padded[0] + "\t" + c.padded[1]);
        for (String l : c.reads) out.add("read\t" + c.name + "\t" + l);
        var spanIv = new SimpleInterval("1", c.span[0], c.span[1]);
        var paddedIv = new SimpleInterval("1", c.padded[0], c.padded[1]);
        byte[] refBases = RM_REF.substring(c.padded[0] - 1, c.padded[1]).getBytes();
        for (boolean flow : new boolean[] {false, true}) {
            var model = new ReferenceConfidenceModel(samples, FLOW_HDR, 10, 0, (byte) 30, !flow, flow);
            for (int ploidy = 1; ploidy <= 2; ploidy++) {
                String run = c.name + "\t" + (flow ? "flow" : "normal") + "\t" + ploidy;
                var region = new AssemblyRegion(spanIv, paddedIv, true, FLOW_HDR);
                for (String l : c.reads) region.add(rmParse(l));
                Haplotype refHap = ReferenceConfidenceModel.createReferenceHaplotype(region, refBases, paddedIv);
                var lk = AssemblyBasedCallerUtils.createDummyStratifiedReadMap(refHap, samples, FLOW_HDR, region);
                List<VariantContext> vcs;
                try {
                    vcs = model.calculateRefConfidence(refHap, List.of(refHap), paddedIv, region, lk, new HomogeneousPloidyModel(samples, ploidy), List.of());
                } catch (RuntimeException e) {
                    out.add("exc\t" + run + "\t" + e.getClass().getName() + ": " + e.getMessage());
                    continue;
                }
                for (VariantContext vc : vcs) {
                    Genotype g = vc.getGenotype(0);
                    out.add("site\t" + run + "\t" + vc.getStart() + "\t" + vc.getReference().getBaseString() + "\t"
                            + rmJoin(g.getAD()) + "\t" + g.getDP() + "\t" + g.getGQ() + "\t" + rmJoin(g.getPL()));
                }
            }
        }
    }
    Files.write(Paths.get(OUT_DIR + "flow_refmodel.tsv"), out);
    System.out.println("flow_refmodel.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------------------------
// FLOW_FIXTURE_SECTIONS (comma-separated: quality, clipping, pruner, reads, engine, uncollapse, filter, frd, legacy, refmodel) runs only
// those sections; unset, every section runs.
String SECTIONS_ENV = System.getenv("FLOW_FIXTURE_SECTIONS");
Set<String> SECTIONS = SECTIONS_ENV == null ? null : new HashSet<>(Arrays.asList(SECTIONS_ENV.split(",")));
boolean runs(String section) { return SECTIONS == null || SECTIONS.contains(section); }
Files.createDirectories(Paths.get(OUT_DIR));
if (runs("quality")) writeQuality();
if (runs("clipping")) { writeClipping(); writeFinalizeFlow(); }
if (runs("pruner")) writePruner();
if (runs("reads")) writeReads();
if (runs("engine")) writeEngine();
if (runs("uncollapse")) writeUncollapse();
if (runs("filter")) writeFilter();
if (runs("frd")) writeFrd();
if (runs("legacy")) writeLegacy();
if (runs("refmodel")) writeRefmodel();
/exit
