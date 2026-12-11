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
// Driver
// ---------------------------------------------------------------------------------------------
Files.createDirectories(Paths.get(OUT_DIR));
writeQuality();
writeClipping();
writeFinalizeFlow();
/exit
