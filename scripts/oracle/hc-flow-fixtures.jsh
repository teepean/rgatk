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
import java.nio.file.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.NaturalLogUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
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
// Driver
// ---------------------------------------------------------------------------------------------
Files.createDirectories(Paths.get(OUT_DIR));
writeQuality();
/exit
