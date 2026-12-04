// Generates Java-behaviour fixtures for crates/rgatk-java. Run from the repo root:
//   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/java-fixtures.jsh
import java.nio.file.*;
import java.util.*;

String outDir = "crates/rgatk-java/tests/data/";
var fu = new htsjdk.samtools.util.FormatUtil();

// decimal_format.tsv
var dec = new ArrayList<String>();
java.util.function.DoubleConsumer addD = d ->
    dec.add(String.format("%016x", Double.doubleToRawLongBits(d)) + "\t" + fu.format((Object) Double.valueOf(d)));
double[] fixed = {0.0, 1.0, Double.NaN, Double.POSITIVE_INFINITY, 0.5, 1e-7, 5e-7, 1.5e-6, 2.5e-7, 0.1234565, 0.9999995, 0.99999949};
for (double d : fixed) addD.accept(d);
for (int d = 1; d <= 400; d++) for (int n = 0; n <= d; n++) addD.accept((double) n / d);
var rnd = new Random(42);
for (int i = 0; i < 20000; i++) addD.accept(rnd.nextDouble());
double[] extra = {-0.0, -5e-7, -0.5, -0.1234565, Double.NEGATIVE_INFINITY, 1.5, 2.0000005, 123.4567895, 1e6, 12345678.9};
for (double d : extra) addD.accept(d);
Files.write(Paths.get(outDir + "decimal_format.tsv"), dec);

// decimal_format_large.tsv: values >= 2^53, outside the supported domain (documented divergence)
var big = new ArrayList<String>();
for (double d : new double[]{9007199254740993.0, 1e23})
    big.add(String.format("%016x", Double.doubleToRawLongBits(d)) + "\t" + fu.format((Object) Double.valueOf(d)));
Files.write(Paths.get(outDir + "decimal_format_large.tsv"), big);

// Probe (stdout only): ties k*1e-6+5e-7 for k in 0..200000 vs exact-value HALF_DOWN
int probeMismatch = 0;
for (int k = 0; k < 200000; k++) {
    double d = k * 1e-6 + 5e-7;
    var bd = new java.math.BigDecimal(d).setScale(6, java.math.RoundingMode.HALF_DOWN);
    String exact = bd.stripTrailingZeros().toPlainString();
    if (!exact.equals(fu.format((Object) Double.valueOf(d)))) { probeMismatch++; System.out.println("PROBE mismatch " + d + " java=" + fu.format((Object) Double.valueOf(d)) + " exact=" + exact); }
}
System.out.println("PROBE mismatches: " + probeMismatch);

// hash_set_order.tsv
String alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789._-";
var r = new Random(7);
var rows = new ArrayList<String>();
for (int c = 0; c < 300; c++) {
    int n = 1 + r.nextInt(40);
    var seen = new LinkedHashSet<String>();
    while (seen.size() < n) {
        int len = 1 + r.nextInt(20);
        var sb = new StringBuilder();
        for (int i = 0; i < len; i++) sb.append(alphabet.charAt(r.nextInt(alphabet.length())));
        seen.add(sb.toString());
    }
    var list = new ArrayList<String>(seen);
    if (r.nextInt(10) == 0) list.add(r.nextInt(list.size() + 1), null);
    var set = new HashSet<String>();
    for (String s : list) set.add(s);
    var ins = new ArrayList<String>(); for (String s : list) ins.add(s == null ? "\u0000" : s);
    var itr = new ArrayList<String>(); for (String s : set) itr.add(s == null ? "\u0000" : s);
    rows.add(String.join("\u0001", ins) + "\t" + String.join("\u0001", itr));
}
Files.write(Paths.get(outDir + "hash_set_order.tsv"), rows);

// string_hash_code.txt
Files.write(Paths.get(outDir + "string_hash_code.txt"),
    List.of("MarkDuplicates\t" + "MarkDuplicates".hashCode(), "é😀x\t" + "é😀x".hashCode()));
/exit
