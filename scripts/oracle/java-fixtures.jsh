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
Files.write(Paths.get(outDir + "decimal_format.tsv"), dec);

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
