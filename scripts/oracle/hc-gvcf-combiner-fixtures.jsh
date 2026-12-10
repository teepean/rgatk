// Generates the GVCF block-combiner goldens for crates/rgatk-hc (tests/golden/hc/gvcf/combiner/<case>.vcf)
// from tests/fixtures/hc/gvcf_combiner_cases.txt: GATK 4.6.2.0's real GVCFWriter (GVCFBlockCombiner,
// HomRefBlock) over an in-memory VariantContextWriter that encodes every record with htsjdk's
// VCFEncoder (allowMissingFieldsInHeader false, outputTrailingFormatFields false, as VCFWriter).
//
// Per case the golden holds:
//   "#partition <lo> <hi>" for each GQ partition, in GVCFBlockCombiner.parsePartitions order (read
//     from the combiner's RangeMap);
//   every record line the writer emits (add() for each item, then close());
//   "#error <message>" when the writer cannot be built or an item fails. A band list error is
//     rendered as HaplotypeCallerEngine.makeVCFWriter renders it:
//     new CommandLineException.BadArgumentValue("GQBands", "are malformed: " + e.getMessage());
//     any other exception's getMessage() is written as is.
//
// The VCF header is tests/golden/hc/gvcf/header.p2.wgse.txt (written by
// scripts/oracle/make-hc-gvcf-cases.sh --headers) with its contig lines replaced by chr1
// (20000000) and chr2 (1000000), its GVCFBlock lines dropped and its sample named S; a fresh one
// per case (the writer adds its band lines to it). Items: see the fixture file.
//
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Xmx6g -J-Duser.language=en -J-Duser.country=US \
//     -R-Xmx6g -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-gvcf-combiner-fixtures.jsh
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.broadinstitute.hellbender.relocated.com.google.common.collect.Range;
import org.broadinstitute.hellbender.relocated.com.google.common.collect.RangeMap;
import htsjdk.tribble.readers.LineIteratorImpl;
import htsjdk.tribble.readers.SynchronousLineReader;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.*;
import org.broadinstitute.barclay.argparser.CommandLineException;
import org.broadinstitute.hellbender.utils.variant.writers.GVCFWriter;

final Path CASES = Paths.get("tests/fixtures/hc/gvcf_combiner_cases.txt");
final Path HEADER = Paths.get("tests/golden/hc/gvcf/header.p2.wgse.txt");
final Path OUT = Paths.get("tests/golden/hc/gvcf/combiner");

String headerText() throws IOException {
    StringBuilder sb = new StringBuilder();
    for (String l : Files.readAllLines(HEADER)) {
        if (l.startsWith("##contig=") || l.startsWith("##GVCFBlock")) continue;
        if (l.startsWith("##source=")) {
            sb.append("##contig=<ID=chr1,length=20000000>\n");
            sb.append("##contig=<ID=chr2,length=1000000>\n");
        }
        if (l.startsWith("#CHROM")) {
            l = l.substring(0, l.lastIndexOf('\t')) + "\tS";
        }
        sb.append(l).append('\n');
    }
    return sb.toString();
}

class MemWriter implements VariantContextWriter {
    final StringBuilder out;
    VCFEncoder encoder;
    MemWriter(StringBuilder out) { this.out = out; }
    public void writeHeader(VCFHeader header) { encoder = new VCFEncoder(header, false, false); }
    public void setHeader(VCFHeader header) { encoder = new VCFEncoder(header, false, false); }
    public void close() {}
    public boolean checkError() { return false; }
    public void add(VariantContext vc) { out.append(encoder.encode(vc)).append('\n'); }
}

int[] ints(String s) {
    return Arrays.stream(s.split(",")).mapToInt(Integer::parseInt).toArray();
}

VariantContext site(String contig, int pos, String refBase, int ploidy, int[] pl, int gq, int dp) {
    Allele ref = Allele.create(refBase, true);
    VariantContextBuilder vcb = new VariantContextBuilder("HC", contig, pos, pos, Arrays.asList(ref, Allele.NON_REF_ALLELE));
    GenotypeBuilder gb = new GenotypeBuilder("S", Collections.nCopies(ploidy, ref));
    gb.PL(pl).GQ(gq).DP(dp);
    return vcb.genotypes(gb.make()).make();
}

List<Integer> DEFAULT_BANDS = new ArrayList<>();
for (int i = 1; i <= 60; i++) DEFAULT_BANDS.add(i);
DEFAULT_BANDS.add(70); DEFAULT_BANDS.add(80); DEFAULT_BANDS.add(90); DEFAULT_BANDS.add(99);

@SuppressWarnings("unchecked")
void writePartitions(GVCFWriter w, StringBuilder out) throws Exception {
    Field cf = GVCFWriter.class.getDeclaredField("gvcfBlockCombiner");
    cf.setAccessible(true);
    Object combiner = cf.get(w);
    Field pf = combiner.getClass().getDeclaredField("gqPartitions");
    pf.setAccessible(true);
    RangeMap<Integer, Range<Integer>> parts = (RangeMap<Integer, Range<Integer>>) pf.get(combiner);
    for (Range<Integer> r : parts.asMapOfRanges().keySet()) {
        out.append("#partition ").append(r.lowerEndpoint()).append(' ').append(r.upperEndpoint()).append('\n');
    }
}

void runCase(String name, List<String> lines) throws Exception {
    List<Integer> bands = null;
    boolean floor = false;
    List<String> items = new ArrayList<>();
    for (String l : lines) {
        if (l.startsWith("bands ")) {
            String b = l.substring(6).trim();
            if (b.equals("default")) bands = new ArrayList<>(DEFAULT_BANDS);
            else if (b.equals("-")) bands = new ArrayList<>();
            else bands = Arrays.stream(b.split(",")).map(Integer::valueOf).collect(Collectors.toList());
        } else if (l.startsWith("floor ")) {
            floor = Boolean.parseBoolean(l.substring(6).trim());
        } else {
            items.add(l);
        }
    }
    StringBuilder out = new StringBuilder();
    VCFCodec codec = new VCFCodec();
    VCFHeader header = (VCFHeader) codec.readActualHeader(new LineIteratorImpl(new SynchronousLineReader(new StringReader(headerText()))));
    MemWriter mem = new MemWriter(out);
    GVCFWriter w;
    try {
        w = new GVCFWriter(mem, bands, floor);
    } catch (IllegalArgumentException e) {
        out.append("#error ").append(new CommandLineException.BadArgumentValue("GQBands", "are malformed: " + e.getMessage()).getMessage()).append('\n');
        Files.writeString(OUT.resolve(name + ".vcf"), out.toString());
        System.out.println(name + ": band error");
        return;
    }
    writePartitions(w, out);
    w.writeHeader(header);
    long n = 0;
    try {
        for (String it : items) {
            String[] f = it.trim().split("\\s+");
            switch (f[0]) {
                case "site":
                    w.add(site(f[1], Integer.parseInt(f[2]), f[3], Integer.parseInt(f[4]), ints(f[5]), Integer.parseInt(f[6]), Integer.parseInt(f[7])));
                    n++;
                    break;
                case "run": {
                    int start = Integer.parseInt(f[2]);
                    int count = Integer.parseInt(f[3]);
                    long mul = Long.parseLong(f[8]);
                    long mod = Long.parseLong(f[9]);
                    int[] pl = ints(f[6]);
                    for (int i = 0; i < count; i++) {
                        int dp = (int) ((i * mul) % mod);
                        w.add(site(f[1], start + i, f[4], Integer.parseInt(f[5]), pl.clone(), Integer.parseInt(f[7]), dp));
                        n++;
                    }
                    break;
                }
                case "vcf": {
                    String line = String.join("\t", Arrays.copyOfRange(f, 1, f.length));
                    w.add(codec.decode(line));
                    n++;
                    break;
                }
                default:
                    throw new IllegalStateException("unknown item " + it);
            }
        }
        w.close();
    } catch (RuntimeException e) {
        out.append("#error ").append(e.getMessage()).append('\n');
    }
    Files.writeString(OUT.resolve(name + ".vcf"), out.toString());
    System.out.println(name + ": " + n + " items, " + out.toString().lines().filter(x -> !x.startsWith("#")).count() + " records");
}

Files.createDirectories(OUT);
{
    List<String> all = Files.readAllLines(CASES);
    String name = null;
    List<String> cur = new ArrayList<>();
    all.add("");
    for (String l : all) {
        if (l.startsWith("#")) continue;
        if (l.isBlank()) {
            if (name != null) runCase(name, cur);
            name = null;
            cur = new ArrayList<>();
        } else if (l.startsWith("case ")) {
            name = l.substring(5).trim();
        } else {
            cur.add(l);
        }
    }
}
/exit
