// Generates tests/golden/hc/refmodel/<case>.tsv, the reference-confidence model goldens of
// crates/rgatk-hc/tests/refmodel.rs, by running GATK 4.6.2.0's real
// ReferenceConfidenceModel.calculateRefConfidence on the synthetic cases of
// scripts/gen-hc-pileup-fixtures.py (tests/fixtures/hc/refmodel/<case>.sam and <case>.fa).
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-refmodel-fixtures.jsh
//
// Per case, as HaplotypeCallerEngine.referenceModelForNoVariation (HaplotypeCallerEngine.java:
// 1078-1104) drives the model, minus finalizeRegion and the read filters:
//   - the model is built as HaplotypeCallerEngine.java:312-317 builds it with default arguments:
//     new ReferenceConfidenceModel(samples, header, indelSizeToEliminateInRefModel = 10,
//     numRefIfMissing = 0, refModelDelQual = 30, useSoftClippedBases = !false, flowBased = false);
//   - region = new AssemblyRegion(span, padded, true, header) with every read of the SAM (all
//     overlap the padded span, in coordinate order); qualities listed in the read's
//     "ZQ:Z:<offset>:<qual>,..." tag are set on the read first (values above 93);
//   - refHaplotype = ReferenceConfidenceModel.createReferenceHaplotype(region, padded ref bases,
//     padded); readLikelihoods = AssemblyBasedCallerUtils.createDummyStratifiedReadMap;
//   - calculateRefConfidence(refHaplotype, [refHaplotype], padded, region, readLikelihoods,
//     HomogeneousPloidyModel(ploidy), calls), once with no calls ("nocall") and once with the
//     case's one deletion call ("call"; VariantContextBuilder("HC", chrR, pos, pos+|REF|-1,
//     [REF*, ALT]), no genotypes).
//
// Output (tab-separated), one line per returned VariantContext, in order:
//   <run> <pos> <alleles comma-joined> site <GT> <AD> <DP> <GQ> <PL>   (a reference site;
//        GT as allele indexes joined by '/', GQ uncapped)
//   <run> <pos> <alleles comma-joined> call                             (the given call)
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.genotyper.HomogeneousPloidyModel;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

Path FIX = Paths.get("tests/fixtures/hc/refmodel");
Path OUT = Paths.get("tests/golden/hc/refmodel");

String readFasta(Path p) throws Exception {
    var sb = new StringBuilder();
    for (String l : Files.readAllLines(p)) if (!l.startsWith(">")) sb.append(l.trim());
    return sb.toString();
}

String join(int[] v) {
    var sb = new StringBuilder();
    for (int i = 0; i < v.length; i++) { if (i > 0) sb.append(','); sb.append(v[i]); }
    return sb.toString();
}

List<String> describe(String run, List<VariantContext> vcs) {
    var out = new ArrayList<String>();
    for (VariantContext vc : vcs) {
        var alleles = new StringJoiner(",");
        for (Allele a : vc.getAlleles()) alleles.add(a.getDisplayString());
        String head = run + "\t" + vc.getStart() + "\t" + alleles;
        if (!vc.hasGenotypes()) { out.add(head + "\tcall"); continue; }
        Genotype g = vc.getGenotype(0);
        var gt = new StringJoiner("/");
        for (Allele a : g.getAlleles()) gt.add(Integer.toString(vc.getAlleleIndex(a)));
        out.add(head + "\tsite\t" + gt + "\t" + join(g.getAD()) + "\t" + g.getDP() + "\t" + g.getGQ() + "\t" + join(g.getPL()));
    }
    return out;
}

void runCase(String name) throws Exception {
    String ref = readFasta(FIX.resolve(name + ".fa"));
    try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(FIX.resolve(name + ".sam"))) {
        SAMFileHeader header = reader.getFileHeader();
        String co = null;
        for (String c : header.getComments()) if (c.startsWith("@CO\trefmodel ")) co = c.substring("@CO\trefmodel ".length());
        var kv = new HashMap<String, String>();
        for (String f : co.split(" ")) { int i = f.indexOf('='); kv.put(f.substring(0, i), f.substring(i + 1)); }
        String[] span = kv.get("span").split("-"), padded = kv.get("padded").split("-"), call = kv.get("call").split(":");
        int ploidy = Integer.parseInt(kv.get("ploidy"));
        var spanIv = new SimpleInterval("chrR", Integer.parseInt(span[0]), Integer.parseInt(span[1]));
        var paddedIv = new SimpleInterval("chrR", Integer.parseInt(padded[0]), Integer.parseInt(padded[1]));
        var region = new AssemblyRegion(spanIv, paddedIv, true, header);
        for (SAMRecord rec : reader) {
            Object zq = rec.getAttribute("ZQ");
            if (zq != null) {
                byte[] q = rec.getBaseQualities().clone();
                for (String e : ((String) zq).split(",")) {
                    String[] p = e.split(":");
                    q[Integer.parseInt(p[0])] = (byte) Integer.parseInt(p[1]);
                }
                rec.setBaseQualities(q);
            }
            region.add(new SAMRecordToGATKReadAdapter(rec));
        }
        byte[] refBases = ref.substring(paddedIv.getStart() - 1, paddedIv.getEnd()).getBytes();
        SampleList samples = new IndexedSampleList("sample1");
        Haplotype refHap = ReferenceConfidenceModel.createReferenceHaplotype(region, refBases, paddedIv);
        var lk = AssemblyBasedCallerUtils.createDummyStratifiedReadMap(refHap, samples, header, region);
        var model = new ReferenceConfidenceModel(samples, header, 10, 0, (byte) 30, true, false);
        var ploidyModel = new HomogeneousPloidyModel(samples, ploidy);
        int cpos = Integer.parseInt(call[0]);
        VariantContext callVc = new VariantContextBuilder("HC", "chrR", cpos, cpos + call[1].length() - 1,
                List.of(Allele.create(call[1], true), Allele.create(call[2], false))).make();
        var out = new ArrayList<String>();
        out.addAll(describe("nocall", model.calculateRefConfidence(refHap, List.of(refHap), paddedIv, region, lk, ploidyModel, List.of())));
        out.addAll(describe("call", model.calculateRefConfidence(refHap, List.of(refHap), paddedIv, region, lk, ploidyModel, List.of(callVc))));
        Files.write(OUT.resolve(name + ".tsv"), out);
        System.out.println(name + ": " + out.size() + " lines, " + region.getReads().size() + " reads");
    }
}

Files.createDirectories(OUT);
for (String name : List.of("refm_empty", "refm_depth_steps", "refm_bq6_7", "refm_deletion_in_pileup",
        "refm_ins_softclip_adjacent", "refm_overlap_mates", "refm_indel_inform", "refm_gq_over_99",
        "refm_haploid", "refm_random"))
    runCase(name);
/exit
