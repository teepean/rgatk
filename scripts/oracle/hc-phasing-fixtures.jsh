// Generates crates/rgatk-hc/tests/data/phasing_cases.tsv, the oracle of crates/rgatk-hc/tests/phasing.rs,
// with GATK 4.6.2.0's real AssemblyBasedCallerUtils.phaseCalls (AssemblyBasedCallerUtils.java:
// 728-1000: constructHaplotypeMapping, constructPhaseSetMapping, constructPhaseGroups, phaseVC),
// the physical phasing HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods runs on a
// region's calls in -ERC GVCF mode at ploidy 2 (HaplotypeCallerGenotypingEngine.java:290).
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-phasing-fixtures.jsh
//
// Each case is one region: haplotypes (each a Haplotype with distinct bases and an EventMap of the
// given events, contig "c1"), the called-haplotype set (a HashSet of some of them), and the calls
// (one diploid genotype each, sample "s"). Cases: HAND (below, the designed situations) and
// N_RANDOM generated ones (seeded java.util.Random: 1-5 sites of SNP / deletion / insertion
// events, 1-6 haplotypes, calls merged GATK-style or with extended alleles, '*' and <NON_REF>
// alleles, random genotypes including no-calls).
//
// Output (tab-separated), one line per case:
//   <name> <haps> <called> <calls> <phased>
//   haps:   haplotypes joined ';'; each '-' (no events) or its events "<start>:<REF>:<ALT>" joined ','
//   called: indexes of the called haplotypes joined ',', or '-'
//   calls:  "<start>:<alleles joined ','>:<GT>" joined ';' (alleles display strings, the
//           reference first; GT allele indexes joined '/', '.' = no-call)
//   phased: phaseCalls' result per call, joined ';': "<GT>" for an unphased genotype, else
//           "<GT>:<PGT>:<PID>:<PS>" (GT joined '|' when phased); "ERR <message>" if it throws.
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.EventMap;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;

Path OUT = Paths.get("crates/rgatk-hc/tests/data/phasing_cases.tsv");
int N_RANDOM = 1500;

Allele allele(String s, boolean isRef) {
    if (s.equals("*")) return Allele.SPAN_DEL;
    if (s.equals("<NON_REF>")) return Allele.NON_REF_ALLELE;
    return Allele.create(s, isRef);
}

String hapBases(int i) {
    var sb = new StringBuilder("ACGT");
    for (int k = 0; k < 6; k++) { sb.append("ACGT".charAt(i % 4)); i /= 4; }
    return sb.toString();
}

String run(String name, String haps, String called, String calls) {
    var hapList = new ArrayList<Haplotype>();
    String[] hs = haps.split(";", -1);
    for (int i = 0; i < hs.length; i++) {
        var h = new Haplotype(hapBases(i).getBytes(), false);
        var events = new ArrayList<Event>();
        if (!hs[i].equals("-")) {
            for (String e : hs[i].split(",")) {
                String[] f = e.split(":");
                events.add(new Event("c1", Integer.parseInt(f[0]), Allele.create(f[1], true), Allele.create(f[2], false)));
            }
        }
        h.setEventMap(new EventMap(events));
        hapList.add(h);
    }
    var calledSet = new HashSet<Haplotype>();
    if (!called.equals("-")) for (String i : called.split(",")) calledSet.add(hapList.get(Integer.parseInt(i)));
    var vcs = new ArrayList<VariantContext>();
    if (!calls.isEmpty()) {
        for (String c : calls.split(";")) {
            String[] f = c.split(":");
            int start = Integer.parseInt(f[0]);
            String[] as = f[1].split(",");
            var alleles = new ArrayList<Allele>();
            for (int k = 0; k < as.length; k++) alleles.add(allele(as[k], k == 0));
            var gt = new ArrayList<Allele>();
            for (String g : f[2].split("/")) gt.add(g.equals(".") ? Allele.NO_CALL : alleles.get(Integer.parseInt(g)));
            var g = new GenotypeBuilder("s", gt).make();
            vcs.add(new VariantContextBuilder("src", "c1", start, start + as[0].length() - 1, alleles).genotypes(g).make());
        }
    }
    String result;
    try {
        var phased = AssemblyBasedCallerUtils.phaseCalls(vcs, calledSet);
        result = phased.stream().map(vc -> {
            var g = vc.getGenotype("s");
            String gt = g.getAlleles().stream().map(a -> a.isNoCall() ? "." : Integer.toString(vc.getAlleles().indexOf(a)))
                .collect(Collectors.joining(g.isPhased() ? "|" : "/"));
            if (!g.hasExtendedAttribute("PID")) return gt;
            return gt + ":" + g.getExtendedAttribute("PGT") + ":" + g.getExtendedAttribute("PID") + ":" + g.getExtendedAttribute("PS");
        }).collect(Collectors.joining(";"));
    } catch (RuntimeException e) {
        result = "ERR " + e.getClass().getSimpleName() + ": " + e.getMessage();
    }
    return String.join("\t", name, haps, called, calls, result);
}

var out = new ArrayList<String>();
// HAND: name, haplotypes, called, calls
String[][] HAND = {
    // two hets on one haplotype: 0|1, 0|1, PID/PS of the first
    {"in_phase", "100:A:G,110:C:T;-", "0,1", "100:A,G,<NON_REF>:0/1;110:C,T,<NON_REF>:0/1"},
    // two hets on different haplotypes: 0|1, 1|0 (GT reversed)
    {"opposite_phase", "100:A:G;110:C:T", "0,1", "100:A,G,<NON_REF>:0/1;110:C,T,<NON_REF>:0/1"},
    // a hom-var on every alternate haplotype, then a het on one of them (in phase, the call's
    // haplotypes narrowed to it), then a het on the other (opposite to the first het)
    {"homvar_het", "100:A:G,105:C:T;100:A:G,109:G:A", "0,1", "100:A,G,<NON_REF>:1/1;105:C,T,<NON_REF>:0/1;109:G,A,<NON_REF>:0/1"},
    // a het, then a hom-var on all alternate haplotypes
    {"het_homvar", "100:A:G,110:C:T;110:C:T", "0,1", "100:A,G,<NON_REF>:0/1;110:C,T,<NON_REF>:1/1"},
    // X and Y each with Z (on every alternate haplotype) but unrelated to each other: the whole
    // region's phasing is abandoned
    {"unphasable_triple", "100:A:G,120:T:C;110:C:T,120:T:C;120:T:C", "0,1,2", "100:A,G,<NON_REF>:0/1;110:C,T,<NON_REF>:0/1;120:T,C,<NON_REF>:1/1"},
    // the first call's alleles were extended by a longer reference: its alt matches no event
    {"extended_alleles", "100:A:G,110:C:T,120:G:A;-", "0,1", "100:AT,GT,<NON_REF>:0/1;110:C,T,<NON_REF>:0/1;120:G,A,<NON_REF>:0/1"},
    // the group's first call has '*' as its first alternate: PID ends in '_*'
    {"star_alt0", "105:C:T,110:G:A;100:ACGTT:A", "0,1", "105:C,*,T,<NON_REF>:0/2;110:G,A,<NON_REF>:0/1"},
    // a het of '*' and the site-specific alt in a 1|0 group: reversed
    {"star_het_reversed", "100:A:G;105:C:T", "0,1", "100:A,G,<NON_REF>:0/1;105:C,*,T,<NON_REF>:1/2"},
    // a het of the alt and <NON_REF> in a 0|1 group: reversed
    {"nonref_het_reversed", "100:A:G,105:C:T;-", "0,1", "100:A,G,<NON_REF>:0/1;105:C,T,<NON_REF>:1/2"},
    // no-call, mixed and hom-ref genotypes in a group: phased flag and attributes only
    {"nocall_homref_in_group", "100:A:G,105:C:T,110:G:A,115:T:C;-", "0,1", "100:A,G,<NON_REF>:0/1;105:C,T,<NON_REF>:./.;110:G,A,<NON_REF>:0/0;115:T,C,<NON_REF>:./1"},
    // the out-of-phase abandon-all clear(): 102 ({0,2}) is apart from 103 ({1}) on all alternate
    // haplotypes, but 103 already joined 100's group (100 on every alternate haplotype)
    {"out_of_phase_unphasable", "100:A:G,101:C:T,102:G:A;100:A:G,101:C:T,103:T:C;100:A:G,102:G:A", "0,1,2", "100:A,G,<NON_REF>:0/1;101:C,T,<NON_REF>:0/1;102:G,A,<NON_REF>:0/1;103:T,C,<NON_REF>:0/1"},
    // two groups in one region, a call in neither
    {"two_groups", "100:A:G,108:G:A;104:C:T,116:T:C;112:A:C", "0,1,2", "100:A,G,<NON_REF>:0/1;104:C,T,<NON_REF>:0/1;108:G,A,<NON_REF>:0/1;112:A,C,<NON_REF>:0/1;116:T,C,<NON_REF>:0/1"},
    // a call with two site-specific alternates takes no part
    {"two_alts", "100:A:G,110:C:T;100:A:C", "0,1", "100:A,G,C,<NON_REF>:1/2;110:C,T,<NON_REF>:0/1"},
    // haplotype 1 is not called: the second call's haplotype set is empty
    {"uncalled_haplotype", "100:A:G;110:C:T", "0", "100:A,G,<NON_REF>:0/1;110:C,T,<NON_REF>:0/1"},
    // deletions and insertions matched by start and alt allele
    {"indels", "100:ACG:A,110:C:CTT;-", "0,1", "100:ACG,A,<NON_REF>:0/1;110:C,CTT,<NON_REF>:0/1"},
    {"single_call", "100:A:G;-", "0,1", "100:A,G,<NON_REF>:0/1"},
    {"no_calls", "100:A:G;-", "0,1", ""},
};
for (var h : HAND) out.add(run(h[0], h[1], h[2], h[3]));

var R = new Random(20261210);
var refSeq = new StringBuilder();
for (int i = 0; i < 300; i++) refSeq.append("ACGT".charAt(R.nextInt(4)));
String REF = refSeq.toString(); // REF.charAt(p - 100) is the base at position p
String base(int p) { return REF.substring(p - 100, p - 99); }
String other(String b, Random r) { String o; do { o = "ACGT".substring(r.nextInt(4)).substring(0, 1); } while (o.equals(b)); return o; }
String randBases(int n, Random r) { var sb = new StringBuilder(); for (int i = 0; i < n; i++) sb.append("ACGT".charAt(r.nextInt(4))); return sb.toString(); }

for (int c = 0; c < N_RANDOM; c++) {
    int nSites = 1 + R.nextInt(5);
    var sites = new ArrayList<List<String[]>>(); // per site: events {start, ref, alt}
    int pos = 100 + R.nextInt(5);
    for (int s = 0; s < nSites; s++) {
        var evs = new ArrayList<String[]>();
        int nAlt = R.nextInt(4) == 0 ? 2 : 1;
        var seen = new HashSet<String>();
        while (evs.size() < nAlt) {
            int kind = R.nextInt(3);
            String ref, alt;
            if (kind == 0) { ref = base(pos); alt = other(ref, R); }
            else if (kind == 1) { int k = 1 + R.nextInt(3); ref = REF.substring(pos - 100, pos - 100 + k + 1); alt = base(pos); }
            else { ref = base(pos); alt = ref + randBases(1 + R.nextInt(3), R); }
            if (seen.add(ref + ">" + alt)) evs.add(new String[] {Integer.toString(pos), ref, alt});
        }
        sites.add(evs);
        pos += 1 + R.nextInt(8);
    }
    int nHaps = 1 + R.nextInt(6);
    var haps = new ArrayList<String>();
    for (int h = 0; h < nHaps; h++) {
        var evs = new ArrayList<String>();
        for (var site : sites) {
            if (R.nextBoolean()) {
                var e = site.get(R.nextInt(site.size()));
                evs.add(e[0] + ":" + e[1] + ":" + e[2]);
            }
        }
        haps.add(evs.isEmpty() ? "-" : String.join(",", evs));
    }
    var called = new ArrayList<String>();
    for (int h = 0; h < nHaps; h++) if (R.nextInt(100) < 85) called.add(Integer.toString(h));
    var calls = new ArrayList<String>();
    for (var site : sites) {
        if (R.nextInt(10) == 0) continue; // no call at this site
        int start = Integer.parseInt(site.get(0)[0]);
        String ref = site.stream().map(e -> e[1]).max(Comparator.comparingInt(String::length)).get();
        var alts = new ArrayList<String>();
        for (var e : site) alts.add(e[2] + ref.substring(e[1].length()));
        int kind = R.nextInt(20);
        if (kind == 0) { // extended by one more reference base
            String ext = base(start + ref.length());
            ref = ref + ext;
            alts.replaceAll(a -> a + ext);
        } else if (kind == 1) { // an alternate no haplotype has
            alts.clear();
            alts.add(other(ref.substring(0, 1), R) + ref.substring(1));
        }
        Collections.shuffle(alts, R);
        if (alts.size() > 1 && R.nextInt(3) == 0) alts.remove(alts.size() - 1);
        if (R.nextInt(5) == 0) alts.add(R.nextInt(alts.size() + 1), "*");
        if (R.nextInt(10) < 7) alts.add("<NON_REF>");
        var alleles = new ArrayList<String>();
        alleles.add(ref);
        alleles.addAll(alts);
        // dedupe (an extended or random alternate may equal another one)
        var dedup = new ArrayList<String>(new LinkedHashSet<String>(alleles));
        if (dedup.stream().skip(1).anyMatch(a -> a.equals(dedup.get(0)))) continue;
        int n = dedup.size();
        String gt;
        int r = R.nextInt(100);
        if (r < 5) gt = "./.";
        else if (r < 8) gt = "./" + R.nextInt(n);
        else gt = R.nextInt(n) + "/" + R.nextInt(n);
        calls.add(start + ":" + String.join(",", dedup) + ":" + gt);
    }
    out.add(run("random" + c, String.join(";", haps), called.isEmpty() ? "-" : String.join(",", called), String.join(";", calls)));
}
Files.write(OUT, out);
System.out.println(OUT + ": " + out.size() + " lines");
/exit
