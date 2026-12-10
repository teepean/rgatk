// Generates tests/golden/hc/gvcf/flank_trim.tsv, the flank oracle of crates/rgatk-hc/tests/trimmer.rs
// (flank_reads_match_gatk), with GATK 4.6.2.0's real classes: the non-variant flanks of an
// assembly region that GVCF mode runs the reference model over (HaplotypeCallerEngine.java:
// 1013-1026), as AssemblyRegionTrimmer.Result.nonVariantLeftFlankRegion /
// nonVariantRightFlankRegion (AssemblyRegionTrimmer.java:127-148) build them through
// AssemblyRegion.trim(span, padding) (AssemblyRegion.java:226-275).
// Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-gvcf-flank-fixtures.jsh
//
// Input: tests/fixtures/hc/gvcf_flank_trim.sam (scripts/gen-hc-gvcf-fixtures.py) over
// tests/fixtures/hc/ref_asm.fa. The region is new AssemblyRegion(chrA:1000-1100, isActive true,
// padding 100, header) holding every read of the SAM in file order. The events are two SNPs, at
// 1040 and 1060 (reference base to its next base in ACGT order), in a TreeSet ordered by
// AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR; the trimmer is
// new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), the header's dictionary) with
// new ReferenceContext(ReferenceDataSource.of(FASTA), region.getPaddedSpan()).
//
// Output (tab-separated), per flank (left, then right):
//   <flank> span <start>-<end> padded <start>-<end>
//   <flank> read <name> <start> <end> <cigar> <bases>     one line per read of the flank region,
//                                                          in its order (getReads())
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

Path FASTA = Paths.get("tests/fixtures/hc/ref_asm.fa");
Path SAM = Paths.get("tests/fixtures/hc/gvcf_flank_trim.sam");
Path OUT = Paths.get("tests/golden/hc/gvcf/flank_trim.tsv");

String next(byte b) {
    String acgt = "ACGT";
    return String.valueOf(acgt.charAt((acgt.indexOf(Character.toUpperCase((char) b)) + 1) % 4));
}

List<String> describe(String flank, AssemblyRegion r) {
    var out = new ArrayList<String>();
    out.add(flank + "\tspan\t" + r.getSpan().getStart() + "-" + r.getSpan().getEnd() + "\tpadded\t"
            + r.getPaddedSpan().getStart() + "-" + r.getPaddedSpan().getEnd());
    for (GATKRead read : r.getReads())
        out.add(flank + "\tread\t" + read.getName() + "\t" + read.getStart() + "\t" + read.getEnd() + "\t"
                + read.getCigar() + "\t" + read.getBasesString());
    return out;
}

var out = new ArrayList<String>();
try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(SAM)) {
    SAMFileHeader header = reader.getFileHeader();
    var region = new AssemblyRegion(new SimpleInterval("chrA", 1000, 1100), true, 100, header);
    for (SAMRecord rec : reader) region.add(new SAMRecordToGATKReadAdapter(rec));
    var source = ReferenceDataSource.of(FASTA);
    var events = new TreeSet<Event>(AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR);
    for (int pos : new int[] {1040, 1060}) {
        byte b = source.queryAndPrefetch("chrA", pos, pos).getBases()[0];
        events.add(new Event("chrA", pos, Allele.create(b, true), Allele.create(next(b))));
    }
    var trimmer = new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(), header.getSequenceDictionary());
    var result = trimmer.trim(region, events, new ReferenceContext(source, region.getPaddedSpan()));
    out.addAll(describe("left", result.nonVariantLeftFlankRegion().get()));
    out.addAll(describe("right", result.nonVariantRightFlankRegion().get()));
}
Files.write(OUT, out);
System.out.println(OUT + ": " + out.size() + " lines");
/exit
