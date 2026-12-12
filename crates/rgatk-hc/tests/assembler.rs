// Ported from GATK 4.6.2.0 ReadThreadingAssemblerUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::assembler` against GATK 4.6.2.0:
//!
//! - 3,000 generated assembly regions run through GATK's `AssemblyBasedCallerUtils.assembleReads`
//!   (normal mode) by `scripts/oracle/hc-assembly-fixtures.jsh`: the haplotypes in result-set
//!   order with their CIGARs, offsets and scores, and the kmer sizes tried with each outcome
//!   (`tests/data/assembly_values.tsv` explicit for 300, `assembly_digests.tsv` for all). The
//!   generator is twinned draw for draw in `tests/common/asmgen.rs`; the contigs go through a real FASTA and
//!   `Reference::contig_bases`, as GATK's `CachingIndexedFastaSequenceFile`.
//! - `ReadThreadingAssemblerUnitTest` (the seq-graph cases; the hg19 windows come from GATK's
//!   `Homo_sapiens_assembly19_chr1_1M.fasta`, 1:100000-101300).
//! - Hand cases for the kmer-size rules.

mod common;

use std::collections::{BTreeMap, HashSet};
use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, rnd, write_fasta, ACGT, N_CASES};
use common::{fixture, Fnv64, XorShift64};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::assembler::{
    assemble_reads, AssemblyResultSet, AssemblyStatus, KmerOutcome, ReadThreadingAssembler,
};
use rgatk_hc::cigar::{cigar_string, parse_cigar, reference_length};
use rgatk_hc::graph::kbest::GraphBasedKBestHaplotypeFinder;
use rgatk_hc::graph::SeqGraph;
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::region_assembly::{assemble_region, assemble_region_with};
use rgatk_hc::{AssemblyRegion, HcRead};

/// `diffBases` of the jsh: prefix length, differing middle, suffix length.
fn diff_bases(h: &[u8], r: &[u8]) -> String {
    let max = h.len().min(r.len());
    let mut p = 0;
    while p < max && h[p] == r[p] {
        p += 1;
    }
    let mut sfx = 0;
    while sfx < max - p && h[h.len() - 1 - sfx] == r[r.len() - 1 - sfx] {
        sfx += 1;
    }
    format!(
        "~{p}:{}:{sfx}",
        String::from_utf8_lossy(&h[p..h.len() - sfx])
    )
}

fn hap_text(h: &Haplotype, ref_bases: &[u8]) -> String {
    format!(
        "{}|{}|{}|{:016x}|{}",
        if h.is_ref { "R" } else { "A" },
        cigar_string(&h.cigar),
        h.alignment_start_hap_wrt_ref,
        if h.score.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            h.score.to_bits()
        },
        if h.is_ref {
            String::from_utf8_lossy(&h.bases).into_owned()
        } else {
            diff_bases(&h.bases, ref_bases)
        }
    )
}

fn kinfo(set: &AssemblyResultSet) -> String {
    set.kmer_outcomes
        .iter()
        .map(|(k, o)| format!("{k}:{}", o.code()))
        .collect::<Vec<_>>()
        .join(",")
}

fn case_text(set: &AssemblyResultSet) -> String {
    let r = &set.haplotypes[set.ref_index];
    let (_, ps, pe) = r.location.unwrap();
    let haps: Vec<String> = set
        .haplotypes
        .iter()
        .map(|h| hap_text(h, &r.bases))
        .collect();
    format!(
        "{ps}-{pe} {}-{} {} | {} | {}",
        set.padded_reference_loc.0,
        set.padded_reference_loc.1,
        kinfo(set),
        set.haplotypes.len(),
        haps.join(" ; ")
    )
}

/// Every case, its assembly result (or error) and its text.
fn run_all() -> Vec<(String, Option<AssemblyResultSet>)> {
    let cases = gen_cases();
    let (_dir, reference) = write_fasta(&cases);
    let header = header();
    let mut out = Vec::with_capacity(N_CASES);
    for (i, c) in cases.iter().enumerate() {
        let contig_ref = reference.contig_bases(&format!("t{i}")).unwrap();
        let span = RegionSpan {
            contig: i,
            start: c.s,
            end: c.e,
            active: true,
        };
        let mut region = AssemblyRegion::new(span, span.contig, c.l);
        region.reads = c.reads.iter().map(|r| Arc::new(build_read(r, i))).collect();
        region.contig_ref = Arc::from(contig_ref);
        match assemble_reads(&region, &header) {
            Ok(set) => out.push((case_text(&set), Some(set))),
            Err(_) => out.push(("EXC".to_string(), None)),
        }
    }
    out
}

#[test]
fn assemble_reads_matches_gatk() {
    let results = run_all();
    let values = fixture("assembly_values.tsv");
    let mut n = 0;
    for line in values.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f[0], "case");
        let i: usize = f[1].parse().unwrap();
        assert_eq!(results[i].0, f[2], "case {i}");
        n += 1;
    }
    assert_eq!(n, 300);

    let digests = fixture("assembly_digests.tsv");
    let mut total = Fnv64::new();
    let mut mismatches = Vec::new();
    let mut want_total = None;
    for line in digests.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_CASES);
            want_total = Some(f[2].to_string());
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        let mut one = Fnv64::new();
        one.bytes(results[i].0.as_bytes());
        if format!("{:016x}", one.finish()) != f[1] {
            mismatches.push(i);
        }
    }
    for (text, _) in &results {
        total.bytes(text.as_bytes());
        total.bytes(b"\n");
    }
    assert!(
        mismatches.is_empty(),
        "cases differing from GATK: {mismatches:?}"
    );
    assert_eq!(format!("{:016x}", total.finish()), want_total.unwrap());

    // the fixtures exercise every kmer-size rule (counted on the GATK-equal results)
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    for (text, set) in &results {
        let Some(set) = set else {
            *counts.entry("error").or_default() += 1;
            continue;
        };
        let o: Vec<(usize, KmerOutcome)> = set.kmer_outcomes.clone();
        let has = |k: usize, x: KmerOutcome| o.contains(&(k, x));
        if has(10, KmerOutcome::Cycle) && !has(25, KmerOutcome::Cycle) {
            *counts.entry("cycle at 10 only").or_default() += 1;
        }
        if has(10, KmerOutcome::Cycle) && has(25, KmerOutcome::Cycle) {
            *counts.entry("cycle at 10 and 25").or_default() += 1;
        }
        if o.iter().any(|&(k, _)| k > 25) {
            *counts.entry("escalation").or_default() += 1;
        }
        if o.iter().any(|&(k, _)| k == 85) {
            *counts.entry("last attempt (85)").or_default() += 1;
        }
        if o.iter().any(|&(_, x)| x == KmerOutcome::Failed) {
            *counts.entry("reference shorter than k").or_default() += 1;
        }
        if o.iter().any(|&(_, x)| x == KmerOutcome::NonUniqueReference) {
            *counts.entry("non-unique reference kmers").or_default() += 1;
        }
        if o.iter().any(|&(_, x)| x == KmerOutcome::LowQuality) {
            *counts.entry("low-quality graph").or_default() += 1;
        }
        if set.haplotypes.len() == 1 {
            *counts.entry("reference only").or_default() += 1;
        }
        if set.haplotypes.len() > 128 {
            *counts.entry("more than 128 haplotypes").or_default() += 1;
        }
        if set.ref_index + 1 != set.haplotypes.len() {
            *counts.entry("reference not last").or_default() += 1;
        }
        if set.failed_cigars > 0 {
            *counts.entry("failed cigars").or_default() += 1;
        }
        if set.skipped_paths > 0 {
            *counts
                .entry("paths skipped (N op or < 30 reference bases)")
                .or_default() += 1;
        }
        let (_, ps, pe) = set.haplotypes[set.ref_index].location.unwrap();
        if set.padded_reference_loc.0 > ps - 500 {
            *counts
                .entry("padded reference clipped at contig start")
                .or_default() += 1;
        }
        if set.padded_reference_loc.1 < pe + 500 {
            *counts
                .entry("padded reference clipped at contig end")
                .or_default() += 1;
        }
        assert!(!text.is_empty());
    }
    eprintln!("assembly fixture coverage: {counts:#?}");
    for key in [
        "cycle at 10 only",
        "cycle at 10 and 25",
        "escalation",
        "last attempt (85)",
        "reference shorter than k",
        "non-unique reference kmers",
        "low-quality graph",
        "reference only",
        "more than 128 haplotypes",
        "reference not last",
        "failed cigars",
        "paths skipped (N op or < 30 reference bases)",
        "padded reference clipped at contig start",
        "padded reference clipped at contig end",
        "error",
    ] {
        assert!(
            counts.get(key).copied().unwrap_or(0) > 0,
            "no fixture case for {key}"
        );
    }
}

// ---- ReadThreadingAssemblerUnitTest ----------------------------------------------------------

/// GRCh37 1:100000-101300 (GATK's `Homo_sapiens_assembly19_chr1_1M.fasta`).
const HG19_1_100000: &str = include_str!("data/hg19_chr1_100000_101300.txt");

fn hg19(start: i32, end: i32) -> &'static [u8] {
    &HG19_1_100000.as_bytes()[(start - 100_000) as usize..=(end - 100_000) as usize]
}

fn plain_read(bases: &[u8], start: i32) -> HcRead {
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    let cigar = parse_cigar(&format!("{}M", bases.len())).unwrap();
    HcRead {
        name: b"read".to_vec(),
        flags: 0,
        contig: 0,
        start,
        end: start + reference_length(&cigar) - 1,
        cigar,
        bases: bases.to_vec(),
        quals: vec![30; bases.len()],
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

/// `assemble(assembler, refBases, loc, reads)`: `runLocalAssembly` over a padding-0 region.
fn assemble_window(
    assembler: &ReadThreadingAssembler,
    ref_bases: &[u8],
    loc: (i32, i32),
    reads: Vec<HcRead>,
) -> Vec<Haplotype> {
    let mut ref_hap = Haplotype::new(ref_bases, true);
    ref_hap
        .set_cigar(&[(rgatk_hc::reads::CigarOp::Match, ref_bases.len() as u32)])
        .unwrap();
    assembler
        .run_local_assembly(
            reads,
            &header(),
            ref_hap,
            ref_bases.to_vec(),
            loc,
            (0, loc.0, loc.1),
        )
        .unwrap()
        .haplotypes
}

#[test]
fn doesnt_modify_input_kmer_list() {
    let kmers = vec![65, 25, 45, 35, 85];
    let assembler = ReadThreadingAssembler::for_testing(128, kmers.clone(), 2);
    assert_eq!(kmers, vec![65, 25, 45, 35, 85]);
    assert_eq!(assembler.expanded_kmer_list(), vec![25, 35, 45, 65, 85]);
    // normal mode: 10 and 25, then 35..85
    assert_eq!(
        ReadThreadingAssembler::normal_mode().expanded_kmer_list(),
        vec![10, 25, 35, 45, 55, 65, 75, 85]
    );
}

#[test]
fn assemble_ref() {
    // GATK walks 100000..200001 in steps of 200; the windows within the embedded bases
    for start in (100_000..101_200).step_by(200) {
        let loc = (start, start + 100);
        let ref_bases = hg19(loc.0, loc.1);
        let reads = (0..5).map(|_| plain_read(ref_bases, loc.0)).collect();
        let haps = assemble_window(
            &ReadThreadingAssembler::default_for_testing(),
            ref_bases,
            loc,
            reads,
        );
        assert_eq!(haps, vec![Haplotype::new(ref_bases, true)], "{start}");
    }
}

fn assembly_with_variant(loc: (i32, i32), alt_bases: Vec<u8>) {
    let ref_bases = hg19(loc.0, loc.1);
    let reads = (0..5).map(|_| plain_read(&alt_bases, loc.0)).collect();
    let haps = assemble_window(
        &ReadThreadingAssembler::default_for_testing(),
        ref_bases,
        loc,
        reads,
    );
    let got: HashSet<(bool, Vec<u8>)> = haps.iter().map(|h| (h.is_ref, h.bases.clone())).collect();
    let want: HashSet<(bool, Vec<u8>)> = [(true, ref_bases.to_vec()), (false, alt_bases)]
        .into_iter()
        .collect();
    assert_eq!(got, want, "{loc:?}");
}

fn variant_windows() -> Vec<((i32, i32), usize)> {
    let mut out = Vec::new();
    for start in (100_000..101_001).step_by(200) {
        for site in 40..60 {
            out.push(((start, start + 100), site));
        }
    }
    out
}

#[test]
fn assemble_ref_and_snp() {
    for (loc, site) in variant_windows() {
        let ref_bases = hg19(loc.0, loc.1);
        let mut alt = ref_bases.to_vec();
        alt[site] = if ref_bases[site] == b'A' { b'C' } else { b'A' };
        assembly_with_variant(loc, alt);
    }
}

#[test]
fn assemble_ref_and_deletion() {
    for (loc, site) in variant_windows() {
        let ref_bases = hg19(loc.0, loc.1);
        for del in 1..10 {
            // ref allele ref[site..=site+del], alt allele ref[site]
            let mut alt = ref_bases[..=site].to_vec();
            alt.extend_from_slice(&ref_bases[site + del + 1..]);
            assembly_with_variant(loc, alt);
        }
    }
}

#[test]
fn assemble_ref_and_insertion() {
    for (loc, site) in variant_windows() {
        let ref_bases = hg19(loc.0, loc.1);
        for ins in 1..10 {
            // GATK builds this VariantContext with the reference flags swapped (refBase
            // non-reference, the longer allele reference) over site..site+ins, so its first
            // alternate allele is the single base ref[site] and the "insertion" haplotype is
            // preRef + ref[site] + ref[site+ins+1..]: a deletion of ins bases.
            let mut alt = ref_bases[..=site].to_vec();
            alt.extend_from_slice(&ref_bases[site + ins + 1..]);
            assembly_with_variant(loc, alt);
        }
    }
}

#[test]
fn simple_assembly() {
    let loc = (100_000, 100_200);
    let ref_bases = hg19(loc.0, loc.1);
    for snp_pos in 0..200usize {
        if !(snp_pos > 25 && 200 - snp_pos >= 25) {
            continue;
        }
        let mut alt = ref_bases.to_vec();
        alt[snp_pos] = if alt[snp_pos] == b'A' { b'C' } else { b'A' };
        let reads = (0..20).map(|_| plain_read(&alt, loc.0)).collect();
        let haps = assemble_window(
            &ReadThreadingAssembler::default_for_testing(),
            ref_bases,
            loc,
            reads,
        );
        assert_eq!(haps.len(), 2, "SNP at {snp_pos}");
        assert!(haps.contains(&Haplotype::new(ref_bases, true)));
        assert!(haps.contains(&Haplotype::new(&alt, false)));
    }
}

/// GATK's `TestAssembler`: one kmer size, prune factor 0, the raw sequence graph, no dangling-end
/// recovery and no removal of paths not connected to the reference; reads without a read group.
struct TestAssembler {
    assembler: ReadThreadingAssembler,
    ref_hap: Option<Haplotype>,
    reads: Vec<HcRead>,
}

impl TestAssembler {
    fn new(kmer_size: usize) -> Self {
        let mut assembler = ReadThreadingAssembler::for_testing(100_000, vec![kmer_size], 0);
        assembler.set_just_return_raw_graph(true);
        TestAssembler {
            assembler,
            ref_hap: None,
            reads: Vec::new(),
        }
    }

    fn add_sequence(&mut self, bases: &str, is_ref: bool) {
        let bases: Vec<u8> = bases.bytes().filter(|&b| b != b'-').collect();
        if is_ref {
            self.ref_hap = Some(Haplotype::new(&bases, true));
        } else {
            let mut r = plain_read(&bases, 1);
            r.data = Data::default();
            self.reads.push(r);
        }
    }

    fn assemble(&mut self) -> SeqGraph {
        self.assembler.set_remove_paths_not_connected_to_ref(false);
        self.assembler.set_recover_dangling_branches(false);
        let results = self
            .assembler
            .assemble(&self.reads, &header(), self.ref_hap.as_ref().unwrap())
            .unwrap();
        results.into_iter().next().unwrap().seq_graph.unwrap()
    }
}

fn assert_linear_graph(assembler: &mut TestAssembler, seq: &str) {
    let mut graph = assembler.assemble();
    graph.simplify_graph().unwrap();
    assert_eq!(graph.vertex_count(), 1);
    let v = graph.vertices().next().unwrap();
    assert_eq!(graph.vertex(v).sequence_string(), seq);
}

fn assert_single_bubble(assembler: &mut TestAssembler, one: &str, two: &str) {
    let mut graph = assembler.assemble();
    graph.simplify_graph().unwrap();
    let paths = GraphBasedKBestHaplotypeFinder::all(&graph)
        .unwrap()
        .find_all();
    assert_eq!(paths.len(), 2);
    let mut expected: HashSet<String> = [one.to_string(), two.to_string()].into_iter().collect();
    for p in &paths {
        let s = String::from_utf8(p.bases().to_vec()).unwrap();
        assert!(expected.remove(&s), "{s}");
    }
}

#[test]
fn ref_creation() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("ACGTAACCGGTT", true);
    assert_linear_graph(&mut a, "ACGTAACCGGTT");
}

#[test]
fn ref_non_unique_creation() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("GAAAAT", true);
    assert_linear_graph(&mut a, "GAAAAT");
}

#[test]
fn ref_alt_creation() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("ACAACTGA", true);
    a.add_sequence("ACAGCTGA", false);
    assert_single_bubble(&mut a, "ACAACTGA", "ACAGCTGA");
}

#[test]
fn partial_reads_creation() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("ACAACTGA", true);
    a.add_sequence("ACAGCT", false);
    a.add_sequence("GCTGA", false);
    assert_single_bubble(&mut a, "ACAACTGA", "ACAGCTGA");
}

#[test]
fn mismatch_in_first_kmer() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("ACAACTGA", true);
    a.add_sequence("AGCTGA", false);
    let mut graph = a.assemble();
    graph.simplify_graph().unwrap();
    graph.remove_singleton_orphan_vertices();
    assert_eq!(graph.sources().len(), 1);
    assert_eq!(graph.sinks().len(), 1);
    assert!(graph.reference_source_vertex().is_some());
    assert!(graph.reference_sink_vertex().is_some());
    let paths = GraphBasedKBestHaplotypeFinder::all(&graph)
        .unwrap()
        .find_all();
    assert_eq!(paths.len(), 1);
}

#[test]
fn start_in_middle() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("CAAAATG", true);
    a.add_sequence("AAATG", false);
    assert_linear_graph(&mut a, "CAAAATG");
}

#[test]
fn start_in_middle_with_bubble() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("CAAAATGGGG", true);
    a.add_sequence("AAATCGGG", false);
    assert_single_bubble(&mut a, "CAAAATGGGG", "CAAAATCGGG");
}

#[test]
fn create_with_bases_before_ref_source() {
    let mut a = TestAssembler::new(3);
    a.add_sequence("ACTG", true);
    a.add_sequence("CTGGGACT", false);
    assert_linear_graph(&mut a, "ACTGGGACT");
}

#[test]
fn single_indel_as_double_indel_3_reads() {
    let mut a = TestAssembler::new(25);
    let reference = "GTTTTTCCTAGGCAAATGGTTTCTATAAAATTATGTGTGTGTGTCTCTCTCTGTGTGTGTGTGTGTGTGTGTGTGTATACCTAATCTCACACTCTTTTTTCTGG";
    let read = "GTTTTTCCTAGGCAAATGGTTTCTATAAAATTATGTGTGTGTGTCTCT----------GTGTGTGTGTGTGTGTGTATACCTAATCTCACACTCTTTTTTCTGG";
    a.add_sequence(reference, true);
    a.add_sequence(read, false);
    a.add_sequence(read, false);
    let graph = a.assemble();
    let paths = GraphBasedKBestHaplotypeFinder::all(&graph)
        .unwrap()
        .find_all();
    assert_eq!(paths.len(), 2);
    let (r, alt) = if paths[0].bases().len() == reference.len() {
        (paths[0].bases(), paths[1].bases())
    } else {
        (paths[1].bases(), paths[0].bases())
    };
    assert_eq!(r, reference.as_bytes());
    assert_eq!(alt, read.replace('-', "").as_bytes());
}

// ---- hand cases: the kmer-size rules of normal mode ----------------------------------------

/// A random reference (no repeated 10-mer by construction is not guaranteed, so the tests pick
/// fixed sequences) with `copies` of a region's reads carrying `alt`.
fn region_with_reads(contig_ref: &[u8], start: i32, end: i32, haps: &[Vec<u8>]) -> AssemblyRegion {
    let span = RegionSpan {
        contig: 0,
        start,
        end,
        active: true,
    };
    let mut region = AssemblyRegion::new(span, span.contig, contig_ref.len() as i32);
    region.contig_ref = Arc::from(contig_ref);
    let mut reads = Vec::new();
    for (i, h) in haps.iter().enumerate() {
        for c in 0..6 {
            let mut r = plain_read(h, 1);
            r.name = format!("h{i}c{c}").into_bytes();
            reads.push(Arc::new(r));
        }
    }
    region.reads = reads;
    region
}

/// Deterministic pseudo-random bases with no repeated 10-mer (checked).
fn unique_bases(len: usize, seed: u64) -> Vec<u8> {
    let mut g = XorShift64::new(seed);
    loop {
        let b: Vec<u8> = (0..len).map(|_| ACGT[rnd(&mut g, 4) as usize]).collect();
        let kmers: HashSet<&[u8]> = b.windows(10).collect();
        if kmers.len() == len - 9 {
            return b;
        }
    }
}

#[test]
fn reference_shorter_than_every_kmer_size_gives_only_the_reference() {
    let contig = b"ACGTTGCA".to_vec();
    let mut alt = contig.clone();
    alt[3] = b'A';
    let region = region_with_reads(&contig, 1, 8, &[alt]);
    let set = assemble_reads(&region, &header()).unwrap();
    assert_eq!(
        set.kmer_outcomes,
        vec![(10, KmerOutcome::Failed), (25, KmerOutcome::Failed)]
    );
    assert_eq!(set.haplotypes, vec![Haplotype::new(&contig, true)]);
    assert!(!set.is_variation_present());
}

#[test]
fn non_unique_reference_10mers_skip_k10() {
    // a 15-base repeat: non-unique at 10, unique at 25
    let mut contig = unique_bases(260, 7);
    let rep: Vec<u8> = contig[60..75].to_vec();
    contig[150..165].copy_from_slice(&rep);
    let mut alt = contig.clone();
    alt[110] = if alt[110] == b'A' { b'C' } else { b'A' };
    let region = region_with_reads(&contig, 101, 160, &[contig.clone(), alt.clone()]);
    let set = assemble_reads(&region, &header()).unwrap();
    assert_eq!(
        set.kmer_outcomes,
        vec![
            (10, KmerOutcome::NonUniqueReference),
            (25, KmerOutcome::Variation)
        ]
    );
    assert_eq!(set.haplotypes.len(), 2);
    assert!(set.haplotypes.iter().any(|h| !h.is_ref && h.bases == alt));
    assert_eq!(set.padded_reference_loc, (1, 260));
}

#[test]
fn escalation_when_no_first_round_graph() {
    // a 30-base repeat: non-unique at 10 and 25, unique from 35
    let mut contig = unique_bases(300, 11);
    let rep: Vec<u8> = contig[40..70].to_vec();
    contig[200..230].copy_from_slice(&rep);
    let mut alt = contig.clone();
    alt[150] = if alt[150] == b'A' { b'C' } else { b'A' };
    let region = region_with_reads(&contig, 101, 200, &[contig.clone(), alt.clone()]);
    let set = assemble_reads(&region, &header()).unwrap();
    assert_eq!(
        set.kmer_outcomes,
        vec![
            (10, KmerOutcome::NonUniqueReference),
            (25, KmerOutcome::NonUniqueReference),
            (35, KmerOutcome::Variation)
        ]
    );
    assert!(set.haplotypes.iter().any(|h| h.bases == alt));
}

#[test]
fn results_from_every_first_round_kmer_are_unioned() {
    let contig = unique_bases(240, 3);
    let mut alt = contig.clone();
    alt[120] = if alt[120] == b'A' { b'C' } else { b'A' };
    let region = region_with_reads(&contig, 101, 140, &[contig.clone(), alt.clone()]);
    let set = assemble_reads(&region, &header()).unwrap();
    assert_eq!(
        set.kmer_outcomes,
        vec![(10, KmerOutcome::Variation), (25, KmerOutcome::Variation)]
    );
    // the alt haplotype first, then the reference re-added after the first graph
    assert_eq!(set.haplotypes.len(), 2);
    assert_eq!(set.ref_index, 1);
    assert_eq!(set.haplotypes[0].bases, alt);
    assert_eq!(cigar_string(&set.haplotypes[0].cigar), "240M");
    assert_eq!(set.haplotypes[0].alignment_start_hap_wrt_ref, 0);
    assert_eq!(set.haplotypes[0].location, Some((0, 1, 240)));
    assert!(set.variation_present && set.is_variation_present());
    assert_eq!(set.full_reference_with_padding, contig);
    assert_eq!(set.region_reads.len(), 12);
}

#[test]
fn assembler_results_carry_statuses() {
    let contig = unique_bases(120, 5);
    let reads: Vec<HcRead> = (0..4).map(|_| plain_read(&contig, 1)).collect();
    let results = ReadThreadingAssembler::normal_mode()
        .assemble(&reads, &header(), &Haplotype::new(&contig, true))
        .unwrap();
    assert_eq!(results.len(), 2);
    assert!(results
        .iter()
        .all(|r| r.status == AssemblyStatus::AssembledSomeVariation));
    assert_eq!(
        results.iter().map(|r| r.kmer_size).collect::<Vec<_>>(),
        [10, 25]
    );
}

// ---- Region API: reference required, accessors -----------------------------------------------

#[test]
fn region_without_reference_is_an_error() {
    let contig = unique_bases(240, 3);
    let mut region = region_with_reads(&contig, 101, 140, std::slice::from_ref(&contig));
    region.contig_ref = Arc::from(Vec::new());
    let e = assemble_reads(&region, &header()).unwrap_err();
    assert!(e.to_string().contains("region has no reference"), "{e}");
    let e = assemble_region(&region, &header()).unwrap_err();
    assert!(e.to_string().contains("region has no reference"), "{e}");
}

#[test]
fn region_assembly_reference_accessors_match_the_untrimmed_set() {
    let contig = unique_bases(240, 3);
    let mut alt = contig.clone();
    alt[120] = if alt[120] == b'A' { b'C' } else { b'A' };
    let region = region_with_reads(&contig, 101, 140, &[contig.clone(), alt]);
    let ra = assemble_region(&region, &header()).unwrap().unwrap();
    assert_eq!(ra.full_reference_with_padding(), &contig[..]);
    assert_eq!(ra.padded_reference_loc(), (1, 240));
    assert_eq!(
        ra.full_reference_with_padding(),
        &ra.untrimmed.full_reference_with_padding[..]
    );
    assert_eq!(ra.padded_reference_loc(), ra.untrimmed.padded_reference_loc);
}

#[test]
fn assemble_region_with_calls_the_hook_once_before_finishing() {
    let contig = unique_bases(240, 3);
    let region = region_with_reads(&contig, 101, 140, std::slice::from_ref(&contig));
    let mut calls = 0;
    let mut hook = |r: &AssemblyRegion, set: &AssemblyResultSet| {
        calls += 1;
        assert_eq!(r.span.start, 101);
        assert!(!set.haplotypes.is_empty());
        Ok(())
    };
    let ra = assemble_region_with(&region, &header(), &mut hook).unwrap();
    assert!(ra.is_some());
    assert_eq!(calls, 1);
    // an inactive region never reaches the hook
    let mut inactive = region.clone();
    inactive.span.active = false;
    let mut hook = |_: &AssemblyRegion, _: &AssemblyResultSet| panic!("hook called");
    assert!(assemble_region_with(&inactive, &header(), &mut hook)
        .unwrap()
        .is_none());
}
