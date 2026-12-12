//! `rgatk_hc::flow::allele_filter`: flow mode's allele filtering (GATK's `AlleleFilteringHC`
//! `.filterAlleles` as `HaplotypeCallerEngine` runs it), against GATK 4.6.2.0:
//! `tests/data/flow_allele_filter.tsv`, written by `scripts/oracle/hc-flow-fixtures.jsh` (section
//! "filter").
//!
//! - Every case: the haplotypes' events, the output haplotype order (Java `HashMap` order), the
//!   output's reference index and values, the suspicious locations, the allele counts, and every
//!   iteration of every allele set (active alleles in `HashSet` order, their PLs, strand tables,
//!   SORs and the allele removed), from GATK's own debug log.
//! - `BaseUtils.equalUpToHmerChange` (runs of 128 and more) and `Haplotype.insertAllele`.
//! - A Java `HashMap` tree bin is modelled; haplotypes with equal hash codes meeting in one
//!   (an order Java takes from identity hash codes) are an error naming the region.
//! - The RPL ploidy is at least 2, so a haploid run filters as a diploid one.

mod common;

use std::collections::BTreeSet;
use std::sync::Arc;

use common::{f64_hex, fixture, java_bits};
use rgatk_hc::cigar::parse_cigar;
use rgatk_hc::events::event_map_from_haplotype;
use rgatk_hc::flow::allele_filter::{
    equal_up_to_hmer_change, filter_alleles, filter_alleles_traced, identify_bad_alleles,
    rpl_ploidy, AlleleFilterOutcome, FilterIteration,
};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::{HcError, HcRead, RegionSpan};
use rgatk_java::arrays_hash_code_bytes;
use rgatk_java::jformat::format_fixed;

const CONTIG: &str = "1";

fn read(name: &str, reverse: bool) -> Arc<HcRead> {
    let cigar = parse_cigar("10M").unwrap();
    Arc::new(HcRead {
        name: name.as_bytes().to_vec(),
        flags: if reverse { 0x10 } else { 0 },
        contig: 0,
        start: 1,
        end: 10,
        cigar,
        bases: vec![b'A'; 10],
        quals: vec![30; 10],
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Default::default(),
    })
}

/// One `fcase` of the fixture and its expected rows.
#[derive(Default)]
struct Case {
    name: String,
    ploidy: usize,
    ref_start: i32,
    loc: (i32, i32),
    full_ref: Vec<u8>,
    haps: Vec<Haplotype>,
    events: Vec<String>,
    strands: Vec<bool>,
    vals: Vec<Vec<f64>>,
    log: Vec<Vec<String>>,
    out: Vec<usize>,
    ref_out: Option<usize>,
    suspicious: BTreeSet<i32>,
    counts: (usize, usize),
    err: Option<String>,
}

impl Case {
    fn padded_ref_loc(&self) -> (i32, i32) {
        (
            self.ref_start,
            self.ref_start + self.full_ref.len() as i32 - 1,
        )
    }

    fn region(&self) -> RegionSpan {
        RegionSpan {
            contig: 0,
            start: self.loc.0,
            end: self.loc.1,
            active: true,
        }
    }

    fn likelihoods(&self) -> AlleleLikelihoods<usize> {
        let reads: Vec<Arc<HcRead>> = self
            .strands
            .iter()
            .enumerate()
            .map(|(i, &rev)| read(&format!("r{i}"), rev))
            .collect();
        let ref_index = self.haps.iter().position(|h| h.is_ref);
        let mut lk = AlleleLikelihoods::new((0..self.haps.len()).collect(), ref_index, reads);
        for (a, row) in self.vals.iter().enumerate() {
            for (r, &v) in row.iter().enumerate() {
                lk.set(a, r, v);
            }
        }
        lk
    }

    fn run(
        &self,
        input: &AlleleLikelihoods<usize>,
        ploidy: usize,
    ) -> Result<(AlleleFilterOutcome, Vec<Vec<FilterIteration>>), HcError> {
        filter_alleles_traced(
            input,
            &self.haps,
            &self.full_ref,
            self.padded_ref_loc(),
            ploidy,
            &self.region(),
            CONTIG,
        )
    }
}

fn cases() -> Vec<Case> {
    let mut cases: Vec<Case> = Vec::new();
    for line in fixture("flow_allele_filter.tsv").lines() {
        let r: Vec<&str> = line.split('\t').collect();
        match r[0] {
            "hmer" | "ins" => continue,
            "fcase" => {
                cases.push(Case {
                    name: r[1].to_string(),
                    ploidy: r[2].parse().unwrap(),
                    ref_start: r[3].parse().unwrap(),
                    loc: (r[4].parse().unwrap(), r[5].parse().unwrap()),
                    full_ref: r[6].as_bytes().to_vec(),
                    ..Case::default()
                });
                continue;
            }
            _ => {}
        }
        let c = cases.last_mut().unwrap();
        assert_eq!(r[1], c.name, "{line}");
        match r[0] {
            "fhap" => {
                assert_eq!(r[2].parse::<usize>().unwrap(), c.haps.len());
                let mut h = Haplotype::new(r[3].as_bytes(), r[4] == "true");
                h.location = Some((0, c.loc.0, c.loc.1));
                h.set_cigar(&parse_cigar(r[5]).unwrap()).unwrap();
                h.alignment_start_hap_wrt_ref = c.loc.0 - c.ref_start;
                c.haps.push(h);
            }
            "fev" => c.events.push(r[3].to_string()),
            "freads" => c.strands = r[2].chars().map(|s| s == 'R').collect(),
            "fvals" => {
                c.vals = r[2]
                    .split(';')
                    .map(|row| row.split(',').map(f64_hex).collect())
                    .collect()
            }
            "flog" => c.log.push(r[2..].iter().map(|s| s.to_string()).collect()),
            "fout" => c.out = r[2].split(',').map(|x| x.parse().unwrap()).collect(),
            "fref" => c.ref_out = r[2].parse().ok(),
            "fsusp" => {
                c.suspicious = if r[2] == "-" {
                    BTreeSet::new()
                } else {
                    r[2].split(',').map(|x| x.parse().unwrap()).collect()
                }
            }
            "ffilt" => c.counts = (r[2].parse().unwrap(), r[3].parse().unwrap()),
            "ferr" => c.err = Some(r[2].to_string()),
            other => panic!("unknown row {other}"),
        }
    }
    cases
}

/// GATK's log, cut into allele sets: a set's iterations run until one removes nothing.
fn gatk_sets(log: &[Vec<String>]) -> Vec<String> {
    let mut sets = Vec::new();
    let mut cur = String::new();
    let mut iteration_removed = false;
    let mut started = false;
    for l in log {
        if l[0] == "it" {
            if started && !iteration_removed {
                sets.push(std::mem::take(&mut cur));
            }
            started = true;
            iteration_removed = false;
        }
        if l[0] == "rm" {
            iteration_removed = true;
        }
        cur.push_str(&l.join(" "));
        cur.push('\n');
    }
    if started {
        sets.push(cur);
    }
    sets.sort();
    sets
}

/// rgatk's trace in the log's format, one string per allele set.
fn rgatk_sets(trace: &[Vec<FilterIteration>]) -> Vec<String> {
    let mut sets: Vec<String> = trace
        .iter()
        .map(|set| {
            let mut s = String::new();
            for it in set {
                s.push_str("it\n");
                for a in &it.alleles {
                    let e = &a.event;
                    s.push_str(&format!(
                        "m {} {} {} {} {}\n",
                        e.start,
                        String::from_utf8_lossy(&e.ref_allele),
                        String::from_utf8_lossy(&e.alt_allele),
                        a.alt_haplotypes,
                        a.not_haplotypes
                    ));
                }
                for a in &it.alleles {
                    s.push_str(&format!("pl {},{},{}\n", a.pls[0], a.pls[1], a.pls[2]));
                }
                for a in &it.alleles {
                    let t = a.table;
                    s.push_str(&format!(
                        "sor {},{},{},{} {}\n",
                        t[0][0],
                        t[0][1],
                        t[1][0],
                        t[1][1],
                        format_fixed(a.sor, 6)
                    ));
                }
                if let Some(e) = &it.removed {
                    s.push_str(&format!(
                        "rm {} {} {}\n",
                        e.start,
                        String::from_utf8_lossy(&e.ref_allele),
                        String::from_utf8_lossy(&e.alt_allele)
                    ));
                }
            }
            s
        })
        .collect();
    sets.sort();
    sets
}

fn check_outcome(c: &Case, outcome: &AlleleFilterOutcome, input: &AlleleLikelihoods<usize>) {
    let name = &c.name;
    assert_eq!(outcome.likelihoods.alleles, c.out, "{name}: output order");
    assert_eq!(
        outcome.likelihoods.reference_index, c.ref_out,
        "{name}: reference index"
    );
    assert_eq!(
        outcome.suspicious, c.suspicious,
        "{name}: suspicious locations"
    );
    assert_eq!(
        (outcome.assembled_haps, outcome.filtered_haps),
        c.counts,
        "{name}: counts"
    );
    assert_eq!(outcome.likelihoods.evidence_count(), input.evidence_count());
    for (k, &a) in outcome.likelihoods.alleles.iter().enumerate() {
        for r in 0..input.evidence_count() {
            assert_eq!(
                java_bits(outcome.likelihoods.get(k, r)),
                java_bits(input.get(a, r)),
                "{name}: value of allele {a}, read {r}"
            );
        }
    }
    assert!(
        outcome.likelihoods.shares_filtered_evidence_with(input),
        "{name}: the filtered evidence is shared, as marginalize shares it"
    );
}

#[test]
fn allele_filter_matches_gatk() {
    let cases = cases();
    assert!(cases.len() >= 70, "{} cases", cases.len());
    let mut removed = 0;
    let mut hap_counts = BTreeSet::new();
    for c in &cases {
        // the event maps rgatk builds are GATK's
        for (i, h) in c.haps.iter().enumerate() {
            let m = event_map_from_haplotype(h, &c.full_ref, c.ref_start).unwrap();
            let ev: Vec<String> = m
                .events()
                .map(|e| {
                    format!(
                        "{}:{}:{}",
                        e.start,
                        String::from_utf8_lossy(&e.ref_allele),
                        String::from_utf8_lossy(&e.alt_allele)
                    )
                })
                .collect();
            let ev = if ev.is_empty() {
                "-".to_string()
            } else {
                ev.join(",")
            };
            assert_eq!(ev, c.events[i], "{}: events of haplotype {i}", c.name);
        }
        let input = c.likelihoods();
        let got = c.run(&input, c.ploidy);
        if let Some(e) = &c.err {
            panic!(
                "{}: GATK failed ({e}); rgatk gave {:?}",
                c.name,
                got.map(|_| ())
            );
        }
        let (outcome, trace) = got.unwrap_or_else(|e| panic!("{}: {e}", c.name));
        check_outcome(c, &outcome, &input);
        assert_eq!(
            rgatk_sets(&trace),
            gatk_sets(&c.log),
            "{}: iterations",
            c.name
        );
        // the untraced entry point gives the same outcome
        let plain = filter_alleles(
            &input,
            &c.haps,
            &c.full_ref,
            c.padded_ref_loc(),
            c.ploidy,
            &c.region(),
            CONTIG,
        )
        .unwrap();
        check_outcome(c, &plain, &input);
        removed += outcome.filtered_haps;
        hap_counts.insert(c.haps.len());
    }
    // coverage: removals happen, and the tables grow past 16 and 32 entries
    assert!(removed > 100, "{removed} haplotypes removed");
    assert!(
        hap_counts.contains(&13) && hap_counts.contains(&25),
        "{hap_counts:?}"
    );
}

#[test]
fn rpl_ploidy_two_at_haploid() {
    assert_eq!(rpl_ploidy(1), 2);
    assert_eq!(rpl_ploidy(2), 2);
    assert_eq!(rpl_ploidy(3), 3);
    // a haploid run's RPL genotyping is the diploid one: its outcome is the diploid fixture's
    let mut n = 0;
    for c in cases().iter().filter(|c| c.ploidy == 2) {
        let input = c.likelihoods();
        let (outcome, trace) = c.run(&input, rpl_ploidy(1)).unwrap();
        check_outcome(c, &outcome, &input);
        assert_eq!(
            rgatk_sets(&trace),
            gatk_sets(&c.log),
            "{}: iterations",
            c.name
        );
        n += 1;
    }
    assert!(n > 60);
}

#[test]
fn equal_up_to_hmer_change_matches_gatk() {
    let mut n = 0;
    let mut long_runs = 0;
    for line in fixture("flow_allele_filter.tsv").lines() {
        let r: Vec<&str> = line.split('\t').collect();
        if r[0] != "hmer" {
            continue;
        }
        let want = r[3] == "true";
        assert_eq!(
            equal_up_to_hmer_change(r[1].as_bytes(), r[2].as_bytes()),
            want,
            "{} / {}",
            r[1],
            r[2]
        );
        n += 1;
        if r[1].contains(&"A".repeat(128)) {
            long_runs += 1;
        }
    }
    assert!(
        n > 300 && long_runs >= 8,
        "{n} rows, {long_runs} with long runs"
    );
}

#[test]
fn insert_allele_matches_gatk() {
    let mut n = 0;
    for line in fixture("flow_allele_filter.tsv").lines() {
        let r: Vec<&str> = line.split('\t').collect();
        if r[0] != "ins" {
            continue;
        }
        let start: i32 = r[3].parse().unwrap();
        let mut h = Haplotype::new(r[1].as_bytes(), true);
        h.location = Some((0, start, start + 1000));
        h.set_cigar(&parse_cigar(r[2]).unwrap()).unwrap();
        let got = match h.insert_allele(r[4].as_bytes(), r[5].as_bytes(), r[6].parse().unwrap()) {
            Ok(Some(x)) => format!("{}|{}", String::from_utf8_lossy(&x.bases), x.is_ref),
            Ok(None) => "null".to_string(),
            Err(e) => format!("ERR {e}"),
        };
        assert_eq!(got, r[7], "{line}");
        n += 1;
    }
    assert!(n >= 18, "{n} rows");
}

#[test]
fn identify_bad_alleles_orders_candidates() {
    // stable sort by RPL; from the end while above -30 (equal RPLs: the later index first);
    // then high SOR from the end, not yet listed
    assert_eq!(
        identify_bad_alleles(&[-5, -40, -5, 10], &[0.0, 4.0, 5.0, 0.0], 30.0, 3.0),
        vec![3, 2, 0, 1]
    );
    assert_eq!(
        identify_bad_alleles(&[-5, -40], &[0.0, 4.0], 1.0, i32::MAX as f64),
        Vec::<usize>::new()
    );
    assert_eq!(
        identify_bad_alleles(&[0, -1], &[0.0, 0.0], 1.0, 3.0),
        vec![0]
    );
}

/// `h ^ (h >>> 16)`.
fn spread(h: i32) -> i32 {
    h ^ (((h as u32) >> 16) as i32)
}

/// 48 haplotypes (a 128-bin `activeHaplotypes` table) on a 74-base reference, 9 of them (2-SNP
/// variants) in one bin; `pair`, if given, replaces two of those nine by two 3-SNP variants with
/// one hash code (`Arrays.hashCode` collides) in that bin. Filtered at ploidy 2 over `chrT:25-60`.
fn filter_tree_bin_case(pair: Option<[&[u8]; 2]>) -> Result<AlleleFilterOutcome, HcError> {
    let loc_ref = b"CGTAGCTTGACCTAGGCATCGAGCTACTGACGTTAGCCATGGTACGTTATGCATGCAGTCCGATCGATCAGG";
    let mut full_ref = b"GATTACAGGC".to_vec();
    full_ref.extend_from_slice(loc_ref);
    full_ref.extend_from_slice(b"TTGACCGATC");
    let (ref_start, loc) = (1, (11, 10 + loc_ref.len() as i32));
    let bin_of = |b: &[u8]| (spread(arrays_hash_code_bytes(b)) & 127) as usize;
    let target = pair.map(|p| bin_of(p[0]));
    let mut by_bin: Vec<Vec<Vec<u8>>> = vec![Vec::new(); 128];
    let wanted = if pair.is_some() { 7 } else { 9 };
    'search: for i in 2..loc_ref.len() - 2 {
        for j in i + 3..loc_ref.len() - 2 {
            for (bi, bj) in [(b'A', b'C'), (b'G', b'T'), (b'T', b'A')] {
                if loc_ref[i] == bi || loc_ref[j] == bj {
                    continue;
                }
                let mut b = loc_ref.to_vec();
                b[i] = bi;
                b[j] = bj;
                let bin = bin_of(&b);
                by_bin[bin].push(b);
                if by_bin[bin].len() == wanted && target.is_none_or(|t| t == bin) {
                    break 'search;
                }
            }
        }
    }
    let full_bin = by_bin
        .iter()
        .enumerate()
        .position(|(k, v)| v.len() == wanted && target.is_none_or(|t| t == k))
        .expect("a full bin");
    let mut bases: Vec<Vec<u8>> = by_bin[full_bin].clone();
    if let Some(p) = pair {
        assert_eq!(arrays_hash_code_bytes(p[0]), arrays_hash_code_bytes(p[1]));
        assert_ne!(p[0], p[1]);
        bases.extend(p.iter().map(|b| b.to_vec()));
    }
    for (k, v) in by_bin.iter().enumerate() {
        if k != full_bin {
            for b in v.iter().take(2) {
                if bases.len() < 47 {
                    bases.push(b.clone());
                }
            }
        }
    }
    assert_eq!(bases.len(), 47);
    let mut haps: Vec<Haplotype> = std::iter::once(loc_ref.to_vec())
        .chain(bases)
        .enumerate()
        .map(|(i, b)| {
            let mut h = Haplotype::new(&b, i == 0);
            h.location = Some((0, loc.0, loc.1));
            h.set_cigar(&parse_cigar(&format!("{}M", b.len())).unwrap())
                .unwrap();
            h.alignment_start_hap_wrt_ref = loc.0 - ref_start;
            h
        })
        .collect();
    haps.rotate_left(5);
    let reads: Vec<Arc<HcRead>> = (0..6).map(|i| read(&format!("r{i}"), i % 2 == 1)).collect();
    let ref_index = haps.iter().position(|h| h.is_ref);
    let mut lk = AlleleLikelihoods::new((0..haps.len()).collect(), ref_index, reads);
    for a in 0..haps.len() {
        for r in 0..6 {
            lk.set(a, r, -(((a * 7 + r * 3) % 11) as f64));
        }
    }
    let region = RegionSpan {
        contig: 0,
        start: 25,
        end: 60,
        active: true,
    };
    let full_end = ref_start + full_ref.len() as i32 - 1;
    filter_alleles(
        &lk,
        &haps,
        &full_ref,
        (ref_start, full_end),
        2,
        &region,
        "chrT",
    )
}

#[test]
fn tree_bin_with_distinct_hashes_is_modelled() {
    // 9 haplotypes with distinct hash codes in one bin: a tree bin, ordered by the hashes.
    let outcome = filter_tree_bin_case(None).expect("a tree bin of distinct hashes is modelled");
    assert_eq!(outcome.assembled_haps, 48);
    assert_eq!(
        outcome.likelihoods.number_of_alleles() + outcome.filtered_haps,
        48
    );
}

#[test]
fn tree_bin_with_equal_hashes_is_an_error() {
    // Two haplotypes whose bases differ but whose Arrays.hashCode is equal (2372466248 as
    // unsigned), with 7 more in their bin: Java orders them by identity hash codes.
    let a = b"CGGAGCTTGACCTAGGCATCGAGCCACTGACGTTAGCCATGGTACGTTATGCATGCAGTCCGATCTATCAGG";
    let b = b"CGAAGCTTGACCTAGGCATCGAGCTACTGACATTAGCCCTGGTACGTTATGCATGCAGTCCGATCGATCAGG";
    match filter_tree_bin_case(Some([a, b])) {
        Err(HcError::Internal(m)) => assert_eq!(
            m,
            "Java HashMap tree bin with equal hash codes in allele filtering at chrT:25-60 \
             (the order depends on identity hash codes)"
        ),
        other => panic!(
            "expected the equal-hash tree-bin error, got {:?}",
            other.map(|o| o.likelihoods.alleles)
        ),
    }
}
