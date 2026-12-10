// Ported from GATK 4.6.2.0 GenotypeAlleleCountsUnitTest.java, GenotypeIndexCalculatorUnitTest.java and GenotypeLikelihoodCalculatorUnitTest.java (test cases; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::genotype_counts` and `rgatk_hc::genotype_likelihoods` against GATK 4.6.2.0's real
//! `GenotypeAlleleCounts`, `GenotypeIndexCalculator` and `GenotypeLikelihoodCalculator`: explicit
//! cases in `tests/data/genotype_values.tsv` and digests over generated inputs in
//! `tests/data/genotype_digests.tsv` (both written by `scripts/oracle/hc-genotype-fixtures.jsh`,
//! whose matrix generator `gen_matrix` twins draw for draw), plus ports of GATK's unit tests.

mod common;

use common::{f64_hex_list, fixture, hex, same_f64, Fnv64, XorShift64, SEED};
use rgatk_hc::gatk_math::{approximate_log10_sum_log10, pls_from_log10};
use rgatk_hc::genotype_counts::*;
use rgatk_hc::genotype_likelihoods::compute_log10_genotype_likelihoods_from_rows;
use rgatk_java::commons_math::combinatorics;
use rgatk_java::jmath;

fn rnd(g: &mut XorShift64, n: u64) -> usize {
    ((g.next_u64() >> 1) % n) as usize
}

#[allow(clippy::needless_range_loop)] // read-major draws, as the jsh twin
/// Twin of the jsh `genMatrix`: `(ploidy, rows[allele][read], reads)`.
fn gen_matrix(g: &mut XorShift64) -> (usize, Vec<Vec<f64>>, usize) {
    let ploidy = 1 + rnd(g, 4);
    let na = 2 + rnd(g, 6);
    let nr = rnd(g, 61);
    let mut m = vec![vec![0.0; nr]; na];
    for r in 0..nr {
        let all = rnd(g, 100) == 0;
        for row in m.iter_mut() {
            let v = rnd(g, 3000);
            let ni = rnd(g, 200) == 0;
            row[r] = if all || ni {
                f64::NEG_INFINITY
            } else {
                -(v as f64 / 100.0)
            };
        }
    }
    (ploidy, m, nr)
}

fn rows(name: &str) -> Vec<Vec<String>> {
    fixture(name)
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

#[test]
fn explicit_genotype_likelihoods_match_gatk() {
    let mut g = XorShift64::new(SEED);
    let mut cases = Vec::new();
    for f in rows("genotype_values.tsv") {
        if f[0] == "case" {
            cases.push(f);
        }
    }
    assert_eq!(cases.len(), 150);
    let mut matrices = Vec::new();
    for _ in 0..cases.len() {
        matrices.push(gen_matrix(&mut g));
    }
    let mut with_nan = 0;
    for (f, (ploidy, m, nr)) in cases.iter().zip(matrices) {
        let c: usize = f[1].parse().unwrap();
        assert_eq!(f[2].parse::<usize>().unwrap(), ploidy, "case {c} twin");
        assert_eq!(f[3].parse::<usize>().unwrap(), m.len(), "case {c} twin");
        assert_eq!(f[4].parse::<usize>().unwrap(), nr, "case {c} twin");
        let want = f64_hex_list(&f[5]);
        let got = compute_log10_genotype_likelihoods_from_rows(ploidy, &m, nr).unwrap();
        assert_eq!(got.len(), want.len(), "case {c}");
        for (i, (a, b)) in got.iter().zip(&want).enumerate() {
            assert!(
                same_f64(*a, *b),
                "case {c} genotype {i}: {} vs {}",
                hex(*a),
                hex(*b)
            );
            if a.is_nan() {
                with_nan += 1;
            }
        }
        let want_pl: Vec<i32> = f[6].split(',').map(|x| x.parse().unwrap()).collect();
        assert_eq!(pls_from_log10(&got), want_pl, "case {c} PLs");
    }
    assert!(with_nan > 0, "the all -inf read path must be exercised");
}

#[test]
fn generated_genotype_likelihoods_match_gatk_digest() {
    let mut g = XorShift64::new(SEED);
    let mut d = Fnv64::new();
    let mut n = 0;
    for _ in 0..50_000 {
        let (ploidy, m, nr) = gen_matrix(&mut g);
        let gl = compute_log10_genotype_likelihoods_from_rows(ploidy, &m, nr).unwrap();
        let pl = pls_from_log10(&gl);
        for x in &gl {
            d.f64(*x);
        }
        for p in &pl {
            d.i64(*p as i64);
        }
        n += 1;
    }
    let want = rows("genotype_digests.tsv")
        .into_iter()
        .find(|f| f[0] == "gl")
        .unwrap();
    assert_eq!(want[1].parse::<usize>().unwrap(), n);
    assert_eq!(format!("{:016x}", d.finish()), want[2]);
}

#[test]
fn genotype_alleles_counts_and_index_match_gatk() {
    let mut seen = 0;
    for f in rows("genotype_values.tsv") {
        if f[0] != "gac" {
            continue;
        }
        let (p, a, idx): (usize, usize, usize) = (
            f[1].parse().unwrap(),
            f[2].parse().unwrap(),
            f[3].parse().unwrap(),
        );
        let gac = GenotypeAlleleCounts::iterate(p, a)
            .unwrap()
            .nth(idx)
            .unwrap();
        assert_eq!(gac.to_unphased_genotype_string(), f[4]);
        assert_eq!(gac.index(), idx);
        assert!(same_f64(
            gac.compute_log10_combination_count(),
            common::f64_hex(&f[5])
        ));
        assert_eq!(alleles_to_index(&gac.allele_indices()).unwrap(), idx);
        assert_eq!(f[6].parse::<usize>().unwrap(), idx);
        assert_eq!(GenotypeAlleleCounts::from_index(p, idx).unwrap(), gac);
        seen += 1;
    }
    assert_eq!(seen, 121);

    let mut d = Fnv64::new();
    let mut total = 0;
    for p in 1..=7 {
        for a in 1..=8 {
            for mut gac in GenotypeAlleleCounts::iterate(p, a).unwrap() {
                d.i64(gac.index() as i64);
                d.bytes(gac.to_unphased_genotype_string().as_bytes());
                d.f64(gac.log10_combination_count());
                total += 1;
            }
        }
    }
    let want = rows("genotype_digests.tsv")
        .into_iter()
        .find(|f| f[0] == "gac")
        .unwrap();
    assert_eq!(want[1].parse::<usize>().unwrap(), total);
    assert_eq!(format!("{:016x}", d.finish()), want[2]);
}

#[test]
fn max_acceptable_allele_count_matches_gatk() {
    let mut n = 0;
    for f in rows("genotype_values.tsv") {
        if f[0] == "maxac" {
            let p: usize = f[1].parse().unwrap();
            let m: i32 = f[2].parse().unwrap();
            assert_eq!(
                compute_max_acceptable_allele_count(p, m).unwrap(),
                f[3].parse::<usize>().unwrap(),
                "ploidy {p} max {m}"
            );
            n += 1;
        }
    }
    assert_eq!(n, 60);
}

// ---- GenotypeAlleleCountsUnitTest ports -------------------------------------------------------

const MAXIMUM_ALLELE_INDEX: usize = 10;

#[test]
fn first_genotype() {
    for ploidy in [1usize, 2, 3, 7, 10] {
        let mut s = GenotypeAlleleCounts::first(ploidy);
        assert_eq!(s.ploidy(), ploidy);
        assert_eq!(s.distinct_allele_count(), 1);
        assert_eq!(s.log10_combination_count(), 0.0);
        assert_eq!(s.allele_count_at(0).unwrap(), ploidy);
        assert_eq!(s.allele_count_for(0), ploidy);
        assert_eq!(s.allele_rank_for(0), 0);
        assert_eq!(s.allele_rank_for(1), -2);
        assert!(s.contains_allele(0) && !s.contains_allele(1));
        assert_eq!(s.allele_index_at(0).unwrap(), 0);
        assert_eq!((s.maximum_allele_index(), s.minimum_allele_index()), (0, 0));
        assert_eq!(s.compare(&s), std::cmp::Ordering::Equal);
        assert_eq!(s.index(), 0);
        assert_eq!(s.allele_indices(), vec![0; ploidy]);
        assert_eq!(s.to_unphased_genotype_string(), vec!["0"; ploidy].join("/"));
        assert!(s.allele_index_at(1).is_err());
    }
    // ploidy 0: one genotype, increase does nothing
    let mut z = GenotypeAlleleCounts::first(0);
    z.increase();
    assert_eq!(z, GenotypeAlleleCounts::first(0));
    assert_eq!(z.distinct_allele_count(), 0);
    assert_eq!(z.index(), 0);
    assert_eq!(z.to_unphased_genotype_string(), "");
    assert_eq!(z.maximum_allele_index(), -1);
}

#[test]
fn next_and_increase_follow_gatk_invariants() {
    for ploidy in [1usize, 2, 3, 7, 10] {
        let mut by_next = GenotypeAlleleCounts::first(ploidy);
        let mut by_increase = GenotypeAlleleCounts::first(ploidy);
        loop {
            let current = by_next.clone();
            let next = current.next();
            by_increase.increase();
            assert_eq!(next, by_increase);
            assert_eq!(next.index(), by_increase.index());
            if next.contains_allele(MAXIMUM_ALLELE_INDEX + 1) {
                break;
            }
            assert_eq!(next.index(), current.index() + 1);
            assert_eq!(next.compare(&current), std::cmp::Ordering::Greater);
            assert_ne!(next, current);
            let total: usize = next.pairs().iter().map(|p| p.1).sum();
            assert_eq!(total, ploidy);
            if ploidy == 1 {
                assert_eq!(
                    next.minimum_allele_index(),
                    current.minimum_allele_index() + 1
                );
            } else if current.distinct_allele_count() == 1 {
                assert_eq!(
                    next.maximum_allele_index(),
                    current.maximum_allele_index() + 1
                );
                assert_eq!(next.distinct_allele_count(), 2);
                assert_eq!(next.minimum_allele_index(), 0);
            } else {
                assert_eq!(next.maximum_allele_index(), current.maximum_allele_index());
                let c0 = current.allele_count_at(0).unwrap();
                assert_eq!(
                    next.minimum_allele_index(),
                    if c0 > 1 {
                        0
                    } else if c0 == 1 {
                        current.minimum_allele_index() + 1
                    } else {
                        current.minimum_allele_index()
                    }
                );
            }
            if ploidy >= 2 {
                let min = current.minimum_allele_index() as usize;
                assert_eq!(next.allele_count_for(0), current.allele_count_for(min) - 1);
                assert_eq!(
                    next.allele_count_for(min + 1),
                    current.allele_count_for(min + 1) + 1
                );
                for &(a, c) in next.pairs() {
                    assert_eq!(next.allele_count_for(a), c);
                    if a > min + 1 {
                        assert_eq!(c, current.allele_count_for(a));
                    }
                }
                // absent alleles
                let mut absent = Vec::new();
                next.for_each_absent_allele_index(|a| absent.push(a), MAXIMUM_ALLELE_INDEX + 1);
                assert_eq!(
                    absent.len() + next.distinct_allele_count().min(MAXIMUM_ALLELE_INDEX + 1),
                    MAXIMUM_ALLELE_INDEX + 1
                );
            }
            by_next = next;
        }
    }
}

#[test]
fn log10_combination_counts() {
    // ploidy 2: log10(2) for hets, ploidy 3: log10(6) / log10(3)
    let eps = 1.0e-15;
    for gac in GenotypeAlleleCounts::iterate(2, 6).unwrap() {
        let want = if gac.distinct_allele_count() == 2 {
            jmath::log10(2.0)
        } else {
            0.0
        };
        assert!((gac.compute_log10_combination_count() - want).abs() < eps);
    }
    for gac in GenotypeAlleleCounts::iterate(3, 6).unwrap() {
        let want = match gac.distinct_allele_count() {
            3 => jmath::log10(6.0),
            2 => jmath::log10(6.0) - jmath::log10(2.0),
            _ => 0.0,
        };
        assert!((gac.compute_log10_combination_count() - want).abs() < eps);
    }
    let all_distinct = GenotypeAlleleCounts::iterate(7, 8)
        .unwrap()
        .find(|g| g.distinct_allele_count() == 7)
        .unwrap();
    assert!(
        (all_distinct.compute_log10_combination_count()
            - log_to_log10(combinatorics::factorial_log(7)))
        .abs()
            < eps
    );
}

#[test]
fn genotype_string_order() {
    let table: [(usize, &[&str]); 3] = [
        (1, &["0", "1", "2", "3", "4"]),
        (
            2,
            &[
                "0/0", "0/1", "1/1", "0/2", "1/2", "2/2", "0/3", "1/3", "2/3", "3/3",
            ],
        ),
        (
            3,
            &[
                "0/0/0", "0/0/1", "0/1/1", "1/1/1", "0/0/2", "0/1/2", "1/1/2", "0/2/2", "1/2/2",
                "2/2/2",
            ],
        ),
    ];
    for (p, want) in table {
        let got: Vec<String> = GenotypeAlleleCounts::iterate(p, 5)
            .unwrap()
            .take(want.len())
            .map(|g| g.to_unphased_genotype_string())
            .collect();
        assert_eq!(got, want);
    }
}

#[test]
fn rank_and_range_errors() {
    let first = GenotypeAlleleCounts::first(2);
    assert!(first.allele_index_at(5).is_err());
    assert!(first.allele_count_at(5).is_err());
}

// ---- GenotypeIndexCalculatorUnitTest ports ----------------------------------------------------

#[test]
fn index_of_first_genotype_with_allele_table() {
    for (p, a, want) in [
        (1, 0, 0),
        (1, 5, 5),
        (2, 0, 0),
        (2, 1, 1),
        (2, 2, 3),
        (4, 0, 0),
        (4, 1, 1),
        (4, 2, 5),
        (4, 3, 15),
    ] {
        assert_eq!(index_of_first_genotype_with_allele(p, a).unwrap(), want);
    }
}

#[test]
fn genotype_count_recursion_and_overflow() {
    for (p, a) in [(1, 1), (1, 5), (2, 1), (2, 5), (3, 5)] {
        let direct = genotype_count(p, a).unwrap();
        if p == 1 {
            assert_eq!(direct, a);
        } else {
            let rec: usize = 1
                + (0..p)
                    .map(|n| genotype_count(p - n, a - 1).unwrap())
                    .sum::<usize>();
            assert_eq!(direct, rec);
        }
    }
    assert!(genotype_count(10_000, 10_000).is_err());
}

#[test]
fn alleles_and_counts_to_index() {
    let alleles: [(&[usize], usize); 14] = [
        (&[0], 0),
        (&[0, 0], 0),
        (&[0, 0, 0], 0),
        (&[0, 1], 1),
        (&[1, 0], 1),
        (&[1, 1], 2),
        (&[100], 100),
        (&[0, 100], 5050),
        (&[100, 0], 5050),
        (&[0, 1, 2], 5),
        (&[2, 0, 0], 4),
        (&[1, 2, 1], 6),
        (&[2, 1, 2], 8),
        (&[2, 2, 2], 9),
    ];
    for (a, want) in alleles {
        assert_eq!(alleles_to_index(a).unwrap(), want, "{a:?}");
    }
    let counts: [(&[usize], usize); 14] = [
        (&[0, 1], 0),
        (&[0, 2], 0),
        (&[0, 3], 0),
        (&[0, 1, 1, 1], 1),
        (&[1, 1, 0, 1], 1),
        (&[1, 2], 2),
        (&[100, 1], 100),
        (&[0, 1, 100, 1], 5050),
        (&[100, 1, 0, 1], 5050),
        (&[0, 1, 1, 1, 2, 1], 5),
        (&[2, 1, 0, 2], 4),
        (&[1, 2, 2, 1], 6),
        (&[2, 2, 1, 1], 8),
        (&[2, 3], 9),
    ];
    for (c, want) in counts {
        assert_eq!(allele_counts_to_index(c).unwrap(), want, "{c:?}");
    }
    assert!(allele_counts_to_index(&[0, 1, 2]).is_err());
}

#[test]
fn max_acceptable_allele_count_table() {
    for (p, want) in [(1, 1024), (2, 44), (3, 17), (10, 5), (20, 3), (100, 2)] {
        assert_eq!(compute_max_acceptable_allele_count(p, 1024).unwrap(), want);
    }
}

#[test]
fn new_to_old_genotype_map_table() {
    let cases: [(usize, &[usize], &[usize]); 8] = [
        (1, &[0], &[0]),
        (1, &[1], &[1]),
        (2, &[0], &[0]),
        (2, &[1], &[2]),
        (2, &[2], &[5]),
        (2, &[0, 1], &[0, 1, 2]),
        (2, &[1, 0], &[2, 1, 0]),
        (2, &[0, 2], &[0, 3, 5]),
    ];
    for (p, map, want) in cases {
        assert_eq!(new_to_old_genotype_map(p, map).unwrap(), want);
    }
}

#[test]
fn from_index_inverts_index() {
    for p in 1..=5 {
        for gac in GenotypeAlleleCounts::iterate(p, 6).unwrap() {
            assert_eq!(
                GenotypeAlleleCounts::from_index(p, gac.index()).unwrap(),
                gac
            );
        }
    }
}

// ---- GenotypeLikelihoodCalculatorUnitTest port ------------------------------------------------

#[test]
#[allow(clippy::needless_range_loop)]
fn likelihood_calculation_matches_direct_formula() {
    let mut g = XorShift64::new(0x1234_5678_9ABC_DEF1);
    for ploidy in [1usize, 2, 3, 20] {
        for alleles in [1usize, 2, 5, 6] {
            for nr in [10usize, 100, 50, 0, 1, 2, 3, 4, 20] {
                let m: Vec<Vec<f64>> = (0..alleles)
                    .map(|_| {
                        (0..nr)
                            .map(|_| -(rnd(&mut g, 3000) as f64 / 100.0))
                            .collect()
                    })
                    .collect();
                let got = compute_log10_genotype_likelihoods_from_rows(ploidy, &m, nr).unwrap();
                for gac in GenotypeAlleleCounts::iterate(ploidy, alleles).unwrap() {
                    // GATK's test uses approximateLog10SumLog10 over the components; the
                    // multiallelic path computes the exact value, hence the 1e-4 relative bound.
                    let mut total = 0.0;
                    for r in 0..nr {
                        let comps: Vec<f64> = gac
                            .pairs()
                            .iter()
                            .map(|&(a, c)| m[a][r] + jmath::log10(c as f64))
                            .collect();
                        let mut acc = comps[0];
                        for &c in &comps[1..] {
                            acc = approximate_log10_sum_log10(acc, c);
                        }
                        total += acc - jmath::log10(ploidy as f64);
                    }
                    let gl = got[gac.index()];
                    assert!(
                        (gl - total).abs() <= 0.0001 * total.abs() + 1e-9,
                        "ploidy {ploidy} alleles {alleles} reads {nr} gt {}: {gl} vs {total}",
                        gac.to_unphased_genotype_string()
                    );
                }
            }
        }
    }
}
