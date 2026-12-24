//! The GenotypeGVCFs oracle goldens (GATK 4.6.2.0, `tests/golden/ggvcf/`, written by
//! `scripts/oracle/make-ggvcf-cases.sh` from `tests/fixtures/ggvcf/cases.tsv` and the plan-6 GVCF
//! goldens) and what they answer: every question of the recon's §13
//! (`docs/superpowers/research/2026-12-11-genotypegvcfs/genotypegvcfs.md`) that an oracle case
//! settles is asserted here on GATK's files only, with the question named in the message. Then
//! rgatk's whole run is compared with every golden (`ggvcf_matches_gatk_goldens`). The flow cases
//! (plan 3c-2): the `flow.*` goldens of GATK's flow gVCFs, the flow INFO keys GATK keeps and drops
//! (`flow_info_keys_in_goldens`), and `flow_p1_note`, GATK on rgatk's ploidy-1 flow gVCF, whose
//! `##rgatkNote` both tools pass through (`flow_note_survives_genotype_gvcfs`).

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use common::ggvcfcases::{
    check_ggvcf_cases, ggvcf_case, ggvcf_cases, ggvcf_golden, ggvcf_golden_exit, has_ggvcf_golden,
    records, reference_for,
};
use rgatk_hc::ggvcf::GgvcfTuning;
use rgatk_java::jformat::format_fixed;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// One record line of a golden, split into its columns.
struct Rec<'a> {
    f: Vec<&'a str>,
}

impl<'a> Rec<'a> {
    fn alt(&self) -> &'a str {
        self.f[4]
    }

    fn qual(&self) -> &'a str {
        self.f[5]
    }

    /// The INFO value of `key` (`""` for a flag), or `None`.
    fn info(&self, key: &str) -> Option<&'a str> {
        self.f[7]
            .split(';')
            .find_map(|kv| match kv.split_once('=') {
                Some((k, v)) if k == key => Some(v),
                None if kv == key => Some(""),
                _ => None,
            })
    }

    /// The sample's value of FORMAT `key`, or `None`.
    fn sample(&self, key: &str) -> Option<&'a str> {
        let i = self.f[8].split(':').position(|k| k == key)?;
        self.f[9].split(':').nth(i)
    }
}

/// The records of golden `case`, by `contig:pos`.
fn golden_records(case: &str) -> HashMap<String, Vec<String>> {
    let vcf = ggvcf_golden(case, "vcf");
    let mut by = HashMap::new();
    for l in records(&vcf) {
        let f: Vec<String> = l.split('\t').map(str::to_string).collect();
        let key = format!("{}:{}", f[0], f[1]);
        assert!(
            by.insert(key, f).is_none(),
            "{case}: two records at one position"
        );
    }
    by
}

fn rec<'a>(recs: &'a HashMap<String, Vec<String>>, case: &str, at: &str) -> Rec<'a> {
    let f = recs
        .get(at)
        .unwrap_or_else(|| panic!("{case}: no record at {at}"));
    Rec {
        f: f.iter().map(String::as_str).collect(),
    }
}

fn header(vcf: &[u8]) -> Vec<String> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

/// rgatk GenotypeGVCFs writes every golden byte for byte (header and records), and fails every
/// `fail:` case with GATK's text, leaving no output behind: at 1, 2, 3 and 8 threads, with chunks
/// of one record (so a deletion and the `*` it covers are in different chunks, Review Focus 1),
/// two records and the default.
#[test]
fn ggvcf_matches_gatk_goldens() {
    for chunk_records in [1, 2, GgvcfTuning::default().chunk_records] {
        let tuning = GgvcfTuning {
            chunk_records,
            ..GgvcfTuning::default()
        };
        let written = check_ggvcf_cases(&[1, 2, 3, 8], tuning);
        // the records of the 144 ok goldens: 106 before plan 3c-2 (330 records), the 36 flow.*
        // goldens (87, and 116 from the two jukebox ones) and flow_p1_note (1)
        assert_eq!(written, 534, "chunks of {chunk_records}");
    }
}

#[test]
fn goldens_are_complete() {
    let cases = ggvcf_cases();
    // 25 cases of cases.tsv (17 fixtures, 2 more ok runs, 6 failures), the 89 ok rows of
    // gvcf_cases.tsv and the 36 ok/ok+note GVCF rows of flow_cases.tsv
    assert_eq!(cases.len(), 150, "cases");
    assert_eq!(
        cases.iter().filter(|c| c.name.starts_with("hc.")).count(),
        89
    );
    assert_eq!(
        cases.iter().filter(|c| c.name.starts_with("flow.")).count(),
        36
    );
    for case in &cases {
        let exit = ggvcf_golden_exit(case);
        match case.expect.strip_prefix("fail:") {
            None => {
                assert_eq!(case.expect, "ok", "{}", case.name);
                assert_eq!(exit, 0, "{}: GATK's exit", case.name);
                assert!(
                    has_ggvcf_golden(&case.name, "vcf"),
                    "{}: no .vcf",
                    case.name
                );
                assert!(!has_ggvcf_golden(&case.name, "error"), "{}", case.name);
            }
            Some(text) => {
                assert_eq!(exit, 2, "{}: GATK's exit (a user error)", case.name);
                let error = String::from_utf8(ggvcf_golden(&case.name, "error")).unwrap();
                assert!(
                    error.contains(text),
                    "{}: {error:?} lacks {text:?}",
                    case.name
                );
            }
        }
        assert!(
            case.input.is_file(),
            "{}: {}",
            case.name,
            case.input.display()
        );
    }
}

/// The committed inputs are the fixtures bgzipped (the oracle script builds them only when
/// missing, so a fixture edit must come with a rebuilt input), indexed where the case says so.
#[test]
fn inputs_match_fixtures() {
    let fixtures = root().join("tests/fixtures/ggvcf");
    let rows: Vec<(String, String)> = fs::read_to_string(fixtures.join("cases.tsv"))
        .unwrap()
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[1].to_string())
        })
        .collect();
    for (name, spec) in rows {
        let case = ggvcf_case(&name);
        let tbi = Path::new(&format!("{}.tbi", case.input.display())).is_file();
        let (kind, fx) = spec.split_once(':').unwrap();
        if kind == "plain" {
            assert!(!tbi, "{spec}");
            continue;
        }
        assert_eq!(tbi, kind == "bgzf", "{spec}: .tbi");
        let mut text = Vec::new();
        std::io::Read::read_to_end(
            &mut noodles::bgzf::io::Reader::new(fs::File::open(&case.input).unwrap()),
            &mut text,
        )
        .unwrap();
        let fixture = fs::read(fixtures.join(format!("{fx}.g.vcf"))).unwrap();
        assert!(text == fixture, "{spec}: the input is not the fixture");
    }
}

#[test]
fn reference_copies_lack_one_file() {
    let dir = tempfile::tempdir().unwrap();
    for (name, missing, kept) in [
        ("err_nodict", "ref_asm.dict", "ref_asm.fa.fai"),
        ("err_nofai", "ref_asm.fa.fai", "ref_asm.dict"),
    ] {
        let sub = dir.path().join(name);
        let r = reference_for(&ggvcf_case(name), &sub);
        assert_eq!(r, sub.join("ref_asm.fa"));
        assert!(r.is_file() && sub.join(kept).is_file(), "{name}");
        assert!(!sub.join(missing).exists(), "{name}");
    }
    let r = reference_for(&ggvcf_case("qd_draws"), dir.path());
    assert_eq!(r, root().join("tests/fixtures/hc/ref_asm.fa"));
}

#[test]
fn goldens_answer_recon_questions() {
    // Q1, QD draw order: the three hom-vars (QD 1986.06 / 40 >= 35) take the first three
    // nextGaussian() of a fresh Random(47382911), the second from the cached Gaussian; the het
    // (QD 12.32), the PL=0,20,3000 record and the gate-2 drop between them draw nothing.
    let q = golden_records("qd_draws");
    let mut random = JavaRandom::new(GATK_RANDOM_SEED);
    for at in ["chrA:100", "chrA:300", "chrA:500"] {
        let want = format_fixed(30.0 + 3.0 * random.next_gaussian(), 2);
        assert_eq!(
            rec(&q, "qd_draws", at).info("QD"),
            Some(want.as_str()),
            "Q1 {at}"
        );
    }
    assert_eq!(
        rec(&q, "qd_draws", "chrA:200").info("QD"),
        Some("12.32"),
        "Q1"
    );
    assert_eq!(q.len(), 4, "Q1/Q8: chrA:400 and chrA:450 are not written");

    // Q2, phasing after PREFER_PLS: the `1|0` het reads `0|1` with PGT `1|0` kept; the phased
    // hom-var gets PGT `1|1`; PID and PS are kept and SB is removed.
    let p = golden_records("phasing");
    for (at, gt, pgt) in [
        ("chrA:100", "0|1", "0|1"),
        ("chrA:110", "0|1", "1|0"),
        ("chrA:120", "1|1", "1|1"),
    ] {
        let r = rec(&p, "phasing", at);
        assert_eq!(r.f[8], "GT:AD:DP:GQ:PGT:PID:PL:PS", "Q2 {at}");
        assert_eq!(r.sample("GT"), Some(gt), "Q2 {at} GT");
        assert_eq!(r.sample("PGT"), Some(pgt), "Q2 {at} PGT");
        assert_eq!(r.sample("PID"), Some("100_T_A"), "Q2 {at} PID");
        assert_eq!(r.sample("PS"), Some("100"), "Q2 {at} PS");
    }

    // Q3, rank sums re-formatted by formatVCFDouble from the parsed Double.
    let r = golden_records("ranksum_format");
    for (at, input, want) in [
        (
            "chrA:100",
            ["-0.552", "-0.000", "1.235"],
            ["-5.520e-01", "0.00", "1.24"],
        ),
        (
            "chrA:200",
            ["-12.345", "0.000", "0.004"],
            ["-1.235e+01", "0.00", "4.000e-03"],
        ),
        (
            "chrA:300",
            ["0.552", "1.234", "2.675"],
            ["0.552", "1.23", "2.68"],
        ),
        (
            "chrA:400",
            ["0.0105", "-0.0005", "1.0E-25"],
            ["0.011", "-5.000e-04", "0.00"],
        ),
    ] {
        let x = rec(&r, "ranksum_format", at);
        for (i, key) in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"]
            .into_iter()
            .enumerate()
        {
            assert_eq!(x.info(key), Some(want[i]), "Q3 {at} {key}={}", input[i]);
        }
    }

    // Q4, allele dropping: the implausible alt goes, PL 6 -> 3 re-normalised, AD subset, MLEAC
    // and AC scalars; dropping the first alt keeps the second.
    let a = golden_records("allele_drop");
    for (at, alt) in [("chrA:100", "A"), ("chrA:200", "G")] {
        let x = rec(&a, "allele_drop", at);
        assert_eq!(x.alt(), alt, "Q4 {at}");
        assert_eq!(x.sample("GT"), Some("0/1"), "Q4 {at}");
        assert_eq!(x.sample("PL"), Some("500,0,600"), "Q4 {at}");
        assert_eq!(x.sample("AD"), Some("20,20"), "Q4 {at}");
        assert_eq!(x.sample("GQ"), Some("99"), "Q4 {at}");
        assert_eq!(x.info("AC"), Some("1"), "Q4 {at}");
        assert_eq!(x.info("AF"), Some("0.500"), "Q4 {at}");
        // Q19: the input's list MLEAC only logs a warning; the genotyper's scalar replaces it.
        assert_eq!(x.info("MLEAC"), Some("1"), "Q4/Q19 {at}");
        assert_eq!(x.info("MLEAF"), Some("0.500"), "Q4/Q19 {at}");
        assert_eq!(
            (x.info("FS"), x.info("SOR")),
            (Some("0.000"), Some("0.693"))
        );
    }

    // Q5, GQ recomputed from the PLs without NON_REF: the GVCF's GQ 10 becomes 40.
    let g = golden_records("gq_recompute");
    let x = rec(&g, "gq_recompute", "chrA:100");
    assert_eq!(
        (x.sample("GQ"), x.sample("PL"), x.qual()),
        (Some("40"), Some("40,0,300"), "32.64"),
        "Q5"
    );

    // Q6, QUAL boundary: PL=n,0,400 gives QUAL n - 7.36; n <= 37 (QUAL 29.64) is not written,
    // n >= 38 (30.64) is, and no record anywhere is filtered (no LowQual).
    let b = golden_records("qual_boundary");
    assert_eq!(b.len(), 3, "Q6: only n = 38, 39, 40 are written");
    for (i, n) in (30..=40).enumerate() {
        let at = format!("chrA:{}", 100 * (i + 1));
        if n < 38 {
            assert!(!b.contains_key(&at), "Q6 n={n} must not be written");
        } else {
            let x = rec(&b, "qual_boundary", &at);
            assert_eq!(x.qual(), format!("{}.64", n - 8), "Q6 n={n}");
            assert_eq!(x.sample("GQ"), Some(format!("{n}").as_str()), "Q6 n={n}");
        }
    }
    for case in ggvcf_cases().iter().filter(|c| c.expect == "ok") {
        for l in records(&ggvcf_golden(&case.name, "vcf")) {
            assert_eq!(l.split('\t').nth(6), Some("."), "Q6 {}: FILTER", case.name);
        }
    }

    // Q7, `*` across records. (a) covered by a passing deletion: kept; (b) no deletion: dropped,
    // the site written as REF C; the multi-allelic REF G,* keeps `*`; (c) a deletion below QUAL 30
    // is not queued; (d) a deletion passing QUAL but dropped at gate 2 (its re-call over REF and
    // the deletion is 0/0, its own `*` spurious) is still queued, so the next `*` is kept; a `*`
    // on chrB after chrA's deletions, and on str1 numerically inside chrB's last deletion, is
    // dropped (the queue compares contigs).
    let s = golden_records("spandel");
    for (at, alt) in [
        ("chrA:102", "*,A"),
        ("chrA:1100", "A"),
        ("chrA:1501", "A,*"),
        ("chrA:2102", "A"),
        ("chrA:3102", "*,A"),
        ("chrB:50", "A"),
        ("str1:1402", "A"),
    ] {
        assert_eq!(rec(&s, "spandel", at).alt(), alt, "Q7 {at}");
    }
    let x = rec(&s, "spandel", "chrA:1100");
    assert_eq!(
        (x.sample("GT"), x.sample("AD"), x.sample("PL"), x.info("QD")),
        (Some("0/1"), Some("0,20"), Some("500,0,100"), Some("24.50")),
        "Q7b: the spurious `*` is subset away"
    );
    assert!(
        !s.contains_key("chrA:2100"),
        "Q7c: the deletion below QUAL 30"
    );
    // Q8: re-call to 0/0 with QUAL >= 30 is reachable (not with PL=0,20,3000, but through a
    // spurious `*`): chrA:3100 is not written although its deletion was recorded.
    assert!(!s.contains_key("chrA:3100"), "Q7d/Q8: dropped at gate 2");
    assert_eq!(s.len(), 10, "spandel records");

    // Q9, the merger's GT rules: none of the three GQ-0 records is written, without an error;
    // the control het after them is.
    let m = golden_records("merger_gq0");
    assert_eq!(m.keys().collect::<Vec<_>>(), ["chrA:400"], "Q9");

    // Q10, reverseTrimAlleles after the 1-base allele is dropped, at the same POS.
    let t = golden_records("reverse_trim");
    for (at, r, alt) in [("chrA:100", "TT", "T"), ("chrA:200", "C", "A")] {
        let x = rec(&t, "reverse_trim", at);
        assert_eq!((x.f[3], x.alt()), (r, alt), "Q10 {at}");
    }

    // Q11, FS (sum > 2) and SOR (sum > 0) from the FORMAT SB table.
    let sb = golden_records("sb_thresholds");
    for (at, table, fs, sor) in [
        ("chrA:100", "1,0,1,0", "0.000", "0.693"),
        ("chrA:200", "0,0,0,0", "0.000", "0.693"),
        ("chrA:300", "1,1,1,0", "0.000", "1.609"),
        ("chrA:400", "150,100,90,120", "17.941", "0.795"),
    ] {
        let x = rec(&sb, "sb_thresholds", at);
        assert_eq!(
            (x.info("FS"), x.info("SOR")),
            (Some(fs), Some(sor)),
            "Q11 SB={table}"
        );
        assert_eq!(x.sample("SB"), None, "Q11: SB removed");
    }

    // Q12, haploid: AC/AF/AN and MLEAC/MLEAF of one allele, no ExcessHet, QD from AD; the
    // triallelic record keeps one alt, PL 3 -> 2, AD 3 -> 2, SOR from the unsubset SB.
    let h = golden_records("haploid");
    for at in ["chrA:100", "chrA:200"] {
        let x = rec(&h, "haploid", at);
        for (k, v) in [
            ("AC", "1"),
            ("AF", "1.00"),
            ("AN", "1"),
            ("MLEAC", "1"),
            ("MLEAF", "1.00"),
            ("QD", "29.67"),
        ] {
            assert_eq!(x.info(k), Some(v), "Q12 {at} {k}");
        }
        assert_eq!(x.info("ExcessHet"), None, "Q12 {at}");
        assert_eq!((x.sample("GT"), x.sample("PL")), (Some("1"), Some("900,0")));
    }
    let x = rec(&h, "haploid", "chrA:200");
    assert_eq!(
        (x.alt(), x.sample("AD")),
        ("A", Some("0,30")),
        "Q12 triallelic"
    );
    assert_eq!(x.info("SOR"), Some("0.756"), "Q12 triallelic");

    // Q13, MQ from RAW_MQandDP without a depth guard.
    let mq = golden_records("mq_zero_depth");
    for (at, raw, want) in [
        ("chrA:100", "0,0", "NaN"),
        ("chrA:200", "36000,0", "Infinity"),
        ("chrA:300", "0,10", "0.00"),
    ] {
        let x = rec(&mq, "mq_zero_depth", at);
        assert_eq!(x.info("MQ"), Some(want), "Q13 RAW_MQandDP={raw}");
        assert_eq!(x.info("RAW_MQandDP"), None, "Q13");
    }

    // Q14: a variant record without INFO DP is written, with DP from FORMAT DP (the merger's
    // calculateVCDepth; this contradicts recon §4 step 2 and §13 Q14, which predicted a drop at
    // gate 1); INFO DP=0 drops at gate 1; all-zero AD gives QD from FORMAT DP.
    let d = golden_records("info_dp");
    assert_eq!(
        rec(&d, "info_dp", "chrA:100").info("DP"),
        Some("40"),
        "Q14 (contradicts the recon): missing INFO DP is filled from FORMAT DP, not dropped"
    );
    assert!(
        !d.contains_key("chrA:300"),
        "Q14: INFO DP=0 drops at gate 1"
    );
    let x = rec(&d, "info_dp", "chrA:200");
    assert_eq!(
        (x.sample("AD"), x.info("QD")),
        (Some("0,0"), Some("12.32")),
        "Q14: all-zero AD, QD = 492.64 / FORMAT DP 40"
    );

    // Q15, header: both ##source lines and the input's HaplotypeCaller command line verbatim;
    // ##GVCFBlock lines removed; no INFO/FORMAT/FILTER ID written twice; with
    // --add-output-vcf-command-line false only the GenotypeGVCFs pair is absent.
    let fixture = fs::read_to_string(root().join("tests/fixtures/ggvcf/qd_draws.g.vcf")).unwrap();
    let hc_line = fixture
        .lines()
        .find(|l| l.starts_with("##GATKCommandLine=<ID=HaplotypeCaller,"))
        .unwrap();
    let qd = ggvcf_golden("qd_draws", "vcf");
    let hdr = header(&qd);
    assert_eq!(hdr[0], "##fileformat=VCFv4.2", "Q15");
    for want in [
        hc_line,
        "##source=GenotypeGVCFs",
        "##source=HaplotypeCaller",
    ] {
        assert!(hdr.iter().any(|l| l == want), "Q15: {want}");
    }
    assert!(!hdr.iter().any(|l| l.starts_with("##GVCFBlock")), "Q15");
    let mut ids = HashMap::new();
    for l in &hdr {
        if let Some(rest) = l.strip_prefix("##") {
            if let Some((kind, v)) = rest.split_once("=<ID=") {
                let id = v.split([',', '>']).next().unwrap();
                *ids.entry(format!("{kind}/{id}")).or_insert(0) += 1;
            }
        }
    }
    assert!(ids.values().all(|&n| n == 1), "Q15: {ids:?}");
    // the input's lines kept, every one (but the GVCFBlock lines) with unchanged text
    for l in fixture.lines().filter(|l| l.starts_with("##")) {
        assert!(
            l.starts_with("##GVCFBlock") || hdr.iter().any(|h| h == l),
            "Q15: input line {l}"
        );
    }
    let bare = header(&ggvcf_golden("header_bare", "vcf"));
    let input = [
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,",
        "##contig=<ID=chrA,",
    ];
    let added: Vec<String> = bare
        .iter()
        .filter(|l| !l.starts_with("#CHROM") && !input.iter().any(|i| l.starts_with(i)))
        .map(|l| match l.split_once("=<ID=") {
            Some((kind, v)) => format!("{kind}/{}", v.split([',', '>']).next().unwrap()),
            None => l.clone(),
        })
        .collect();
    assert_eq!(
        added,
        [
            "##FILTER/LowQual",
            "##FORMAT/AD",
            "##FORMAT/RGQ",
            "##INFO/AC",
            "##INFO/AF",
            "##INFO/AN",
            "##INFO/BaseQRankSum",
            "##INFO/DP",
            "##INFO/ExcessHet",
            "##INFO/FS",
            "##INFO/InbreedingCoeff",
            "##INFO/MLEAC",
            "##INFO/MLEAF",
            "##INFO/MQ",
            "##INFO/MQRankSum",
            "##INFO/QD",
            "##INFO/ReadPosRankSum",
            "##INFO/SOR",
            "##source=GenotypeGVCFs",
        ],
        "Q15: the lines GATK adds to a bare header"
    );
    assert_eq!(bare.len(), input.len() + added.len() + 1, "Q15");
    let no_cmdline = ggvcf_golden("header_no_cmdline", "vcf");
    let expected: Vec<&String> = hdr
        .iter()
        .filter(|l| *l != "##source=GenotypeGVCFs")
        .collect();
    assert_eq!(
        header(&no_cmdline).iter().collect::<Vec<_>>(),
        expected,
        "Q15"
    );
    assert_eq!(records(&no_cmdline), records(&qd), "Q15");

    // Q16, errors: all are user errors (exit 2); only the contig missing from the reference fails
    // after traversal began, and GATK leaves that partial output (every record before the
    // error); an unindexed plain .g.vcf runs.
    for case in ggvcf_cases().iter().filter(|c| c.expect != "ok") {
        assert_eq!(
            has_ggvcf_golden(&case.name, "vcf"),
            case.name == "err_missing_contig",
            "Q16 {}: partial output",
            case.name
        );
    }
    assert_eq!(
        records(&ggvcf_golden("err_missing_contig", "vcf")),
        records(&qd),
        "Q16"
    );
    assert_eq!(
        ggvcf_golden("plain_unindexed", "vcf"),
        qd,
        "Q16: plain unindexed input"
    );

    // Q17: no HaplotypeCaller GVCF record of the hc.* inputs has more than 6 alts besides
    // <NON_REF>, so --max-alternate-alleles never reduces anything in scope.
    let mut most = 0;
    for case in ggvcf_cases().iter().filter(|c| c.name.starts_with("hc.")) {
        for l in records(&fs::read(&case.input).unwrap()) {
            let alts = l.split('\t').nth(4).unwrap().split(',').count() - 1;
            most = most.max(alts);
        }
    }
    assert!(most <= 6, "Q17: {most} real alts");
}

/// The flow INFO keys of a HaplotypeCaller flow gVCF, with their `##INFO` lines (the Global
/// Constraints of plan 3c-2, verbatim from the Mac oracle).
const FLOW_INFO: [(&str, &str); 4] = [
    (
        "ASSEMBLED_HAPS",
        "##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description=\"Haplotypes detected by the assembly region before haplotype filtering is applied\">",
    ),
    (
        "FILTERED_HAPS",
        "##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description=\"Haplotypes filtered out by the haplotype filtering code\">",
    ),
    (
        "SUSP_NOISY_ADJACENT_TP_VARIANT",
        "##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description=\"Indicates a locus where false positive allele might be affecting a true positive allele\">",
    ),
    (
        "XC",
        "##INFO=<ID=XC,Number=1,Type=Integer,Description=\"Indicates longer hmer collapsing took place (this is a flow-based specific tag)\">",
    ),
];

/// The GenotypeGVCFs cases whose input is a flow-mode gVCF: the `flow.*` cases (GATK's gVCFs,
/// the non-flow `.normal` twins left out) and `flow_p1_note` (rgatk's ploidy-1 gVCF).
fn flow_mode_cases() -> Vec<common::ggvcfcases::GgvcfCase> {
    ggvcf_cases()
        .into_iter()
        .filter(|c| {
            (c.name.starts_with("flow.") && !c.name.ends_with(".normal"))
                || c.name == "flow_p1_note"
        })
        .collect()
}

/// Review Focus 5 of plan 3c-2, on GATK's files only (the byte comparison of
/// `ggvcf_matches_gatk_goldens` is the test of rgatk): the goldens exercise every flow INFO key,
/// and record what GATK's GenotypeGVCFs does with each.
/// - `ASSEMBLED_HAPS`, `FILTERED_HAPS` and `XC` (an Integer key, written `XC=1`) are kept: at
///   least one written record carries each, and every written record carries exactly the value
///   of its input record (none is added or dropped).
/// - The Flag `SUSP_NOISY_ADJACENT_TP_VARIANT` is dropped from the records: at least one written
///   site's input record carries it, and no written record does.
/// - Every flow `##INFO` line of the input is kept verbatim, SUSP's included.
#[test]
fn flow_info_keys_in_goldens() {
    let cases = flow_mode_cases();
    assert_eq!(cases.len(), 32, "flow-mode cases");
    // per key: written records carrying it, and written sites whose input record carries it
    let mut written: HashMap<&str, usize> = HashMap::new();
    let mut in_input: HashMap<&str, usize> = HashMap::new();
    for case in &cases {
        let input = fs::read(&case.input).unwrap();
        let input_header = header(&input);
        let input_recs: HashMap<String, Vec<&str>> = records(&input)
            .into_iter()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (format!("{}:{}", f[0], f[1]), f)
            })
            .filter(|(_, f)| f[4] != "<NON_REF>")
            .collect();
        let golden = ggvcf_golden(&case.name, "vcf");
        let golden_header = header(&golden);
        for (key, line) in FLOW_INFO {
            if input_header.iter().any(|l| l == line) {
                assert_eq!(
                    golden_header.iter().filter(|l| *l == line).count(),
                    1,
                    "{}: the ##INFO line of {key}",
                    case.name
                );
            }
        }
        for l in records(&golden) {
            let out = Rec {
                f: l.split('\t').collect(),
            };
            let at = format!("{}:{}", out.f[0], out.f[1]);
            let inp = Rec {
                f: input_recs
                    .get(&at)
                    .unwrap_or_else(|| panic!("{}: no input variant record at {at}", case.name))
                    .clone(),
            };
            for (key, _) in FLOW_INFO {
                if out.info(key).is_some() {
                    *written.entry(key).or_default() += 1;
                }
                if inp.info(key).is_some() {
                    *in_input.entry(key).or_default() += 1;
                }
                if key == "SUSP_NOISY_ADJACENT_TP_VARIANT" {
                    assert_eq!(out.info(key), None, "{} {at}: GATK drops {key}", case.name);
                } else {
                    assert_eq!(
                        out.info(key),
                        inp.info(key),
                        "{} {at}: GATK keeps {key} as the input has it",
                        case.name
                    );
                }
            }
        }
    }
    for key in ["ASSEMBLED_HAPS", "FILTERED_HAPS", "XC"] {
        assert!(
            written.get(key).is_some_and(|&n| n > 0),
            "no golden record keeps {key}"
        );
    }
    assert!(
        in_input
            .get("SUSP_NOISY_ADJACENT_TP_VARIANT")
            .is_some_and(|&n| n > 0),
        "no written site's input record has SUSP_NOISY_ADJACENT_TP_VARIANT"
    );
    let x = golden_records("flow.flow_collapse.g");
    assert_eq!(
        rec(&x, "flow.flow_collapse.g", "flowA:1553").info("XC"),
        Some("1")
    );
}

/// Review Focus 3 of plan 3c-2: rgatk's ploidy-1 note survives GenotypeGVCFs. GATK's output on
/// rgatk's ploidy-1 flow gVCF (`flow_p1_note`) and rgatk's own (at 1 and 8 threads) each hold the
/// note exactly once, verbatim, after the last `##contig` line and before `##source`, as the
/// input does.
#[test]
fn flow_note_survives_genotype_gvcfs() {
    use common::flowcases::PLOIDY1_NOTE;
    fn note_once_in_place(vcf: &[u8], what: &str) {
        let h = header(vcf);
        let at: Vec<usize> = (0..h.len()).filter(|&i| h[i] == PLOIDY1_NOTE).collect();
        assert_eq!(at.len(), 1, "{what}: notes");
        let last_contig = h.iter().rposition(|l| l.starts_with("##contig=")).unwrap();
        let first_source = h.iter().position(|l| l.starts_with("##source=")).unwrap();
        assert!(
            last_contig < at[0] && at[0] < first_source,
            "{what}: the note at header line {}, last ##contig {last_contig}, first ##source \
             {first_source}",
            at[0]
        );
    }
    let case = ggvcf_case("flow_p1_note");
    note_once_in_place(&fs::read(&case.input).unwrap(), "input");
    note_once_in_place(&ggvcf_golden("flow_p1_note", "vcf"), "GATK");
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 8] {
        let output = dir.path().join(format!("t{threads}.vcf"));
        let config = common::ggvcfcases::ggvcf_config(
            &case,
            &dir.path().join("ref"),
            output.clone(),
            threads,
            GgvcfTuning::default(),
        );
        rgatk_hc::ggvcf::run_genotype_gvcfs(&config).unwrap();
        note_once_in_place(
            &fs::read(&output).unwrap(),
            &format!("rgatk at {threads} threads"),
        );
    }
}

/// `flow_p1_note`'s input is what rgatk HaplotypeCaller writes today for the `flow_weak.g.p1` row
/// (`--sample-ploidy 1 --flow-mode ADVANCED -ERC GVCF`, wgse bands), without a command line: a
/// change to rgatk's ploidy-1 gVCF must come with a regenerated input and GATK golden.
#[test]
fn flow_p1_note_input_is_rgatks_gvcf() {
    use common::flowcases::{flow_case, flow_gvcf_run_config};
    let dir = tempfile::tempdir().unwrap();
    let config = flow_gvcf_run_config(&flow_case("flow_weak.g.p1"), dir.path(), "g.vcf", 1);
    rgatk_hc::run::run_haplotype_caller(&config).unwrap();
    let ours = fs::read(&config.output).unwrap();
    let fixture = fs::read(ggvcf_case("flow_p1_note").input).unwrap();
    assert!(
        ours == fixture,
        "rgatk's flow_weak.g.p1 gVCF differs from tests/fixtures/ggvcf/flow_p1_note.g.vcf"
    );
}
