//! GenotypeGVCFs' merger and re-genotyping (`rgatk_hc::ggvcf::{merge, genotype}`): recon §5 on
//! hand-built records, the merger's GT rules (§13 Q9), the `PREFER_PLS` assignment (Q2), the
//! subset genotype's carried fields (Q5), the upstream-deletion queue (Q7, Q8), and every GATK
//! golden's kept records, alleles, QUAL and FORMAT fields.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::ggvcfcases::{ggvcf_case, ggvcf_cases, ggvcf_golden, ggvcf_golden_exit, records};
use rgatk_common::reference::open_gatk;
use rgatk_hc::annotate::mapping_quality::parse_raw_mq;
use rgatk_hc::calling::{
    make_genotype_call, subset_alleles, CallingMode, GenotypeAssignmentMethod,
};
use rgatk_hc::ggvcf::genotype::{has_span_del, regenotype, Genotyped};
use rgatk_hc::ggvcf::header::InputHeader;
use rgatk_hc::ggvcf::merge::merge_record;
use rgatk_hc::ggvcf::reader::{decode_record, GvcfReader, GvcfRecord, RawRecord};
use rgatk_hc::output_stage::UpstreamDeletions;
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::vcf_out::encode_record;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The `qd_draws` fixture's header, with extra INFO lines for the re-typing rules.
fn header() -> InputHeader {
    let path = root().join("tests/fixtures/ggvcf/qd_draws.g.vcf");
    let text = fs::read_to_string(&path).unwrap();
    let mut lines: Vec<String> = text
        .lines()
        .take_while(|l| l.starts_with('#'))
        .map(str::to_owned)
        .collect();
    let chrom = lines.pop().unwrap();
    for extra in [
        r#"##INFO=<ID=XI,Number=.,Type=Integer,Description="x">"#,
        r#"##INFO=<ID=XF,Number=.,Type=Float,Description="x">"#,
        r#"##INFO=<ID=XS,Number=1,Type=String,Description="x">"#,
        r#"##INFO=<ID=XFLAG,Number=0,Type=Flag,Description="x">"#,
    ] {
        lines.push(extra.to_owned());
    }
    lines.push(chrom);
    InputHeader::parse(&path, &lines).unwrap()
}

/// A record line (`contig pos ref alt info format sample`) decoded against `h`.
fn rec(h: &InputHeader, fields: [&str; 7]) -> GvcfRecord {
    let [chrom, pos, r, alt, info, format, sample] = fields;
    let contig = h.contigs.iter().position(|(n, _)| n == chrom).unwrap();
    let line = format!("{chrom}\t{pos}\t.\t{r}\t{alt}\t50.0\t.\t{info}\t{format}\t{sample}");
    let raw = RawRecord {
        contig,
        start: pos.parse().unwrap(),
        line_number: 1,
        line,
    };
    decode_record(&raw, h).unwrap()
}

const INFO: &str = "BaseQRankSum=-0.552;DP=30;ExcessHet=0.0000;MLEAC=1,0;MLEAF=0.500,0.00;\
                    RAW_MQandDP=0108000,030;END=100;ECNT=2;ECNTH=3;AC=1;AF=0.5;AN=2";

fn merged(h: &InputHeader, fields: [&str; 7]) -> VariantContext {
    merge_record(rec(h, fields), h).unwrap()
}

fn g(vc: &VariantContext) -> &Genotype {
    vc.genotype.as_ref().unwrap()
}

fn allele(s: &str, is_ref: bool) -> Allele {
    Allele::create(s.as_bytes(), is_ref).unwrap()
}

#[test]
fn merger_follows_recon_5() {
    let h = header();
    // diploid biallelic: PL 3 of 6, AD without the <NON_REF> entry
    let vc = merged(
        &h,
        [
            "chrA",
            "100",
            "T",
            "G,<NON_REF>",
            INFO,
            "GT:AD:DP:GQ:PL:SB",
            "0/1:14,16,0:30:99:300,0,400,340,450,790:7,7,8,8",
        ],
    );
    assert_eq!(vc.alleles, vec![allele("T", true), allele("G", false)]);
    assert_eq!((vc.start, vc.end), (100, 100));
    assert_eq!(g(&vc).pl, Some(vec![300, 0, 400]));
    assert_eq!(g(&vc).ad, Some(vec![14, 16]));
    assert_eq!(g(&vc).alleles, vec![Some(0), Some(1)]);
    assert_eq!((g(&vc).dp, g(&vc).gq), (Some(30), Some(99)));
    assert_eq!(g(&vc).sb, Some(vec![7, 7, 8, 8]));
    assert_eq!(vc.qual, None);
    assert_eq!(vc.filters, None);
    // INFO re-typed: Float as Double, RAW_MQandDP re-printed, DP a string, stale keys gone
    let info = &vc.info;
    assert_eq!(info.get("BaseQRankSum"), Some(&InfoValue::Double(-0.552)));
    assert_eq!(info.get("ExcessHet"), Some(&InfoValue::Double(0.0)));
    assert_eq!(
        info.get("RAW_MQandDP"),
        Some(&InfoValue::Str("108000,30".into()))
    );
    assert_eq!(info.get("DP"), Some(&InfoValue::Str("30".into())));
    for stale in ["AC", "AF", "AN", "MLEAC", "MLEAF", "END", "ECNT", "ECNTH"] {
        assert!(!info.contains_key(stale), "{stale}");
    }
    assert_eq!(info.len(), 4, "{info:?}");

    // the end is start + len(REF) - 1
    let vc = merged(
        &h,
        [
            "chrA",
            "200",
            "TGA",
            "T,<NON_REF>",
            "DP=5",
            "GT:AD:DP:GQ:PL",
            "0/1:2,3,0:5:20:20,0,30,40,50,90",
        ],
    );
    assert_eq!((vc.start, vc.end), (200, 202));

    // diploid triallelic: 6 of 10
    let vc = merged(
        &h,
        [
            "chrA",
            "300",
            "T",
            "G,C,<NON_REF>",
            "DP=9",
            "GT:AD:DP:GQ:PL",
            "1/2:0,4,5,0:9:50:1,2,3,4,5,6,7,8,9,10",
        ],
    );
    assert_eq!(g(&vc).pl, Some(vec![1, 2, 3, 4, 5, 6]));
    assert_eq!(g(&vc).ad, Some(vec![0, 4, 5]));
    assert_eq!(g(&vc).alleles, vec![Some(1), Some(2)]);

    // haploid: 2 of 3, and 3 of 4
    let vc = merged(
        &h,
        [
            "chrA",
            "400",
            "T",
            "G,<NON_REF>",
            "DP=9",
            "GT:AD:DP:GQ:PL",
            "1:0,9,0:9:90:900,0,950",
        ],
    );
    assert_eq!(g(&vc).pl, Some(vec![900, 0]));
    assert_eq!(g(&vc).ad, Some(vec![0, 9]));
    let vc = merged(
        &h,
        [
            "chrA",
            "500",
            "T",
            "G,C,<NON_REF>",
            "DP=9",
            "GT:AD:DP:GQ:PL",
            "2:0,1,8,0:9:90:900,800,0,950",
        ],
    );
    assert_eq!(g(&vc).pl, Some(vec![900, 800, 0]));
    assert_eq!(g(&vc).alleles, vec![Some(2)]);

    // Q14: no INFO DP, so DP comes from FORMAT DP (MIN_DP first when present)
    let vc = merged(
        &h,
        [
            "chrA",
            "600",
            "T",
            "G,<NON_REF>",
            "ExcessHet=3.0103",
            "GT:AD:DP:GQ:PL",
            "0/1:20,20,0:40:99:500,0,600,560,660,1220",
        ],
    );
    assert_eq!(vc.info.get("DP"), Some(&InfoValue::Str("40".into())));
    let vc = merged(
        &h,
        [
            "chrA",
            "610",
            "T",
            "G,<NON_REF>",
            ".",
            "GT:AD:DP:GQ:MIN_DP:PL",
            "0/1:20,20,0:40:99:12:500,0,600,560,660,1220",
        ],
    );
    assert_eq!(vc.info.get("DP"), Some(&InfoValue::Str("12".into())));
    // a depth of 0 leaves INFO DP as typed (an Integer), and no depth at all leaves none
    let vc = merged(
        &h,
        [
            "chrA",
            "620",
            "T",
            "G,<NON_REF>",
            "DP=0",
            "GT:AD:DP:GQ:PL",
            "0/1:20,20,0:40:99:500,0,600,560,660,1220",
        ],
    );
    assert_eq!(vc.info.get("DP"), Some(&InfoValue::Int(0)));
    let vc = merged(
        &h,
        [
            "chrA",
            "630",
            "T",
            "G,<NON_REF>",
            ".",
            "GT:AD:GQ:PL",
            "0/1:20,20,0:99:500,0,600,560,660,1220",
        ],
    );
    assert_eq!(vc.info.get("DP"), None);

    // re-typing: header types; undeclared keys by their '.'; lists split as the merger splits
    // "[a, b]" (an Integer element after the first has a space and fails, ending the key);
    // two or more values give the median; other types are dropped
    let vc = merged(
        &h,
        [
            "chrA",
            "700",
            "T",
            "G,<NON_REF>",
            "DP=3;XI=4,5;XF=3.5,1.5;XS=abc;XFLAG;UI=+3;UD=2.50;UL=1.5,2.5,0.5;UB=x;MQRankSum=.",
            "GT:AD:DP:GQ:PL",
            "0/1:1,2,0:3:30:30,0,40,50,60,90",
        ],
    );
    let want: Vec<(&str, InfoValue)> = vec![
        ("DP", InfoValue::Str("3".into())),
        ("UD", InfoValue::Double(2.5)),
        ("UI", InfoValue::Int(3)),
        ("UL", InfoValue::Double(1.5)),
        ("XF", InfoValue::Double(3.5)),
        ("XI", InfoValue::Int(4)),
    ];
    let got: Vec<(&str, InfoValue)> = vc
        .info
        .iter()
        .map(|(k, v)| (k.as_str(), v.clone()))
        .collect();
    assert_eq!(got, want);

    // GATK's errors: no <NON_REF>, a malformed RAW_MQandDP
    let e = merge_record(
        rec(
            &h,
            [
                "chrA",
                "800",
                "T",
                "G",
                "DP=3",
                "GT:AD:DP:GQ:PL",
                "0/1:1,2:3:30:30,0,40",
            ],
        ),
        &h,
    )
    .unwrap_err()
    .to_string();
    assert!(
        e.contains(
            "The list of input alleles must contain <NON_REF> as an allele but that is not the \
             case at position 800; please use the Haplotype Caller with gVCF output to generate \
             appropriate records"
        ),
        "{e}"
    );
    let e = merge_record(
        rec(
            &h,
            [
                "chrA",
                "810",
                "T",
                "G,<NON_REF>",
                "DP=3;RAW_MQandDP=x,3",
                "GT:AD:DP:GQ:PL",
                "0/1:1,2,0:3:30:30,0,40,50,60,90",
            ],
        ),
        &h,
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("malformed RAW_MQandDP annotation: x,3"), "{e}");
}

#[test]
fn raw_mq_parsing_follows_gatk() {
    assert_eq!(parse_raw_mq("0108000,030").unwrap(), (108_000, 30));
    assert_eq!(parse_raw_mq(" [36000, 10] ").unwrap(), (36_000, 10));
    assert_eq!(parse_raw_mq("-5,+2").unwrap(), (-5, 2));
    for bad in ["x,1", "1,", "1, ,2", "1.0,2"] {
        let e = parse_raw_mq(bad).unwrap_err().to_string();
        assert!(
            e.contains(&format!("malformed RAW_MQandDP annotation: {bad}"))
                || e.contains("Raw value for annotation has"),
            "{bad}: {e}"
        );
    }
    let e = parse_raw_mq("1,2,3").unwrap_err().to_string();
    assert!(
        e.contains("Raw value for annotation has 3 values, expected 2"),
        "{e}"
    );
}

/// The non-block records of a fixture, decoded.
fn fixture_records(name: &str) -> (InputHeader, Vec<GvcfRecord>) {
    let case = ggvcf_case(name);
    let dict = open_gatk(&root().join("tests/fixtures").join(&case.reference))
        .unwrap()
        .dictionary();
    let mut reader = GvcfReader::open(&case.input, &dict, 0).unwrap();
    let mut raws = Vec::new();
    while let Some(r) = reader.next_line().unwrap() {
        raws.push(r);
    }
    let h = reader.header().clone();
    let recs = raws.iter().map(|r| decode_record(r, &h).unwrap()).collect();
    (h, recs)
}

#[test]
fn merger_gt_rules() {
    let (h, recs) = fixture_records("merger_gq0");
    let none = UpstreamDeletions::new();
    let m: Vec<VariantContext> = recs
        .into_iter()
        .map(|r| merge_record(r, &h).unwrap())
        .collect();
    // (a) 0/1, GQ 0, PL[0] 0: BEST_MATCH_TO_ORIGINAL makes a no-call, the fields kept
    assert_eq!(g(&m[0]).alleles, vec![None, None]);
    assert_eq!(g(&m[0]).pl, Some(vec![0, 0, 20]));
    assert_eq!(g(&m[0]).ad, Some(vec![3, 3]));
    // (b) 0/0, GQ 0, DP 0: stripped to GT
    let b = g(&m[1]);
    assert_eq!(b.alleles, vec![None, None]);
    assert_eq!(
        (&b.pl, &b.ad, b.dp, b.gq, &b.sb),
        (&None, &None, None, None, &None)
    );
    // (c) all-zero PL, GQ 0: SET_TO_NO_CALL, every field kept
    let c = g(&m[2]);
    assert_eq!(c.alleles, vec![None, None]);
    assert_eq!(c.pl, Some(vec![0, 0, 0]));
    assert_eq!(
        (c.ad.clone(), c.dp, c.gq),
        (Some(vec![3, 2]), Some(5), Some(0))
    );
    assert_eq!(c.sb, Some(vec![1, 2, 1, 1]));
    // none is written; the control het is
    for vc in &m[..3] {
        assert!(
            matches!(regenotype(vc, &none).unwrap(), Genotyped::Skipped),
            "{}",
            vc.start
        );
    }
    let Genotyped::Called {
        record: Some(call), ..
    } = regenotype(&m[3], &none).unwrap()
    else {
        panic!("the control het is written");
    };
    assert_eq!(g(&call).alleles, vec![Some(0), Some(1)]);
}

fn phased_het(pl: Vec<i32>) -> Genotype {
    Genotype {
        alleles: vec![Some(1), Some(0)],
        pl: Some(pl),
        ad: Some(vec![20, 20]),
        dp: Some(40),
        gq: Some(99),
        phased: true,
        pgt: Some("1|0".into()),
        pid: Some("100_T_A".into()),
        ps: Some(100),
        sb: Some(vec![10, 10, 10, 10]),
        ..Default::default()
    }
}

#[test]
fn prefer_pls_assignment() {
    let alleles = vec![allele("T", true), allele("A", false)];
    let pp = GenotypeAssignmentMethod::PreferPls;
    // informative PLs: the ascending call, still phased
    let s = subset_alleles(&phased_het(vec![600, 0, 600]), 2, &alleles, &alleles, pp).unwrap();
    assert_eq!(s.alleles, vec![Some(0), Some(1)]);
    assert!(s.phased);
    // all-zero PLs: the original alleles kept
    let s = subset_alleles(&phased_het(vec![0, 0, 0]), 2, &alleles, &alleles, pp).unwrap();
    assert_eq!(s.alleles, vec![Some(1), Some(0)]);
    assert!(s.phased);
    // USE_PLS_TO_ASSIGN no-calls the all-zero PLs instead
    let s = subset_alleles(
        &phased_het(vec![0, 0, 0]),
        2,
        &alleles,
        &alleles,
        GenotypeAssignmentMethod::UsePlsToAssign,
    )
    .unwrap();
    assert_eq!(s.alleles, vec![None, None]);
    assert_eq!(
        CallingMode::GenotypeGvcfs.assignment_method(),
        GenotypeAssignmentMethod::PreferPls
    );
    assert_eq!(
        CallingMode::Normal.assignment_method(),
        GenotypeAssignmentMethod::UsePlsToAssign
    );
    assert_eq!(
        CallingMode::Gvcf.assignment_method(),
        GenotypeAssignmentMethod::UsePlsToAssign
    );
    assert_eq!(
        CallingMode::GenotypeGvcfs.standard_confidence_for_calling(),
        30.0
    );
    assert!(!CallingMode::GenotypeGvcfs.annotate_all_sites_with_pls());
    assert!(CallingMode::GenotypeGvcfs.force_keep_allele(&Allele::non_ref()));
    assert!(!CallingMode::GenotypeGvcfs.force_keep_allele(&allele("A", false)));

    // SET_TO_NO_CALL: a no-call with every field kept, the GQ-0 pre-step skipped
    let original = Genotype {
        alleles: vec![Some(0), Some(0)],
        pl: Some(vec![0, 0, 0]),
        dp: Some(0),
        gq: Some(0),
        ad: Some(vec![0, 0]),
        sb: Some(vec![0, 0, 0, 0]),
        ..Default::default()
    };
    let mut gb = original.clone();
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::SetToNoCall,
        None,
        &alleles,
        &original,
        &alleles,
    )
    .unwrap();
    assert_eq!(
        gb,
        Genotype {
            alleles: vec![None, None],
            ..original.clone()
        }
    );
    // the pre-step under any other method strips the attributes too (noAttributes)
    let mut gb = Genotype {
        pgt: Some("0|1".into()),
        pid: Some("x".into()),
        ps: Some(5),
        min_dp: Some(3),
        ..original.clone()
    };
    let o = gb.clone();
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::BestMatchToOriginal,
        None,
        &alleles,
        &o,
        &alleles,
    )
    .unwrap();
    assert_eq!(
        gb,
        Genotype {
            alleles: vec![None, None],
            ..Default::default()
        }
    );
}

#[test]
fn subset_alleles_carries_phasing_and_sb() {
    let alleles = vec![allele("T", true), allele("A", false)];
    let mut og = phased_het(vec![40, 0, 300]);
    og.alleles = vec![Some(0), Some(1)];
    og.gq = Some(10);
    og.pgt = Some("0|1".into());
    og.min_dp = Some(7);
    let s = subset_alleles(
        &og,
        2,
        &alleles,
        &alleles,
        GenotypeAssignmentMethod::PreferPls,
    )
    .unwrap();
    assert_eq!(s.gq, Some(40));
    assert_eq!(s.pl, Some(vec![40, 0, 300]));
    assert_eq!(s.alleles, vec![Some(0), Some(1)]);
    assert!(s.phased);
    assert_eq!(s.pgt.as_deref(), Some("0|1"));
    assert_eq!(s.pid.as_deref(), Some("100_T_A"));
    assert_eq!(s.ps, Some(100));
    assert_eq!(s.sb, Some(vec![10, 10, 10, 10]));
    assert_eq!(s.min_dp, Some(7));
}

#[test]
fn spanning_deletion_queue() {
    let h = header();
    let star = merged(
        &h,
        [
            "chrA",
            "102",
            "G",
            "*,A,<NON_REF>",
            "DP=40",
            "GT:AD:DP:GQ:PL",
            "1/2:0,20,20,0:40:99:1000,500,600,500,0,600,1100,620,620,1300",
        ],
    );
    assert!(has_span_del(&star));
    // covered: the * is kept
    let mut covered = UpstreamDeletions::new();
    covered.record(star.contig, 100, &[3]);
    let Genotyped::Called {
        deletion_sizes,
        record: Some(r),
    } = regenotype(&star, &covered).unwrap()
    else {
        panic!("a covered * is written");
    };
    assert_eq!(
        r.alleles,
        vec![allele("G", true), Allele::span_del(), allele("A", false)]
    );
    assert_eq!(deletion_sizes, Vec::<i32>::new());
    // uncovered: the * is dropped and the site written without it
    let Genotyped::Called {
        record: Some(r), ..
    } = regenotype(&star, &UpstreamDeletions::new()).unwrap()
    else {
        panic!("the site is written without its *");
    };
    assert_eq!(r.alleles, vec![allele("G", true), allele("A", false)]);
    assert_eq!(g(&r).pl, Some(vec![500, 0, 100]));
    assert_eq!(g(&r).ad, Some(vec![0, 20]));
    // a deletion on another contig does not cover it
    let mut other = UpstreamDeletions::new();
    other.record(star.contig + 1, 100, &[3]);
    let Genotyped::Called {
        record: Some(r), ..
    } = regenotype(&star, &other).unwrap()
    else {
        panic!("written");
    };
    assert!(!has_span_del(&r));

    // the deletion sizes come from the untrimmed merged record: ATT AT,* gives [1, 2], though
    // the written record is trimmed to AT A,*
    let del = merged(
        &h,
        [
            "chrA",
            "300",
            "ATT",
            "AT,*,<NON_REF>",
            "DP=40",
            "GT:AD:DP:GQ:PL",
            "1/2:0,20,20,0:40:99:1000,500,600,500,0,600,1100,620,620,1300",
        ],
    );
    let mut q = UpstreamDeletions::new();
    q.record(del.contig, 299, &[2]);
    let Genotyped::Called {
        deletion_sizes,
        record: Some(r),
    } = regenotype(&del, &q).unwrap()
    else {
        panic!("written");
    };
    assert_eq!(deletion_sizes, vec![1, 2]);
    assert_eq!(
        r.alleles,
        vec![allele("AT", true), allele("A", false), Allele::span_del()]
    );
    assert_eq!((r.start, r.end), (300, 301));

    // Q8: a spurious * gives a re-call to 0/0 over {REF, G}; gate 2 drops the record, but
    // recordDeletions ran: its sizes are still returned
    let q8 = merged(
        &h,
        [
            "chrA",
            "3100",
            "GAGA",
            "G,*,<NON_REF>",
            "DP=40",
            "GT:AD:DP:GQ:PL",
            "1/2:0,20,20,0:40:99:100,200,200,100,0,100,110,210,110,220",
        ],
    );
    match regenotype(&q8, &UpstreamDeletions::new()).unwrap() {
        Genotyped::Called {
            deletion_sizes,
            record: None,
        } => assert_eq!(deletion_sizes, vec![3]),
        other => panic!("{other:?}"),
    }
    // gate 1: no DP, or DP 0
    let mut no_dp = q8.clone();
    no_dp.info.remove("DP");
    assert!(matches!(
        regenotype(&no_dp, &UpstreamDeletions::new()).unwrap(),
        Genotyped::Skipped
    ));
}

/// FORMAT key to value of a VCF record line.
fn format_fields(line: &str) -> HashMap<String, String> {
    let cols: Vec<&str> = line.split('\t').collect();
    cols[8]
        .split(':')
        .zip(cols[9].split(':'))
        .map(|(k, v)| (k.to_owned(), v.to_owned()))
        .collect()
}

#[test]
fn regenotype_matches_goldens() {
    let mut cases = 0;
    let mut kept = 0;
    for case in ggvcf_cases() {
        if ggvcf_golden_exit(&case) != 0 {
            continue;
        }
        cases += 1;
        let dir = tempfile::tempdir().unwrap();
        let dict = open_gatk(&common::ggvcfcases::reference_for(&case, dir.path()))
            .unwrap()
            .dictionary();
        let mut reader = GvcfReader::open(&case.input, &dict, 0).unwrap();
        let h = reader.header().clone();
        let mut deletions = UpstreamDeletions::new();
        let mut got: Vec<String> = Vec::new();
        while let Some(raw) = reader.next_line().unwrap() {
            let vc = merge_record(decode_record(&raw, &h).unwrap(), &h)
                .unwrap_or_else(|e| panic!("{} line {}: {e}", case.name, raw.line_number));
            match regenotype(&vc, &deletions)
                .unwrap_or_else(|e| panic!("{} line {}: {e}", case.name, raw.line_number))
            {
                Genotyped::Skipped => {}
                Genotyped::Called {
                    deletion_sizes,
                    record,
                } => {
                    deletions.record(vc.contig, vc.start, &deletion_sizes);
                    if let Some(r) = record {
                        got.push(encode_record(&r, &h.contigs[r.contig].0).unwrap());
                    }
                }
            }
        }
        let golden = ggvcf_golden(&case.name, "vcf");
        let want = records(&golden);
        assert_eq!(got.len(), want.len(), "{}: record count", case.name);
        for (g_line, w_line) in got.iter().zip(&want) {
            let gc: Vec<&str> = g_line.split('\t').collect();
            let wc: Vec<&str> = w_line.split('\t').collect();
            assert_eq!(
                gc[..6],
                wc[..6],
                "{}: CHROM..QUAL\n got  {g_line}\n want {w_line}",
                case.name
            );
            let (gf, wf) = (format_fields(g_line), format_fields(w_line));
            let hom_var = {
                let gt = &wf["GT"];
                let a: Vec<&str> = gt.split(['/', '|']).collect();
                a.len() > 1
                    && a.iter().all(|x| *x != "0" && *x != ".")
                    && a.windows(2).all(|w| w[0] == w[1])
            };
            for key in ["GT", "AD", "DP", "GQ", "PL", "PID", "PS", "PGT"] {
                if key == "PGT" && hom_var {
                    continue;
                }
                assert_eq!(
                    gf.get(key),
                    wf.get(key),
                    "{}: FORMAT {key}\n got  {g_line}\n want {w_line}",
                    case.name
                );
            }
            kept += 1;
        }
    }
    assert_eq!(cases, 101);
    assert_eq!(kept, 259, "records kept across the goldens");
}
