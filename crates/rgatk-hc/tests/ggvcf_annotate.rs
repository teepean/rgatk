//! GenotypeGVCFs' annotations and genotype cleanup (`rgatk_hc::ggvcf::annotate`): MQ from
//! RAW_MQandDP (Q13), FS/SOR from FORMAT SB (Q4, Q11), QD without likelihoods (Q14), the cleanup
//! (Q2), and every GATK golden's records byte for byte (Q1, Q8).

mod common;

use common::ggvcfcases::{ggvcf_cases, ggvcf_golden, ggvcf_golden_exit, records, GgvcfCase};
use rgatk_common::reference::open_gatk;
use rgatk_hc::annotate::mapping_quality::finalize_raw_mq;
use rgatk_hc::annotate::qual_by_depth::{qd_value_without_likelihoods, QdValue};
use rgatk_hc::annotate::strand_bias::{
    fisher_strand_from_sb, strand_odds_ratio_from_sb, table_from_sb,
};
use rgatk_hc::ggvcf::annotate::annotate_and_clean;
use rgatk_hc::ggvcf::genotype::{regenotype, Genotyped};
use rgatk_hc::ggvcf::merge::merge_record;
use rgatk_hc::ggvcf::reader::{decode_record, GvcfReader};
use rgatk_hc::output_stage::UpstreamDeletions;
use rgatk_hc::variant::{InfoValue, VariantContext};
use rgatk_hc::vcf_out::encode_record;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

/// One case through the serial pass: the kept, annotated records with their unresolved QD, in
/// file order, and the contig names.
fn run_case(case: &GgvcfCase) -> (Vec<(VariantContext, QdValue)>, Vec<String>) {
    let dir = tempfile::tempdir().unwrap();
    let dict = open_gatk(&common::ggvcfcases::reference_for(case, dir.path()))
        .unwrap()
        .dictionary();
    let mut reader = GvcfReader::open(&case.input, &dict, 0).unwrap();
    let h = reader.header().clone();
    let mut deletions = UpstreamDeletions::new();
    let mut out = Vec::new();
    while let Some(raw) = reader.next_line().unwrap() {
        let vc = merge_record(decode_record(&raw, &h).unwrap(), &h).unwrap();
        if let Genotyped::Called {
            deletion_sizes,
            record,
        } = regenotype(&vc, &deletions).unwrap()
        {
            deletions.record(vc.contig, vc.start, &deletion_sizes);
            if let Some(r) = record {
                out.push(annotate_and_clean(r).unwrap());
            }
        }
    }
    let names = h.contigs.iter().map(|(n, _)| n.clone()).collect();
    (out, names)
}

fn case(name: &str) -> GgvcfCase {
    ggvcf_cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no case {name}"))
}

fn str_info<'a>(vc: &'a VariantContext, key: &str) -> &'a str {
    match vc.info.get(key) {
        Some(InfoValue::Str(s)) => s,
        other => panic!("{key}: {other:?}"),
    }
}

#[test]
fn raw_mq_finalized() {
    let mq = |raw: &str| match finalize_raw_mq(raw).unwrap() {
        InfoValue::Str(s) => s,
        other => panic!("{other:?}"),
    };
    assert_eq!(mq("108000,30"), "60.00");
    assert_eq!(mq("0,0"), "NaN");
    assert_eq!(mq("3600,0"), "Infinity");
    assert_eq!(mq("36000,0"), "Infinity");
    assert_eq!(mq("0,10"), "0.00");
    assert!(finalize_raw_mq("1,2,3").is_err());
    // the golden's records
    let (recs, _) = run_case(&case("mq_zero_depth"));
    let texts: Vec<&str> = recs.iter().map(|(v, _)| str_info(v, "MQ")).collect();
    assert_eq!(texts, ["NaN", "Infinity", "0.00"]);
    assert!(recs
        .iter()
        .all(|(v, _)| !v.info.contains_key("RAW_MQandDP")));
}

#[test]
fn strand_bias_from_sb() {
    // the table counts only when its sum exceeds min_count
    assert_eq!(table_from_sb(&[1, 0, 1, 0], 2), [[0, 0], [0, 0]]);
    assert_eq!(table_from_sb(&[1, 0, 1, 0], 0), [[1, 0], [1, 0]]);
    assert_eq!(table_from_sb(&[1, 1, 1, 0], 2), [[1, 1], [1, 0]]);
    assert_eq!(table_from_sb(&[0, 0, 0, 0], 0), [[0, 0], [0, 0]]);

    let (recs, _) = run_case(&case("sb_thresholds"));
    let fs_sor: Vec<(&str, &str)> = recs
        .iter()
        .map(|(v, _)| (str_info(v, "FS"), str_info(v, "SOR")))
        .collect();
    assert_eq!(
        fs_sor,
        [
            ("0.000", "0.693"),
            ("0.000", "0.693"),
            ("0.000", "1.609"),
            ("17.941", "0.795"),
        ]
    );
    // the same through the entry points
    let vc = &recs[3].0;
    assert!(
        vc.genotype.as_ref().unwrap().sb.is_none(),
        "SB is removed by the cleanup"
    );

    // allele_drop: FS and SOR use the SB over all of the GVCF's alts
    let (recs, _) = run_case(&case("allele_drop"));
    let golden = ggvcf_golden("allele_drop", "vcf");
    let want = records(&golden);
    assert_eq!(recs.len(), want.len());
    for ((vc, _), line) in recs.iter().zip(&want) {
        for key in ["FS", "SOR"] {
            let needle = format!("{key}={}", str_info(vc, key));
            assert!(
                line.split('\t')
                    .nth(7)
                    .unwrap()
                    .split(';')
                    .any(|f| f == needle),
                "{key} in {line}"
            );
        }
    }
}

#[test]
fn sb_entry_points_need_sb_and_a_variant() {
    let (recs, _) = run_case(&case("sb_thresholds"));
    let mut vc = recs[0].0.clone();
    // the cleanup removed SB: absent
    assert_eq!(fisher_strand_from_sb(&vc).unwrap(), None);
    assert_eq!(strand_odds_ratio_from_sb(&vc), None);
    vc.genotype.as_mut().unwrap().sb = Some(vec![150, 100, 90, 120]);
    assert_eq!(
        fisher_strand_from_sb(&vc).unwrap(),
        Some(InfoValue::Str("17.941".into()))
    );
    assert_eq!(
        strand_odds_ratio_from_sb(&vc),
        Some(InfoValue::Str("0.795".into()))
    );
    // no alternate: absent
    vc.alleles.truncate(1);
    assert_eq!(fisher_strand_from_sb(&vc).unwrap(), None);
    assert_eq!(strand_odds_ratio_from_sb(&vc), None);
}

#[test]
fn qd_without_likelihoods() {
    let (recs, _) = run_case(&case("sb_thresholds"));
    let mut vc = recs[0].0.clone();
    let qual = vc.qual.unwrap();
    // AD 20,20: depth 40
    assert_eq!(qd_value_without_likelihoods(&vc), QdValue::of(qual / 40.0));
    // AD all zero: FORMAT DP (Q14)
    let g = vc.genotype.as_mut().unwrap();
    g.ad = Some(vec![0, 0]);
    g.dp = Some(80);
    assert_eq!(qd_value_without_likelihoods(&vc), QdValue::of(qual / 80.0));
    // no AD: FORMAT DP too
    vc.genotype.as_mut().unwrap().ad = None;
    assert_eq!(qd_value_without_likelihoods(&vc), QdValue::of(qual / 80.0));
    // neither: no QD
    vc.genotype.as_mut().unwrap().dp = None;
    assert_eq!(qd_value_without_likelihoods(&vc), QdValue::None);
    // no QUAL: no QD
    vc.qual = None;
    assert_eq!(qd_value_without_likelihoods(&vc), QdValue::None);

    // the fixture: AD sums to 0 in no record, so cross-check the golden QD of mq_zero_depth
    let (recs, _) = run_case(&case("mq_zero_depth"));
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let qd = recs[0].1.resolve(&mut rng);
    assert_eq!(qd, Some(InfoValue::Str("12.32".into())));
}

#[test]
fn cleanup() {
    let (recs, _) = run_case(&case("phasing"));
    let pgt: Vec<(Option<&str>, bool)> = recs
        .iter()
        .map(|(v, _)| {
            let g = v.genotype.as_ref().unwrap();
            (g.pgt.as_deref(), g.sb.is_some())
        })
        .collect();
    // the hets keep HaplotypeCaller's PGT, the hom-var gets 1|1, SB is gone everywhere
    assert_eq!(
        pgt,
        [
            (Some("0|1"), false),
            (Some("1|0"), false),
            (Some("1|1"), false)
        ]
    );

    // MIN_DP moves to DP; a missing AD becomes [depth, 0, ...]
    let (recs, _) = run_case(&case("sb_thresholds"));
    let base = recs[0].0.clone();
    // cleanup runs inside annotate_and_clean: feed a record with MIN_DP and no AD
    let mut vc = base.clone();
    let g = vc.genotype.as_mut().unwrap();
    g.ad = None;
    g.dp = Some(40);
    g.min_dp = Some(33);
    g.sb = Some(vec![1, 2, 3, 4]);
    let (vc, _) = annotate_and_clean(vc).unwrap();
    let g = vc.genotype.as_ref().unwrap();
    assert_eq!((g.dp, g.min_dp), (Some(33), None));
    assert_eq!(g.ad, Some(vec![33, 0]));
    assert_eq!(g.sb, None);
    // depth 0: no AD made
    let mut vc = base;
    let g = vc.genotype.as_mut().unwrap();
    g.ad = None;
    g.dp = Some(0);
    let (vc, _) = annotate_and_clean(vc).unwrap();
    assert_eq!(vc.genotype.unwrap().ad, None);
}

#[test]
fn records_match_goldens() {
    let mut cases = 0;
    let mut kept = 0;
    for case in ggvcf_cases() {
        if ggvcf_golden_exit(&case) != 0 {
            continue;
        }
        cases += 1;
        let (recs, names) = run_case(&case);
        // one generator per run (case), drawn in file order
        let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
        let got: Vec<String> = recs
            .into_iter()
            .map(|(mut vc, qd)| {
                if let Some(v) = qd.resolve(&mut rng) {
                    vc.info.insert("QD".to_string(), v);
                }
                encode_record(&vc, &names[vc.contig]).unwrap()
            })
            .collect();
        let golden = ggvcf_golden(&case.name, "vcf");
        let want = records(&golden);
        assert_eq!(got.len(), want.len(), "{}: record count", case.name);
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(g.trim_end_matches('\n'), *w, "{}", case.name);
            kept += 1;
        }
    }
    assert_eq!(cases, 105);
    assert_eq!(kept, 307);
}
