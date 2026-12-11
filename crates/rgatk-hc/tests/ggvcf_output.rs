//! GenotypeGVCFs' output files: BGZF with its `.tbi` (or none with `create_index: false`), the
//! run's `##GATKCommandLine=<ID=GenotypeGVCFs,…>` line where GATK sorts it, BCF refused, nothing
//! left behind by a cancelled run, and the QD draws of deferred `*` records in file order.

mod common;

use std::fs;
use std::path::Path;

use common::ggvcfcases::{dir_names, ggvcf_case, ggvcf_config, ggvcf_golden, records};
use rgatk_hc::ggvcf::stage::{OrderedStage, RecordOutcome};
use rgatk_hc::ggvcf::{run_genotype_gvcfs, GgvcfTuning};
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::HcError;
use rgatk_java::jformat::format_fixed;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn bgzf_text(path: &Path) -> Vec<u8> {
    let mut text = Vec::new();
    std::io::Read::read_to_end(
        &mut noodles::bgzf::io::Reader::new(fs::File::open(path).unwrap()),
        &mut text,
    )
    .unwrap();
    text
}

#[test]
fn bgzf_output_and_index() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir(&out).unwrap();
    let case = ggvcf_case("qd_draws");
    let golden = ggvcf_golden("qd_draws", "vcf");
    let output = out.join("o.vcf.gz");
    let config = ggvcf_config(
        &case,
        &dir.path().join("ref"),
        output.clone(),
        1,
        GgvcfTuning::default(),
    );
    let summary = run_genotype_gvcfs(&config).unwrap();
    assert_eq!(summary.records_written, 4);
    let bytes = fs::read(&output).unwrap();
    assert_eq!(&bytes[..4], &[0x1f, 0x8b, 8, 4], "BGZF magic");
    assert!(bgzf_text(&output) == golden, "the BGZF text is the golden");
    assert_eq!(dir_names(&out), ["o.vcf.gz", "o.vcf.gz.tbi"]);

    // a tabix query at a golden record's position returns that record
    let want = records(&golden)[2];
    let pos: usize = want.split('\t').nth(1).unwrap().parse().unwrap();
    let mut reader = noodles::vcf::io::indexed_reader::Builder::default()
        .build_from_path(&output)
        .unwrap();
    let h = reader.read_header().unwrap();
    let region: noodles::core::Region = format!("chrA:{pos}-{pos}").parse().unwrap();
    let starts: Vec<usize> = reader
        .query(&h, &region)
        .unwrap()
        .records()
        .map(|r| usize::from(r.unwrap().variant_start().unwrap().unwrap()))
        .collect();
    assert_eq!(starts, [pos]);

    // no index when it is turned off
    let output = out.join("n.vcf.gz");
    let config = rgatk_hc::ggvcf::GgvcfRunConfig {
        output: output.clone(),
        create_index: false,
        ..config
    };
    run_genotype_gvcfs(&config).unwrap();
    assert!(bgzf_text(&output) == golden);
    assert_eq!(dir_names(&out), ["n.vcf.gz", "o.vcf.gz", "o.vcf.gz.tbi"]);
}

#[test]
fn command_line_line() {
    let dir = tempfile::tempdir().unwrap();
    let case = ggvcf_case("qd_draws");
    let output = dir.path().join("o.vcf");
    let mut config = ggvcf_config(
        &case,
        &dir.path().join("ref"),
        output.clone(),
        1,
        GgvcfTuning::default(),
    );
    config.command_line = "GenotypeGVCFs -V x".to_string();
    run_genotype_gvcfs(&config).unwrap();
    let text = fs::read_to_string(&output).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let prefix = format!(
        "##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine=\"GenotypeGVCFs -V x\",Version=\"rgatk {}\",Date=\"",
        env!("CARGO_PKG_VERSION")
    );
    let at: Vec<usize> = (0..lines.len())
        .filter(|&i| lines[i].starts_with("##GATKCommandLine=<ID=GenotypeGVCFs,"))
        .collect();
    assert_eq!(at.len(), 1, "one GenotypeGVCFs command line");
    let at = at[0];
    assert!(lines[at].starts_with(&prefix), "{}", lines[at]);
    assert!(lines[at].ends_with("\">"), "{}", lines[at]);
    // GATK sorts it just before the input's HaplotypeCaller command line; everything else is the
    // golden
    assert!(
        lines[at + 1].starts_with("##GATKCommandLine=<ID=HaplotypeCaller,"),
        "{}",
        lines[at + 1]
    );
    let golden = String::from_utf8(ggvcf_golden("qd_draws", "vcf")).unwrap();
    let mut without: Vec<&str> = lines.clone();
    without.remove(at);
    assert_eq!(without, golden.lines().collect::<Vec<_>>());

    // --add-output-vcf-command-line false: neither GenotypeGVCFs line, whatever the command line
    config.add_output_vcf_command_line = false;
    run_genotype_gvcfs(&config).unwrap();
    let no_cmdline = ggvcf_golden("header_no_cmdline", "vcf");
    assert!(fs::read(&output).unwrap() == no_cmdline);
}

#[test]
fn bcf_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir(&out).unwrap();
    let case = ggvcf_case("qd_draws");
    let config = ggvcf_config(
        &case,
        &dir.path().join("ref"),
        out.join("o.bcf"),
        1,
        GgvcfTuning::default(),
    );
    let e = run_genotype_gvcfs(&config).unwrap_err();
    assert!(matches!(e, HcError::Usage(_)), "{e:?}");
    assert_eq!(
        e.to_string(),
        "BCF output is not supported by rgatk; use .vcf or .vcf.gz"
    );
    assert_eq!(dir_names(&out), Vec::<String>::new());
}

#[test]
fn cancelled_run_leaves_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir(&out).unwrap();
    let case = ggvcf_case("qd_draws");
    for name in ["o.vcf", "o.vcf.gz"] {
        let config = ggvcf_config(
            &case,
            &dir.path().join("ref"),
            out.join(name),
            1,
            GgvcfTuning::default(),
        );
        config.cancel.cancel();
        let e = run_genotype_gvcfs(&config).unwrap_err();
        assert!(matches!(e, HcError::Interrupted), "{e:?}");
        assert_eq!(dir_names(&out), Vec::<String>::new(), "{name}");
    }
}

/// A deferred `*` record (finished in the ordered stage against the live deletion queue) draws
/// its QD fix-up in its file position: between the deletion before it and the SNV after it.
#[test]
fn deferred_star_draws_in_file_order() {
    let dir = tempfile::tempdir().unwrap();
    let case = ggvcf_case("qd_draws");
    let fixture = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/ggvcf/qd_draws.g.vcf"),
    )
    .unwrap();
    let mut text: String = fixture
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    // QD = QUAL / 10 >= 35 for all three: each draws once
    for l in [
        "chrA\t100\t.\tTTGA\tT,<NON_REF>\t592.60\t.\tDP=40;RAW_MQandDP=144000,40\tGT:AD:DP:GQ:PL:SB\t0/1:5,5,0:10:99:600,0,700,630,720,1400:10,10,10,10",
        "chrA\t102\t.\tG\t*,A,<NON_REF>\t1000.06\t.\tDP=40;RAW_MQandDP=144000,40\tGT:AD:DP:GQ:PL:SB\t1/2:0,5,5,0:10:99:1000,500,600,500,0,600,1100,620,620,1300:0,0,20,20",
        "chrA\t500\t.\tG\tA,<NON_REF>\t1985.06\t.\tDP=40;RAW_MQandDP=144000,40\tGT:AD:DP:GQ:PL:SB\t1/1:0,10,0:10:99:2000,150,0,2000,150,2000:0,0,20,20",
    ] {
        text.push_str(l);
        text.push('\n');
    }
    let input = dir.path().join("in.g.vcf");
    fs::write(&input, text).unwrap();
    let output = dir.path().join("o.vcf");
    let mut config = ggvcf_config(
        &case,
        &dir.path().join("ref"),
        output.clone(),
        1,
        GgvcfTuning::default(),
    );
    config.variant = input;
    let summary = run_genotype_gvcfs(&config).unwrap();
    assert_eq!(summary.deferred, 1);
    assert_eq!(summary.records_read, 3);
    assert_eq!(summary.records_written, 3);
    let vcf = fs::read(&output).unwrap();
    let got: Vec<(String, String, String)> = records(&vcf)
        .iter()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let qd = f[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("QD="))
                .unwrap();
            (f[1].to_string(), f[4].to_string(), qd.to_string())
        })
        .collect();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut draw = || format_fixed(30.0 + 3.0 * rng.next_gaussian(), 2);
    let want = [
        ("100".to_string(), "T".to_string(), draw()),
        ("102".to_string(), "*,A".to_string(), draw()),
        ("500".to_string(), "A".to_string(), draw()),
    ];
    assert_eq!(got, want);
}

fn biallelic(start: i32, alt: &[u8]) -> VariantContext {
    let alleles = vec![
        Allele::create(b"G", true).unwrap(),
        Allele::create(alt, false).unwrap(),
    ];
    let mut vc = VariantContext::new(0, start, start, alleles).unwrap();
    vc.genotype = Some(Genotype {
        alleles: vec![Some(0), Some(1)],
        ..Genotype::default()
    });
    vc
}

/// `GenotypeGVCFs.apply` drops a spanning-deletion-only record (one alt, `*`) after its QD draw
/// (the draw happens in `annotateContext`, before `apply` sees the record).
#[test]
fn spanning_deletion_only_draws_then_drops() {
    use rgatk_hc::annotate::qual_by_depth::QdValue;
    let mut stage = OrderedStage::default();
    for (start, alt) in [(10, &b"*"[..]), (20, &b"A"[..])] {
        stage
            .take(RecordOutcome::Called {
                contig: 0,
                start,
                deletion_sizes: Vec::new(),
                record: Some((biallelic(start, alt), QdValue::NeedsFixup)),
            })
            .unwrap();
    }
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let written = stage.draw(&mut rng);
    assert_eq!(written.len(), 1);
    assert_eq!(written[0].start, 20);
    let mut fresh = JavaRandom::new(GATK_RANDOM_SEED);
    fresh.next_gaussian();
    let second = format_fixed(30.0 + 3.0 * fresh.next_gaussian(), 2);
    assert_eq!(written[0].info.get("QD"), Some(&InfoValue::Str(second)));
    assert!(stage.draw(&mut rng).is_empty(), "draw empties the stage");

    // a Failed outcome is its error
    let e = stage
        .take(RecordOutcome::Failed(HcError::Interrupted))
        .unwrap_err();
    assert!(matches!(e, HcError::Interrupted));
}
