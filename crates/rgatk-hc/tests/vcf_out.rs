//! VCF writer against GATK 4.6.2.0 HaplotypeCaller output (htsjdk `VCFEncoder`): the header and
//! every record line of two GATK runs (`tests/golden/hc/vcf/hc_synthetic.vcf`, `hc_snv_indel.vcf`;
//! the `##GATKCommandLine` line removed) are rebuilt from a parsed `VariantContext` and compared
//! byte for byte; encoder rules by hand; plain and BGZF + tabix output.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::vcf_out::{encode_record, VcfHeader, VcfWriter};

fn golden(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../tests/golden/hc/vcf/{name}"));
    fs::read_to_string(p).unwrap()
}

const CMD: &str = "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"HaplotypeCaller --x\",Version=\"4.6.2.0\",Date=\"D\">";

/// The `##contig` lines of a golden, as the sequence dictionary.
fn dict_of(text: &str) -> Vec<(String, u64)> {
    text.lines()
        .filter_map(|l| l.strip_prefix("##contig=<ID="))
        .map(|l| {
            let (id, rest) = l.split_once(",length=").unwrap();
            (id.to_owned(), rest.trim_end_matches('>').parse().unwrap())
        })
        .collect()
}

fn info_types(text: &str) -> BTreeMap<String, (String, String)> {
    let mut m = BTreeMap::new();
    for l in text.lines().filter(|l| l.starts_with("##INFO=<")) {
        let f: Vec<&str> = l.split(',').collect();
        let id = f[0].trim_start_matches("##INFO=<ID=").to_owned();
        let num = f[1].trim_start_matches("Number=").to_owned();
        let ty = f[2].trim_start_matches("Type=").to_owned();
        m.insert(id, (num, ty));
    }
    m
}

fn ints(s: &str) -> Vec<i32> {
    s.split(',').map(|x| x.parse().unwrap()).collect()
}

/// Rebuild a `VariantContext` from a GATK record line. INFO Integer fields are typed; AF and
/// MLEAF (formatted by the encoder, `formatVCFDouble`) are doubles; the other Floats are
/// `String.format` output in GATK and stay strings.
fn parse_record(
    line: &str,
    dict: &[(String, u64)],
    types: &BTreeMap<String, (String, String)>,
) -> VariantContext {
    let f: Vec<&str> = line.split('\t').collect();
    let contig = dict.iter().position(|(n, _)| n == f[0]).unwrap();
    let start: i32 = f[1].parse().unwrap();
    assert_eq!(f[2], ".");
    let mut alleles = vec![Allele::create(f[3].as_bytes(), true).unwrap()];
    for a in f[4].split(',') {
        alleles.push(Allele::create(a.as_bytes(), false).unwrap());
    }
    let end = start + f[3].len() as i32 - 1;
    let mut vc = VariantContext::new(contig, start, end, alleles).unwrap();
    vc.qual = (f[5] != ".").then(|| f[5].parse().unwrap());
    assert_eq!(f[6], ".");
    if f[7] != "." {
        for kv in f[7].split(';') {
            let (k, v) = match kv.split_once('=') {
                Some((k, v)) => (k, Some(v)),
                None => (kv, None),
            };
            let value = match (v, types.get(k)) {
                (None, _) => InfoValue::Flag,
                (Some(v), Some((num, ty))) if ty == "Integer" => {
                    if num == "1" {
                        InfoValue::Int(v.parse().unwrap())
                    } else {
                        InfoValue::IntList(ints(v))
                    }
                }
                (Some(v), _) if k == "AF" || k == "MLEAF" => {
                    InfoValue::DoubleList(v.split(',').map(|x| x.parse().unwrap()).collect())
                }
                (Some(v), _) => InfoValue::Str(v.to_owned()),
            };
            vc.info.insert(k.to_owned(), value);
        }
    }
    assert_eq!(f[8], "GT:AD:DP:GQ:PL");
    let g: Vec<&str> = f[9].split(':').collect();
    vc.genotype = Some(Genotype {
        alleles: g[0].split('/').map(|a| Some(a.parse().unwrap())).collect(),
        ad: Some(ints(g[1])),
        dp: Some(g[2].parse().unwrap()),
        gq: Some(g[3].parse().unwrap()),
        min_dp: None,
        sb: None,
        pl: Some(ints(g[4])),
        ..Default::default()
    });
    vc
}

fn without_command_line(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| !l.starts_with("##GATKCommandLine"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn header_matches_gatk_for_two_dictionaries() {
    for name in ["hc_synthetic.vcf", "hc_snv_indel.vcf"] {
        let text = golden(name);
        let dict = dict_of(&text);
        let h = VcfHeader::haplotype_caller(&dict, "sample1", "ref.fa", CMD);
        let out = h.text();
        // GATK's order: the command line follows the last FORMAT line and precedes the first INFO.
        let lines: Vec<&str> = out.lines().collect();
        let pos = lines.iter().position(|l| *l == CMD).unwrap();
        assert!(lines[pos - 1].starts_with("##FORMAT="));
        assert!(lines[pos + 1].starts_with("##INFO="));
        assert_eq!(
            without_command_line(&out),
            without_command_line(&text)[..out.lines().count() - 1].to_vec(),
            "{name}"
        );
        assert!(out.ends_with("\tFORMAT\tsample1\n"));
        // No command line: the line is left out.
        let h = VcfHeader::haplotype_caller(&dict, "sample1", "ref.fa", "");
        assert_eq!(
            h.text().lines().map(str::to_owned).collect::<Vec<_>>(),
            without_command_line(&text)[..h.text().lines().count()].to_vec()
        );
    }
}

#[test]
fn records_match_gatk_byte_for_byte() {
    let mut n = 0;
    for name in ["hc_synthetic.vcf", "hc_snv_indel.vcf"] {
        let text = golden(name);
        let dict = dict_of(&text);
        let types = info_types(&text);
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let vc = parse_record(line, &dict, &types);
            assert_eq!(encode_record(&vc, &dict[vc.contig].0).unwrap(), line);
            n += 1;
        }
    }
    assert!(n >= 40, "{n}");
}

fn snp() -> VariantContext {
    let mut vc = VariantContext::new(
        0,
        10,
        10,
        vec![
            Allele::create(b"A", true).unwrap(),
            Allele::create(b"C", false).unwrap(),
        ],
    )
    .unwrap();
    vc.qual = Some(30.0);
    vc.genotype = Some(Genotype {
        alleles: vec![Some(0), Some(1)],
        pl: Some(vec![30, 0, 40]),
        ad: Some(vec![3, 4]),
        dp: Some(7),
        gq: Some(30),
        ..Default::default()
    });
    vc
}

fn tail(rec: &str) -> String {
    rec.split('\t').skip(8).collect::<Vec<_>>().join("\t")
}

#[test]
fn encoder_rules() {
    // QUAL: `%.2f` with `.00` removed, `.` when missing; PASS / filters sorted; GQ capped at 99.
    let mut vc = snp();
    assert_eq!(
        encode_record(&vc, "c").unwrap(),
        "c\t10\t.\tA\tC\t30\t.\t.\tGT:AD:DP:GQ:PL\t0/1:3,4:7:30:30,0,40"
    );
    vc.qual = Some(30.005);
    vc.filters = Some(vec![]);
    vc.genotype.as_mut().unwrap().gq = Some(150);
    assert_eq!(
        encode_record(&vc, "c").unwrap(),
        "c\t10\t.\tA\tC\t30.01\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:3,4:7:99:30,0,40"
    );
    vc.qual = None;
    vc.filters = Some(vec!["Z".into(), "LowQual".into()]);
    assert_eq!(
        encode_record(&vc, "c").unwrap(),
        "c\t10\t.\tA\tC\t.\tLowQual;Z\t.\tGT:AD:DP:GQ:PL\t0/1:3,4:7:99:30,0,40"
    );
    // INFO in key order; flags bare; formatVCFDouble; empty lists are `.`.
    let mut vc = snp();
    vc.info.insert("Z".into(), InfoValue::Flag);
    vc.info.insert("B".into(), InfoValue::Double(0.5));
    vc.info.insert(
        "A".into(),
        InfoValue::DoubleList(vec![0.005, 12.0, 1.0, 0.0]),
    );
    vc.info.insert("C".into(), InfoValue::IntList(vec![]));
    vc.info
        .insert("D".into(), InfoValue::StrList(vec!["x".into(), "y".into()]));
    vc.info.insert("E".into(), InfoValue::Int(-3));
    assert_eq!(
        encode_record(&vc, "c").unwrap().split('\t').nth(7).unwrap(),
        "A=5.000e-03,12.00,1.00,0.00;B=0.500;C=.;D=x,y;E=-3;Z"
    );
    // Trailing missing FORMAT values are stripped; GT alone keeps no colon.
    let mut vc = snp();
    vc.genotype = Some(Genotype {
        alleles: vec![None, None],
        pl: None,
        ad: None,
        dp: None,
        gq: None,
        ..Default::default()
    });
    assert_eq!(tail(&encode_record(&vc, "c").unwrap()), "GT\t./.");
    let mut vc = snp();
    vc.genotype = Some(Genotype {
        alleles: vec![Some(1)],
        pl: Some(vec![9, 0]),
        ad: None,
        dp: Some(5),
        gq: None,
        ..Default::default()
    });
    assert_eq!(tail(&encode_record(&vc, "c").unwrap()), "GT:DP:PL\t1:5:9,0");
    // A record without a genotype: GT with two no-calls (htsjdk's missing genotype).
    let mut vc = snp();
    vc.genotype = None;
    assert_eq!(tail(&encode_record(&vc, "c").unwrap()), "GT\t./.");
    // Multi-allelic, spanning deletion, and a reference-only context (`.` ALT).
    let vc = VariantContext::new(
        0,
        5,
        7,
        vec![
            Allele::create(b"GTA", true).unwrap(),
            Allele::create(b"G", false).unwrap(),
            Allele::span_del(),
            Allele::create(b"GTTA", false).unwrap(),
        ],
    )
    .unwrap();
    assert_eq!(
        encode_record(&vc, "c").unwrap().split('\t').nth(4).unwrap(),
        "G,*,GTTA"
    );
    let vc = VariantContext::new(0, 5, 5, vec![Allele::create(b"G", true).unwrap()]).unwrap();
    assert_eq!(
        encode_record(&vc, "c").unwrap().split('\t').nth(4).unwrap(),
        "."
    );
}

fn scratch() -> tempfile::TempDir {
    tempfile::tempdir().unwrap()
}

fn written_records() -> (Vec<(String, u64)>, Vec<String>, Vec<VariantContext>) {
    let text = golden("hc_synthetic.vcf");
    let dict = dict_of(&text);
    let types = info_types(&text);
    let lines: Vec<String> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect();
    let vcs = lines
        .iter()
        .map(|l| parse_record(l, &dict, &types))
        .collect();
    (dict, lines, vcs)
}

#[test]
fn plain_vcf_is_header_plus_records() {
    let (dict, lines, vcs) = written_records();
    let dir = scratch();
    let path: PathBuf = dir.path().join("o.vcf");
    let header = VcfHeader::haplotype_caller(&dict, "sample1", "ref.fa", CMD);
    let mut w = VcfWriter::create(&path, header.clone()).unwrap();
    for vc in &vcs {
        w.write(vc).unwrap();
    }
    w.finish().unwrap();
    let expect = format!("{}{}\n", header.text(), lines.join("\n"));
    assert_eq!(fs::read_to_string(&path).unwrap(), expect);
    assert!(!dir.path().join("o.vcf.tbi").exists());
}

#[test]
fn bgzf_output_is_readable_and_tabix_queries_work() {
    use noodles::core::Region;
    use noodles::vcf;
    let (dict, lines, vcs) = written_records();
    let dir = scratch();
    let path = dir.path().join("o.vcf.gz");
    let header = VcfHeader::haplotype_caller(&dict, "sample1", "ref.fa", CMD);
    let mut w = VcfWriter::create(&path, header.clone()).unwrap();
    for vc in &vcs {
        w.write(vc).unwrap();
    }
    w.finish().unwrap();
    let tbi = dir.path().join("o.vcf.gz.tbi");
    assert!(tbi.exists());

    // Whole-file text round trip through BGZF.
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut noodles::bgzf::io::Reader::new(fs::File::open(&path).unwrap()),
        &mut text,
    )
    .unwrap();
    assert_eq!(text, format!("{}{}\n", header.text(), lines.join("\n")));

    // Queries return exactly the overlapping records.
    let mut reader = vcf::io::indexed_reader::Builder::default()
        .build_from_path(&path)
        .unwrap();
    let vh = reader.read_header().unwrap();
    let query = |region: &str, reader: &mut vcf::io::IndexedReader<_>| -> Vec<usize> {
        let region: Region = region.parse().unwrap();
        reader
            .query(&vh, &region)
            .unwrap()
            .records()
            .map(|r| usize::from(r.unwrap().variant_start().unwrap().unwrap()))
            .collect()
    };
    let expect = |chrom: &str, lo: usize, hi: usize| -> Vec<usize> {
        lines
            .iter()
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let p: usize = f[1].parse().unwrap();
                (f[0] == chrom && p >= lo && p <= hi).then_some(p)
            })
            .collect()
    };
    for (chrom, lo, hi) in [
        ("chr1", 1000, 1200),
        ("chr1", 2099, 2099),
        ("chr2", 1, 1500),
        ("chr2", 305, 905),
        ("chr1", 1, 3000),
        ("chr1", 2500, 3000),
    ] {
        assert_eq!(
            query(&format!("{chrom}:{lo}-{hi}"), &mut reader),
            expect(chrom, lo, hi),
            "{chrom}:{lo}-{hi}"
        );
    }
    assert!(expect("chr1", 1000, 1200).len() > 3);
}

#[test]
fn record_with_unknown_info_key_or_contig_is_an_error() {
    let (dict, _, vcs) = written_records();
    let dir = scratch();
    let header = VcfHeader::haplotype_caller(&dict, "sample1", "ref.fa", CMD);
    let mut w = VcfWriter::create(&dir.path().join("e.vcf"), header).unwrap();
    let mut vc = vcs[0].clone();
    vc.info.insert("NOPE".into(), InfoValue::Int(1));
    let e = w.write(&vc).unwrap_err().to_string();
    assert!(e.contains("Key NOPE found in VariantContext field INFO at chr1:700 but this key isn't defined in the VCFHeader"), "{e}");
    let mut vc = vcs[0].clone();
    vc.contig = 9;
    assert!(w.write(&vc).is_err());
    let mut vc = vcs[0].clone();
    vc.filters = Some(vec!["Nope".into()]);
    assert!(w
        .write(&vc)
        .unwrap_err()
        .to_string()
        .contains("Key Nope found in VariantContext field FILTER"));
}

#[test]
fn sb_is_written_after_pl() {
    // GVCF FORMAT keys: GT then sorted, so SB follows PL (htsjdk `VCFEncoder.calcVCFGenotypeKeys`)
    let mut vc = snp();
    vc.genotype.as_mut().unwrap().sb = Some(vec![2, 1, 3, 0]);
    assert_eq!(
        encode_record(&vc, "c").unwrap(),
        "c\t10\t.\tA\tC\t30\t.\t.\tGT:AD:DP:GQ:PL:SB\t0/1:3,4:7:30:30,0,40:2,1,3,0"
    );
}

/// A flow golden's header (`tests/golden/hc/flow/<case>.vcf`, no `##GATKCommandLine`).
fn flow_header(case: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../../tests/golden/hc/flow/{case}.vcf"));
    fs::read_to_string(p)
        .unwrap()
        .lines()
        .take_while(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect()
}

const FLOW_PLOIDY1_NOTE: &str = "##rgatkNote=<ID=FlowModePloidy1,Description=\"--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.\">";

/// `--flow-mode ADVANCED`'s header lines: GATK's headers with and without allele filtering (the
/// four INFO lines in their sorted places, three of them only with filtering), and the ploidy-1
/// note between the contigs and `##source` only at ploidy 1 with filtering, kept without the
/// tool lines.
#[test]
fn flow_header_lines_match_gatk() {
    use rgatk_hc::flow::FlowConfig;
    let adv = FlowConfig::ADVANCED;
    let nofilter = FlowConfig {
        filter_alleles: false,
        ..adv
    };
    for (case, cfg, ploidy) in [
        ("flow_basic", adv, 2),
        ("flow_basic.p3", adv, 3),
        ("flow_nofilter", nofilter, 2),
        ("flow_basic.p1nf", nofilter, 1),
    ] {
        let gatk = flow_header(case);
        let dict = dict_of(&gatk);
        let sample = gatk.lines().last().unwrap().rsplit('\t').next().unwrap();
        let h = VcfHeader::haplotype_caller(&dict, sample, "", "").with_flow_lines(&cfg, ploidy);
        assert_eq!(h.text(), gatk, "{case}");
    }
    // ploidy 1 with filtering: GATK has no answer; its ploidy-2 header plus the note
    let gatk = flow_header("flow_basic");
    let dict = dict_of(&gatk);
    let sample = gatk.lines().last().unwrap().rsplit('\t').next().unwrap();
    let mut want: Vec<String> = gatk.lines().map(str::to_owned).collect();
    let source = want
        .iter()
        .position(|l| l == "##source=HaplotypeCaller")
        .unwrap();
    assert!(want[source - 1].starts_with("##contig="));
    want.insert(source, FLOW_PLOIDY1_NOTE.to_owned());
    let h = VcfHeader::haplotype_caller(&dict, sample, "", CMD).with_flow_lines(&adv, 1);
    let lines: Vec<String> = h.text().lines().map(str::to_owned).collect();
    assert_eq!(without_command_line(&h.text()), want);
    let cmd = lines.iter().position(|l| l == CMD).unwrap();
    assert!(lines[cmd - 1].starts_with("##FORMAT=") && lines[cmd + 1].starts_with("##INFO="));
    // --add-output-vcf-command-line false: no ##source, the note stays after the contigs
    let h = h.without_tool_lines();
    want.retain(|l| l != "##source=HaplotypeCaller");
    assert_eq!(
        h.text().lines().map(str::to_owned).collect::<Vec<_>>(),
        want
    );
}
