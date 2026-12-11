//! The GenotypeGVCFs gVCF reader (`rgatk_hc::ggvcf`): the input and output headers against GATK's
//! goldens (`tests/golden/ggvcf/`), htsjdk's decoding rules, and GATK's startup checks.

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::ggvcfcases::{ggvcf_case, ggvcf_cases, ggvcf_golden, ggvcf_golden_exit, GgvcfCase};
use rgatk_common::reference::open_gatk;
use rgatk_hc::ggvcf::header::{output_header, InfoType, GGVCF_ADDED_LINES};
use rgatk_hc::ggvcf::reader::{decode_record, GvcfReader, InfoText, RawRecord};
use rgatk_hc::HcError;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The case's reference dictionary (`.fai`/`.dict` copies made in `dir` where the case needs
/// them).
fn reference_dict(case: &GgvcfCase, dir: &Path) -> Result<Vec<(String, u64)>, HcError> {
    let path = common::ggvcfcases::reference_for(case, dir);
    Ok(open_gatk(&path)?.dictionary())
}

fn no_cmdline(case: &GgvcfCase) -> bool {
    case.args
        .windows(2)
        .any(|w| w[0] == "--add-output-vcf-command-line" && w[1] == "false")
}

/// Every non-block record line of `case`'s input, decoded through the reader.
fn raw_records(case: &GgvcfCase) -> (GvcfReader, Vec<RawRecord>) {
    let dir = tempfile::tempdir().unwrap();
    let dict = reference_dict(case, dir.path()).unwrap();
    let mut reader = GvcfReader::open(&case.input, &dict, 0).unwrap();
    let mut out = Vec::new();
    while let Some(r) = reader.next_line().unwrap() {
        out.push(r);
    }
    (reader, out)
}

fn ref_asm_dict() -> Vec<(String, u64)> {
    open_gatk(&root().join("tests/fixtures/hc/ref_asm.fa"))
        .unwrap()
        .dictionary()
}

/// `header_lines`, then `records`, written as a plain `.vcf` in `dir`.
fn write_vcf(dir: &Path, name: &str, header_lines: &[&str], records: &[&str]) -> PathBuf {
    let mut text = String::new();
    for l in header_lines.iter().chain(records) {
        text.push_str(l);
        text.push('\n');
    }
    let path = dir.join(name);
    fs::write(&path, text).unwrap();
    path
}

const CHROM_1: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1";

#[test]
fn output_header_matches_goldens() {
    let mut checked = 0;
    for case in ggvcf_cases() {
        if ggvcf_golden_exit(&case) != 0 {
            continue;
        }
        let dir = tempfile::tempdir().unwrap();
        let dict = reference_dict(&case, dir.path()).unwrap();
        // Both decompression paths: the plain reader and the multithreaded one.
        let threads = checked % 2 * 2;
        let reader = GvcfReader::open(&case.input, &dict, threads)
            .unwrap_or_else(|e| panic!("{}: {e}", case.name));
        let got = output_header(reader.header(), !no_cmdline(&case), "").text();
        let golden = String::from_utf8(ggvcf_golden(&case.name, "vcf")).unwrap();
        let want: String = golden
            .lines()
            .filter(|l| l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect();
        assert_eq!(got, want, "{}: output header", case.name);
        checked += 1;
    }
    assert!(checked >= 100, "only {checked} ok cases");
}

#[test]
fn output_header_command_line_and_declared_ids() {
    let case = ggvcf_case("qd_draws");
    let (reader, _) = raw_records(&case);
    let line = "##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine=\"x\">";
    let h = output_header(reader.header(), true, line);
    let text = h.text();
    let lines: Vec<&str> = text.lines().collect();
    let at = |p: &str| lines.iter().position(|l| l.starts_with(p)).unwrap();
    // Sorted by text: the new command line sorts before the input's HaplotypeCaller one.
    assert!(
        at("##GATKCommandLine=<ID=GenotypeGVCFs") < at("##GATKCommandLine=<ID=HaplotypeCaller")
    );
    assert!(!text.contains("##GVCFBlock"));
    assert_eq!(h.contigs()[0], "chrA");
    // Without the tool lines, neither the command line nor `##source=GenotypeGVCFs`.
    let h = output_header(reader.header(), false, line).text();
    assert!(!h.contains("ID=GenotypeGVCFs"));
    assert!(!h.contains("##source=GenotypeGVCFs"));
    assert!(h.contains("##source=HaplotypeCaller"));
}

#[test]
fn output_header_dedups_text_and_keeps_conflicting_ids() {
    let dir = tempfile::tempdir().unwrap();
    // An input DP line whose text differs from GATK's: both are written. An input line equal to
    // an added one is written once. Contigs keep input order (chrB before chrA).
    let path = write_vcf(
        dir.path(),
        "h.g.vcf",
        &[
            "##fileformat=VCFv4.2",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Mine\">",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">",
            "##contig=<ID=chrB,length=1500>",
            "##contig=<ID=chrA,length=4000>",
            "##zzz=last",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
            CHROM_1,
        ],
        &[],
    );
    let reader = GvcfReader::open(&path, &ref_asm_dict(), 0).unwrap();
    let text = output_header(reader.header(), true, "").text();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(
        lines
            .iter()
            .filter(|l| l.starts_with("##INFO=<ID=DP,"))
            .count(),
        2
    );
    assert_eq!(
        lines
            .iter()
            .filter(|l| l.starts_with("##FILTER=<ID=LowQual,"))
            .count(),
        1
    );
    let at = |p: &str| lines.iter().position(|l| l.starts_with(p)).unwrap();
    assert!(at("##contig=<ID=chrB") < at("##contig=<ID=chrA"));
    assert!(at("##contig=<ID=chrA") < at("##source=GenotypeGVCFs"));
    assert!(at("##source=GenotypeGVCFs") < at("##zzz=last"));
    assert_eq!(lines[0], "##fileformat=VCFv4.2");
    assert_eq!(*lines.last().unwrap(), CHROM_1);
}

#[test]
fn added_lines_are_gatks() {
    let case = ggvcf_case("header_bare");
    let (reader, _) = raw_records(&case);
    let input = reader.header();
    let golden = String::from_utf8(ggvcf_golden("header_bare", "vcf")).unwrap();
    let added: Vec<&str> = golden
        .lines()
        .filter(|l| l.starts_with('#'))
        .filter(|l| !input.meta.iter().any(|m| m == l))
        .filter(|l| !l.starts_with("##fileformat="))
        .filter(|l| *l != "##source=GenotypeGVCFs")
        .filter(|l| !l.starts_with("#CHROM"))
        .collect();
    assert_eq!(GGVCF_ADDED_LINES, added.as_slice());
}

#[test]
fn input_header_fields() {
    let case = ggvcf_case("qd_draws");
    let (reader, _) = raw_records(&case);
    let h = reader.header();
    assert_eq!(h.sample, "sample1");
    assert_eq!(h.contigs[0], ("chrA".to_string(), 4000));
    assert_eq!(h.contigs.len(), 6);
    assert_eq!(h.info_types["DP"], InfoType::Integer);
    assert_eq!(h.info_types["MQRankSum"], InfoType::Float);
    assert!(h.meta.iter().any(|l| l.starts_with("##GVCFBlock0-10=")));
    assert!(!h.meta.iter().any(|l| l.starts_with("##fileformat")));
    assert!(!h.meta.iter().any(|l| l.starts_with("#CHROM")));
    // Input order.
    assert!(h.meta[0].starts_with("##ALT=<ID=NON_REF"));
}

#[test]
fn decoding_follows_htsjdk() {
    // Rank sums stay text.
    let case = ggvcf_case("ranksum_format");
    let (reader, raws) = raw_records(&case);
    let r = decode_record(&raws[0], reader.header()).unwrap();
    let info = |r: &rgatk_hc::ggvcf::reader::GvcfRecord, k: &str| {
        r.info
            .iter()
            .find(|(key, _)| key == k)
            .map(|(_, v)| v.clone())
    };
    assert_eq!(
        info(&r, "MQRankSum"),
        Some(InfoText::Value("-0.000".into()))
    );
    assert_eq!(
        info(&r, "ReadPosRankSum"),
        Some(InfoText::Value("1.235".into()))
    );
    assert_eq!(r.start, 100);
    assert_eq!(r.alleles.len(), 3);
    assert!(r.alleles[0].is_ref);
    assert!(r.alleles[2].is_non_ref());

    // Lists, phasing and the extended FORMAT attributes.
    let case = ggvcf_case("phasing");
    let (reader, raws) = raw_records(&case);
    let h = reader.header();
    let phasing_first = raws[0].clone();
    let r0 = decode_record(&raws[0], h).unwrap();
    assert_eq!(
        info(&r0, "MLEAC"),
        Some(InfoText::List(vec!["1".into(), "0".into()]))
    );
    let r1 = decode_record(&raws[1], h).unwrap();
    assert_eq!(r1.start, 110);
    let g = &r1.genotype;
    assert!(g.phased);
    assert_eq!(g.alleles, vec![Some(1), Some(0)]);
    assert_eq!(g.pgt.as_deref(), Some("1|0"));
    assert_eq!(g.pid.as_deref(), Some("100_T_A"));
    assert_eq!(g.ps, Some(100));
    assert_eq!(g.ad, Some(vec![20, 20, 0]));
    assert_eq!(g.dp, Some(40));
    assert_eq!(g.gq, Some(99));
    assert_eq!(g.pl, Some(vec![600, 0, 600, 660, 660, 1320]));
    let r2 = decode_record(&raws[2], h).unwrap();
    assert_eq!(r2.genotype.sb, Some(vec![0, 0, 20, 20]));
    assert!(r0.genotype.phased);

    // An unphased genotype; ID, QUAL and FILTER play no part.
    let case = ggvcf_case("allele_drop");
    let (reader, raws) = raw_records(&case);
    let r = decode_record(&raws[1], reader.header()).unwrap();
    assert!(!r.genotype.phased);
    assert_eq!(r.genotype.alleles, vec![Some(0), Some(2)]);
    assert_eq!(r.alleles.len(), 4);
    assert_eq!(
        info(&r, "MLEAC"),
        Some(InfoText::List(vec!["0".into(), "1".into(), "0".into()]))
    );

    // A block decodes too: END is an ordinary INFO value, not needed by the decoder.
    let fixture = fs::read_to_string(root().join("tests/fixtures/ggvcf/phasing.g.vcf")).unwrap();
    let (n, block) = fixture
        .lines()
        .enumerate()
        .find(|(_, l)| l.split('\t').nth(4) == Some("<NON_REF>"))
        .unwrap();
    let raw = RawRecord {
        contig: 0,
        start: block.split('\t').nth(1).unwrap().parse().unwrap(),
        line_number: n as u64 + 1,
        line: block.to_string(),
    };
    let b = decode_record(&raw, h).unwrap();
    assert!(matches!(info(&b, "END"), Some(InfoText::Value(_))));
    assert_eq!(b.alleles.len(), 2);
    assert!(b.genotype.min_dp.is_some());

    // A FORMAT key HaplotypeCaller never writes fails, naming it.
    let mut raw = phasing_first;
    raw.line = raw.line.replace(
        "GT:AD:DP:GQ:PGT:PID:PL:PS:SB",
        "GT:AD:DP:GQ:PGT:XYZ:PL:PS:SB",
    );
    let e = decode_record(&raw, h).unwrap_err();
    assert!(matches!(e, HcError::VcfInput { .. }), "{e:?}");
    assert!(e.to_string().contains("XYZ"), "{e}");
}

#[test]
fn info_and_format_edge_rules() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_vcf(
        dir.path(),
        "e.g.vcf",
        &[
            "##fileformat=VCFv4.2",
            "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
            "##contig=<ID=chrA,length=4000>",
            CHROM_1,
        ],
        &[
            // DB=0 is skipped; a bare DP is "."; `E=` is "."; a bare unknown key is a flag.
            "chrA\t5\t.\tA\tC,<NON_REF>\t.\t.\tDB=0;DP;E=;U\tGT:AD:DP:GQ:PL\t./.:.:12",
            "chrA\t6\t.\tA\tC,<NON_REF>\t.\t.\tDB;DP=3\tGT\t1",
        ],
    );
    let mut reader = GvcfReader::open(&path, &ref_asm_dict(), 0).unwrap();
    let r1 = reader.next_line().unwrap().unwrap();
    let r2 = reader.next_line().unwrap().unwrap();
    assert!(reader.next_line().unwrap().is_none());
    let h = reader.header();
    assert_eq!(h.info_types["DB"], InfoType::Flag);
    let d1 = decode_record(&r1, h).unwrap();
    assert_eq!(
        d1.info,
        vec![
            ("DP".to_string(), InfoText::Missing),
            ("E".to_string(), InfoText::Missing),
            ("U".to_string(), InfoText::Flag),
        ]
    );
    // `.` and trailing missing values are absent.
    let g = &d1.genotype;
    assert_eq!(g.alleles, vec![None, None]);
    assert!(!g.phased);
    assert_eq!(g.ad, None);
    assert_eq!(g.dp, Some(12));
    assert_eq!(g.gq, None);
    assert_eq!(g.pl, None);
    let d2 = decode_record(&r2, h).unwrap();
    assert_eq!(
        d2.info,
        vec![
            ("DB".to_string(), InfoText::Flag),
            ("DP".to_string(), InfoText::Value("3".into())),
        ]
    );
    assert_eq!(d2.genotype.alleles, vec![Some(1)]);
}

/// A missing `-V x.g.vcf.gz` is reported as GATK reports it (`IOUtils.assertFileIsReadable`,
/// `UserException.CouldNotReadInputFile`), not as a missing index.
#[test]
fn missing_input_file_precedes_index_check() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("nope.g.vcf.gz");
    let e = GvcfReader::open(&path, &ref_asm_dict(), 0).err().unwrap();
    assert!(matches!(e, HcError::CouldNotReadInputFile { .. }), "{e:?}");
    let text = e.to_string();
    assert!(
        text.starts_with("Couldn't read file file:///")
            || text.starts_with("Couldn't read file file:/"),
        "{text}"
    );
    assert!(
        text.ends_with("nope.g.vcf.gz. Error was: It doesn't exist."),
        "{text}"
    );
    // a directory is not a regular file
    let sub = dir.path().join("d.g.vcf.gz");
    std::fs::create_dir(&sub).unwrap();
    let e = GvcfReader::open(&sub, &ref_asm_dict(), 0)
        .err()
        .unwrap()
        .to_string();
    assert!(
        e.ends_with("d.g.vcf.gz. Error was: It isn't a regular file"),
        "{e}"
    );
}

/// Opens the reference and the gVCF and reads every line, as the run's start does.
fn startup(case: &GgvcfCase, dir: &Path) -> Result<usize, HcError> {
    let dict = reference_dict(case, dir)?;
    let mut reader = GvcfReader::open(&case.input, &dict, 0)?;
    let mut n = 0;
    while reader.next_line()?.is_some() {
        n += 1;
    }
    Ok(n)
}

#[test]
fn startup_checks() {
    let mut failing = 0;
    for case in ggvcf_cases() {
        let Some(text) = case.expect.strip_prefix("fail:") else {
            continue;
        };
        let dir = tempfile::tempdir().unwrap();
        let e = startup(&case, dir.path())
            .err()
            .unwrap_or_else(|| panic!("{}: no error", case.name));
        assert!(e.to_string().contains(text), "{}: {e}", case.name);
        failing += 1;
    }
    assert_eq!(failing, 6);

    let e = startup(&ggvcf_case("err_unindexed_gz"), Path::new("."))
        .unwrap_err()
        .to_string();
    assert!(
        e.starts_with("An index is required but was not found for file drivingVariantFile:"),
        "{e}"
    );
    assert!(
        e.ends_with("Try running IndexFeatureFile on the input."),
        "{e}"
    );
    let e = startup(&ggvcf_case("err_missing_contig"), Path::new(".")).unwrap_err();
    assert!(matches!(e, HcError::ReferenceLacksContig { .. }), "{e:?}");
    assert_eq!(
        e.to_string(),
        "Given reference file does not have data at the requested contig(chrZ)!"
    );

    // A plain gVCF without an index opens and reads.
    let plain = ggvcf_case("plain_unindexed");
    assert!(startup(&plain, Path::new(".")).unwrap() > 0);

    // Two samples, and none, are refused.
    let dir = tempfile::tempdir().unwrap();
    for (name, chrom) in [
        ("two.g.vcf", format!("{CHROM_1}\tsample2")),
        (
            "none.g.vcf",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_string(),
        ),
    ] {
        let path = write_vcf(
            dir.path(),
            name,
            &[
                "##fileformat=VCFv4.2",
                "##contig=<ID=chrA,length=4000>",
                &chrom,
            ],
            &[],
        );
        let e = GvcfReader::open(&path, &ref_asm_dict(), 0).err().unwrap();
        assert!(matches!(e, HcError::GvcfSamples { .. }), "{name}: {e:?}");
        assert!(e.to_string().contains("single-sample gVCFs"), "{e}");
    }

    // A record on a contig the header does not declare fails, naming it.
    let path = write_vcf(
        dir.path(),
        "undeclared.g.vcf",
        &[
            "##fileformat=VCFv4.2",
            "##contig=<ID=chrA,length=4000>",
            CHROM_1,
        ],
        &["chrB\t5\t.\tA\t<NON_REF>\t.\t.\tEND=6\tGT\t0/0"],
    );
    let mut reader = GvcfReader::open(&path, &ref_asm_dict(), 0).unwrap();
    let e = reader.next_line().unwrap_err();
    assert!(matches!(e, HcError::VcfInput { line: 4, .. }), "{e:?}");
    assert!(e.to_string().contains("chrB"), "{e}");
}

#[test]
fn blocks_are_skipped_but_checked() {
    // Records come back in file order, blocks counted but not returned.
    for name in ["qd_draws", "spandel", "phasing"] {
        let case = ggvcf_case(name);
        let fixture =
            fs::read_to_string(root().join(format!("tests/fixtures/ggvcf/{name}.g.vcf"))).unwrap();
        let mut want = Vec::new();
        let mut blocks = 0;
        for (i, l) in fixture.lines().enumerate() {
            if l.starts_with('#') {
                continue;
            }
            if l.split('\t').nth(4) == Some("<NON_REF>") {
                blocks += 1;
            } else {
                want.push((i as u64 + 1, l.to_string()));
            }
        }
        for threads in [0, 3] {
            let dir = tempfile::tempdir().unwrap();
            let dict = reference_dict(&case, dir.path()).unwrap();
            let mut reader = GvcfReader::open(&case.input, &dict, threads).unwrap();
            let mut got = Vec::new();
            while let Some(r) = reader.next_line().unwrap() {
                let f: Vec<&str> = r.line.split('\t').collect();
                assert_eq!(reader.header().contigs[r.contig].0, f[0]);
                assert_eq!(r.start.to_string(), f[1]);
                got.push((r.line_number, r.line));
            }
            assert_eq!(got, want, "{name}");
            assert_eq!(reader.blocks_skipped(), blocks, "{name}");
            assert!(blocks > 0);
        }
    }

    // The chrZ block of contig_missing fails, although blocks are never returned; every
    // record before it is returned first.
    let case = ggvcf_case("err_missing_contig");
    let dir = tempfile::tempdir().unwrap();
    let dict = reference_dict(&case, dir.path()).unwrap();
    let mut reader = GvcfReader::open(&case.input, &dict, 0).unwrap();
    let mut n = 0;
    let e = loop {
        match reader.next_line() {
            Ok(Some(_)) => n += 1,
            Ok(None) => panic!("no error"),
            Err(e) => break e,
        }
    };
    assert_eq!(n, 6);
    assert!(matches!(e, HcError::ReferenceLacksContig { ref contig } if contig == "chrZ"));
}
