//! GVCF mode against GATK 4.6.2.0: the GQ bands (`GVCFBlockCombiner.parsePartitions`, with the
//! error messages `HaplotypeCallerEngine.makeVCFWriter` renders), the block combiner
//! (`GVCFWriter` / `GVCFBlockCombiner` / `HomRefBlock`) replayed on the hand-built item streams
//! of `tests/fixtures/hc/gvcf_combiner_cases.txt` and compared byte for byte with the records
//! GATK writes for them (`tests/golden/hc/gvcf/combiner/<case>.vcf`, from
//! `scripts/oracle/hc-gvcf-combiner-fixtures.jsh`), the `-ERC GVCF` header (goldens from
//! `scripts/oracle/make-hc-gvcf-cases.sh --headers`), the commons median, and the tabix index
//! of a block record (by its END).

use std::fs;
use std::path::{Path, PathBuf};

use rgatk_hc::gatk_math::commons_median;
use rgatk_hc::gvcf::{
    parse_partitions, GvcfBlockCombiner, GvcfItem, GvcfOptions, PlVec, RefSite, DEFAULT_GQ_BANDS,
};
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::vcf_out::{encode_record, VcfHeader, VcfWriter};
use rgatk_hc::HcError;

fn repo(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
}

const WGSE: [i32; 4] = [10, 20, 30, 60];

// ---------------------------------------------------------------- bands

#[test]
fn default_bands_are_gatks() {
    let mut want: Vec<i32> = (1..=60).collect();
    want.extend([70, 80, 90, 99]);
    assert_eq!(DEFAULT_GQ_BANDS.to_vec(), want);
    let o = GvcfOptions::default();
    assert_eq!(o.bands, want);
    assert!(!o.floor_blocks);
}

#[test]
fn partitions() {
    assert_eq!(
        parse_partitions(&WGSE).unwrap(),
        vec![(0, 10), (10, 20), (20, 30), (30, 60), (60, 100)]
    );
    let d = parse_partitions(&DEFAULT_GQ_BANDS).unwrap();
    assert_eq!(d.len(), 65);
    assert_eq!(d[0], (0, 1));
    assert_eq!(d[59], (59, 60));
    assert_eq!(d[60], (60, 70));
    assert_eq!(*d.last().unwrap(), (99, 100));
    assert_eq!(
        parse_partitions(&[10, 100]).unwrap(),
        vec![(0, 10), (10, 100)]
    );
    for bad in [&[][..], &[0], &[20, 10], &[10, 10], &[101], &[-1]] {
        match parse_partitions(bad) {
            Err(HcError::BadArgument { name, .. }) => assert_eq!(name, "GQBands"),
            other => panic!("{bad:?}: {other:?}"),
        }
    }
}

// ---------------------------------------------------------------- the median

#[test]
fn commons_median_legacy() {
    assert!(commons_median(&[]).is_nan());
    assert_eq!(commons_median(&[7.0]), 7.0);
    assert_eq!(commons_median(&[10.0, 11.0]), 10.5);
    assert_eq!(commons_median(&[3.0, 4.0, 5.0, 6.0]), 4.5);
    assert_eq!(commons_median(&[1.0, 2.0, 9.0]), 2.0);
    assert_eq!(commons_median(&[0.0, 0.0, 9.0]), 0.0);
    assert_eq!(commons_median(&[1.0, 2.0, 3.0, 4.0, 5.0, 100.0]), 3.5);
}

// ---------------------------------------------------------------- the combiner, against GATK

const CONTIGS: [&str; 2] = ["chr1", "chr2"];

fn contig_index(name: &str) -> usize {
    CONTIGS.iter().position(|c| *c == name).unwrap()
}

fn ints(s: &str) -> Vec<i32> {
    s.split(',').map(|x| x.parse().unwrap()).collect()
}

fn site(contig: &str, pos: i32, base: &str, ploidy: &str, pl: &str, gq: &str, dp: i32) -> RefSite {
    RefSite {
        contig: contig_index(contig),
        pos,
        ref_base: base.as_bytes()[0],
        ploidy: ploidy.parse().unwrap(),
        pl: PlVec::from_slice(&ints(pl)).unwrap(),
        gq: gq.parse().unwrap(),
        dp,
    }
}

/// A VCF line as htsjdk's `VCFCodec` decodes it for the combiner: INFO values are kept as text
/// (END as an integer, which also sets the stop); FORMAT GT, AD, DP, GQ, MIN_DP, PL.
fn parse_vcf(f: &[&str]) -> VariantContext {
    let contig = contig_index(f[0]);
    let start: i32 = f[1].parse().unwrap();
    assert_eq!(f[2], ".");
    let mut alleles = vec![Allele::create(f[3].as_bytes(), true).unwrap()];
    for a in f[4].split(',') {
        alleles.push(Allele::create(a.as_bytes(), false).unwrap());
    }
    let ref_len = f[3].len() as i32;
    let mut vc = VariantContext::new(contig, start, start + ref_len - 1, alleles).unwrap();
    if f[5] != "." {
        vc.qual = Some(f[5].parse().unwrap());
    }
    assert_eq!(f[6], ".");
    if f[7] != "." {
        for kv in f[7].split(';') {
            match kv.split_once('=') {
                Some(("END", v)) => {
                    vc.end = v.parse().unwrap();
                    vc.info.insert("END".into(), InfoValue::Int(vc.end));
                }
                Some((k, v)) => {
                    vc.info.insert(k.into(), InfoValue::Str(v.into()));
                }
                None => {
                    vc.info.insert(kv.into(), InfoValue::Flag);
                }
            }
        }
    }
    let mut g = Genotype::default();
    for (k, v) in f[8].split(':').zip(f[9].split(':')) {
        match k {
            "GT" => {
                g.alleles = v
                    .split('/')
                    .map(|a| (a != ".").then(|| a.parse().unwrap()))
                    .collect()
            }
            "AD" => g.ad = Some(ints(v)),
            "DP" => g.dp = Some(v.parse().unwrap()),
            "GQ" => g.gq = Some(v.parse().unwrap()),
            "MIN_DP" => g.min_dp = Some(v.parse().unwrap()),
            "PL" => g.pl = Some(ints(v)),
            _ => panic!("FORMAT key {k}"),
        }
    }
    vc.genotype = Some(g);
    vc
}

struct Case {
    name: String,
    bands: Vec<i32>,
    floor: bool,
    items: Vec<String>,
}

fn cases() -> Vec<Case> {
    let text = fs::read_to_string(repo("tests/fixtures/hc/gvcf_combiner_cases.txt")).unwrap();
    let mut out = Vec::new();
    let mut cur: Option<Case> = None;
    for line in text.lines().chain(std::iter::once("")) {
        if line.starts_with('#') {
            continue;
        }
        if line.trim().is_empty() {
            out.extend(cur.take());
        } else if let Some(name) = line.strip_prefix("case ") {
            cur = Some(Case {
                name: name.trim().into(),
                bands: Vec::new(),
                floor: false,
                items: Vec::new(),
            });
        } else {
            let c = cur.as_mut().unwrap();
            if let Some(b) = line.strip_prefix("bands ") {
                c.bands = match b.trim() {
                    "default" => DEFAULT_GQ_BANDS.to_vec(),
                    "-" => Vec::new(),
                    b => ints(b),
                };
            } else if let Some(f) = line.strip_prefix("floor ") {
                c.floor = f.trim() == "true";
            } else {
                c.items.push(line.into());
            }
        }
    }
    out
}

/// GATK's text for the case: partitions, records, and an `#error` line.
fn run_case(c: &Case) -> String {
    let mut out = String::new();
    let parts = match parse_partitions(&c.bands) {
        Ok(p) => p,
        Err(e) => return format!("#error {e}\n"),
    };
    for (lo, hi) in &parts {
        out.push_str(&format!("#partition {lo} {hi}\n"));
    }
    let mut comb = GvcfBlockCombiner::new(parts, c.floor);
    let mut recs: Vec<VariantContext> = Vec::new();
    let write = |recs: &mut Vec<VariantContext>, out: &mut String| {
        for vc in recs.drain(..) {
            out.push_str(&encode_record(&vc, CONTIGS[vc.contig]).unwrap());
            out.push('\n');
        }
    };
    let mut result: Result<(), HcError> = Ok(());
    'items: for item in &c.items {
        let f: Vec<&str> = item.split_whitespace().collect();
        match f[0] {
            "site" => {
                let s = site(
                    f[1],
                    f[2].parse().unwrap(),
                    f[3],
                    f[4],
                    f[5],
                    f[6],
                    f[7].parse().unwrap(),
                );
                result = comb.submit(GvcfItem::Site(s), &mut recs);
            }
            "run" => {
                let start: i32 = f[2].parse().unwrap();
                let count: i64 = f[3].parse().unwrap();
                let mul: i64 = f[8].parse().unwrap();
                let modulus: i64 = f[9].parse().unwrap();
                for i in 0..count {
                    let dp = ((i * mul) % modulus) as i32;
                    let s = site(f[1], start + i as i32, f[4], f[5], f[6], f[7], dp);
                    result = comb.submit(GvcfItem::Site(s), &mut recs);
                    if result.is_err() {
                        break 'items;
                    }
                    if recs.len() > 64 {
                        write(&mut recs, &mut out);
                    }
                }
            }
            "vcf" => {
                result = comb.submit(GvcfItem::Record(Box::new(parse_vcf(&f[1..]))), &mut recs);
            }
            k => panic!("item kind {k}"),
        }
        if result.is_err() {
            break;
        }
    }
    if result.is_ok() {
        comb.finish(&mut recs);
    }
    write(&mut recs, &mut out);
    if let Err(e) = result {
        out.push_str(&format!("#error {e}\n"));
    }
    out
}

#[test]
fn combiner_matches_gatk_on_every_case() {
    let cases = cases();
    assert!(cases.len() >= 26, "{}", cases.len());
    let mut failed = Vec::new();
    for c in &cases {
        let golden = repo(&format!("tests/golden/hc/gvcf/combiner/{}.vcf", c.name));
        let want =
            fs::read_to_string(&golden).unwrap_or_else(|e| panic!("{}: {e}", golden.display()));
        let got = run_case(c);
        if got != want {
            eprintln!("== {}\n-- GATK\n{want}-- rgatk\n{got}", c.name);
            failed.push(c.name.clone());
        }
    }
    assert!(failed.is_empty(), "cases differ from GATK: {failed:?}");
}

/// Every band error case is in the fixture file with GATK's message.
#[test]
fn band_error_messages_match_gatk() {
    let mut n = 0;
    for c in cases().iter().filter(|c| c.name.starts_with("bands_")) {
        let want = fs::read_to_string(repo(&format!(
            "tests/golden/hc/gvcf/combiner/{}.vcf",
            c.name
        )))
        .unwrap();
        if let Some(msg) = want.strip_prefix("#error ") {
            let e = parse_partitions(&c.bands).unwrap_err();
            assert_eq!(format!("{e}\n"), msg, "{}", c.name);
            n += 1;
        }
    }
    assert_eq!(n, 6);
}

// ---------------------------------------------------------------- the header

fn golden_header(name: &str) -> String {
    fs::read_to_string(repo(&format!("tests/golden/hc/gvcf/{name}"))).unwrap()
}

fn dict_of(text: &str) -> Vec<(String, u64)> {
    text.lines()
        .filter_map(|l| l.strip_prefix("##contig=<ID="))
        .map(|l| {
            let (id, rest) = l.split_once(",length=").unwrap();
            (id.to_owned(), rest.trim_end_matches('>').parse().unwrap())
        })
        .collect()
}

const CMD: &str = "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"HaplotypeCaller --x\",Version=\"4.6.2.0\",Date=\"D\">";

#[test]
fn gvcf_header_matches_gatk() {
    for ploidy in [1usize, 2] {
        for (tag, bands) in [
            ("default", DEFAULT_GQ_BANDS.to_vec()),
            ("wgse", WGSE.to_vec()),
        ] {
            let name = format!("header.p{ploidy}.{tag}.txt");
            let want = golden_header(&name);
            let dict = dict_of(&want);
            let parts = parse_partitions(&bands).unwrap();
            let h = VcfHeader::haplotype_caller_gvcf(&dict, "sample1", "", ploidy, &parts);
            assert_eq!(h.text(), want, "{name}");
            // With a command line: after the last FORMAT line, before the first GVCFBlock line.
            let h = VcfHeader::haplotype_caller_gvcf(&dict, "sample1", CMD, ploidy, &parts);
            let text = h.text();
            let lines: Vec<&str> = text.lines().collect();
            let pos = lines.iter().position(|l| *l == CMD).unwrap();
            assert!(lines[pos - 1].starts_with("##FORMAT="), "{name}");
            assert!(lines[pos + 1].starts_with("##GVCFBlock"), "{name}");
            let without: String = lines
                .iter()
                .filter(|l| **l != CMD)
                .map(|l| format!("{l}\n"))
                .collect();
            assert_eq!(without, want, "{name}");
        }
    }
}

// ---------------------------------------------------------------- writing and indexing blocks

fn block_site(pos: i32) -> GvcfItem {
    GvcfItem::Site(RefSite {
        contig: 0,
        pos,
        ref_base: b'A',
        ploidy: 2,
        pl: PlVec::from_slice(&[0, 40, 400]).unwrap(),
        gq: 40,
        dp: 10,
    })
}

#[test]
fn block_records_carry_end_and_are_indexed_by_it() {
    use noodles::core::Region;
    use noodles::vcf;
    let parts = parse_partitions(&WGSE).unwrap();
    let mut comb = GvcfBlockCombiner::new(parts, false);
    let mut recs = Vec::new();
    for pos in 1..=200_000 {
        comb.submit(block_site(pos), &mut recs).unwrap();
    }
    comb.submit(block_site(300_000), &mut recs).unwrap();
    comb.finish(&mut recs);
    assert_eq!(recs.len(), 2);
    assert_eq!((recs[0].start, recs[0].end), (1, 200_000));
    assert_eq!(recs[0].info.get("END"), Some(&InfoValue::Int(200_000)));
    assert_eq!(recs[0].info.len(), 1);

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("o.g.vcf.gz");
    let dict = vec![("chr1".to_owned(), 1_000_000u64)];
    let header =
        VcfHeader::haplotype_caller_gvcf(&dict, "S", "", 2, &parse_partitions(&WGSE).unwrap());
    let mut w = VcfWriter::create(&path, header).unwrap();
    for vc in &recs {
        w.write(vc).unwrap();
    }
    w.finish().unwrap();
    let mut reader = vcf::io::indexed_reader::Builder::default()
        .build_from_path(&path)
        .unwrap();
    let vh = reader.read_header().unwrap();
    let region: Region = "chr1:150000-150010".parse().unwrap();
    let starts: Vec<usize> = reader
        .query(&vh, &region)
        .unwrap()
        .records()
        .map(|r| usize::from(r.unwrap().variant_start().unwrap().unwrap()))
        .collect();
    assert_eq!(starts, vec![1]);
}
