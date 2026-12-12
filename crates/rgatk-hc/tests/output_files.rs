//! The output files of a run as GATK writes them: the type by the `-O` extension, the `.tbi`,
//! the `##GATKCommandLine` line, and nothing left behind (no partial output, no temporary file)
//! when the run fails, is cancelled or panics; an existing output is replaced only on success.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::sync::Mutex;

use common::vcfcases::{case, config, golden, gvcf_case, gvcf_golden, root};
use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::{call_region, FinishedCall, PendingRecord, QdValue, RegionCalls};
use rgatk_hc::run::run_with_region_stage;
use rgatk_hc::variant::{Allele, Genotype, VariantContext};
use rgatk_hc::vcf_out::{
    gatk_command_line_header, java_date_string, java_date_string_in, output_kind, OutputKind,
};
use rgatk_hc::{run_haplotype_caller, AssemblyRegion, HcError, HcRunConfig, ReadSource};

/// `snv_indel.p2` (several records) writing to `output`.
fn run_config(dir: &Path, output: &str, threads: usize) -> HcRunConfig {
    let mut c = config(&case("snv_indel.p2"), dir, threads);
    c.output = dir.join(output);
    c
}

fn names(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

fn bgzf_text(path: &Path) -> String {
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut noodles::bgzf::io::Reader::new(fs::File::open(path).unwrap()),
        &mut text,
    )
    .unwrap();
    text
}

#[test]
fn output_type_follows_the_extension_as_htsjdk_decides() {
    let kind = |n: &str| output_kind(Path::new(n)).unwrap();
    for n in [
        "a.vcf.gz",
        "a.gz",
        "a.gzip",
        "a.bgz",
        "a.bgzf",
        "d/A.VCF.GZ",
        "a.bcf.gz",
        "a.BGZ",
    ] {
        assert_eq!(kind(n), OutputKind::Bgzf, "{n}");
    }
    for n in [
        "a.vcf",
        "a.txt",
        "a",
        "a.VCF",
        "a.BCF",
        "a.gz.vcf",
        "dir.gz/a.vcf",
    ] {
        assert_eq!(kind(n), OutputKind::Vcf, "{n}");
    }
    for n in ["a.bcf", "d/a.vcf.bcf"] {
        let e = output_kind(Path::new(n)).unwrap_err();
        assert!(matches!(e, HcError::Usage(_)));
        assert_eq!(
            e.to_string(),
            "BCF output is not supported by rgatk; use .vcf or .vcf.gz"
        );
    }
}

#[test]
fn each_extension_writes_its_file_type() {
    let dir = tempfile::tempdir().unwrap();
    let plain_golden = golden("snv_indel.p2", "vcf");
    for threads in [1, 3] {
        for name in ["o.vcf", "o.out"] {
            let c = run_config(dir.path(), name, threads);
            run_haplotype_caller(&c).unwrap();
            assert_eq!(fs::read(&c.output).unwrap(), plain_golden, "{name}");
        }
        for name in ["o.vcf.gz", "o.bgz", "o.gzip", "o.bgzf", "o.GZ"] {
            let c = run_config(dir.path(), name, threads);
            run_haplotype_caller(&c).unwrap();
            let bytes = fs::read(&c.output).unwrap();
            assert_eq!(&bytes[..4], &[0x1f, 0x8b, 8, 4], "{name}: BGZF magic");
            assert_eq!(bgzf_text(&c.output).as_bytes(), plain_golden, "{name}");
            let tbi = dir.path().join(format!("{name}.tbi"));
            let mut reader = noodles::vcf::io::indexed_reader::Builder::default()
                .build_from_path(&c.output)
                .unwrap();
            let h = reader.read_header().unwrap();
            let region: noodles::core::Region = "chrA".parse().unwrap();
            assert!(reader.query(&h, &region).unwrap().records().count() > 0);
            assert!(tbi.exists(), "{name}.tbi");
        }
    }
    // no index beside a plain VCF, nothing else left in the directory
    assert!(!dir.path().join("o.vcf.idx").exists());
    assert!(!dir.path().join("o.vcf.tbi").exists());
    assert!(names(dir.path()).iter().all(|n| !n.starts_with('.')));
}

/// GVCF output (`allref.p2`): `.g.vcf` is plain text, `.g.vcf.gz` BGZF with a `.tbi` that is
/// keyed by each block's END, so a query inside a long block finds that block.
#[test]
fn gvcf_extensions_and_the_index_inside_a_block() {
    let dir = tempfile::tempdir().unwrap();
    let golden = gvcf_golden("allref.p2", "g.vcf");
    let text = String::from_utf8(golden.clone()).unwrap();
    // the long GQ-99 block on chrA, over several assembly regions
    let long = text
        .lines()
        .filter(|l| l.starts_with("chrA\t"))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let end: i32 = f[7].strip_prefix("END=").unwrap().parse().unwrap();
            (f[1].parse::<i32>().unwrap(), end)
        })
        .max_by_key(|(s, e)| if *s > 1 { e - s } else { 0 })
        .unwrap();
    assert!(long.1 - long.0 > 600, "{long:?}");
    let inside = (long.0 + long.1) / 2;
    for threads in [1, 3] {
        let mut c = config(&gvcf_case("allref.p2"), dir.path(), threads);
        c.output = dir.path().join("o.g.vcf");
        run_haplotype_caller(&c).unwrap();
        assert_eq!(fs::read(&c.output).unwrap(), golden);
        c.output = dir.path().join("o.g.vcf.gz");
        run_haplotype_caller(&c).unwrap();
        let bytes = fs::read(&c.output).unwrap();
        assert_eq!(&bytes[..4], &[0x1f, 0x8b, 8, 4], "BGZF magic");
        assert_eq!(bgzf_text(&c.output).as_bytes(), golden);
        assert!(dir.path().join("o.g.vcf.gz.tbi").exists());
        let mut reader = noodles::vcf::io::indexed_reader::Builder::default()
            .build_from_path(&c.output)
            .unwrap();
        let h = reader.read_header().unwrap();
        let region: noodles::core::Region = format!("chrA:{inside}-{inside}").parse().unwrap();
        let starts: Vec<usize> = reader
            .query(&h, &region)
            .unwrap()
            .records()
            .map(|r| usize::from(r.unwrap().variant_start().unwrap().unwrap()))
            .collect();
        assert_eq!(starts, [long.0 as usize], "query inside {long:?}");
    }
    assert_eq!(
        names(dir.path()),
        ["o.g.vcf", "o.g.vcf.gz", "o.g.vcf.gz.tbi"]
    );
}

/// GVCF settings refused before any output: malformed bands (GATK's `GQBands` error) and a
/// ploidy other than 1 or 2 (rgatk's limit).
#[test]
fn gvcf_bad_bands_and_ploidy_create_nothing() {
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 3] {
        let mut c = config(&gvcf_case("allref.p2"), dir.path(), threads);
        c.output = dir.path().join("o.g.vcf.gz");
        c.gvcf.as_mut().unwrap().bands = vec![10, 5];
        let e = run_haplotype_caller(&c).unwrap_err();
        assert_eq!(
            e.to_string(),
            "Argument GQBands has a bad value: are malformed: The list of GQ partitions is out \
             of order. Previous value is 10 but the next is 5."
        );
        c.gvcf.as_mut().unwrap().bands = vec![10, 20];
        c.ploidy = 3;
        let e = run_haplotype_caller(&c).unwrap_err();
        assert!(matches!(e, HcError::Usage(_)), "{e}");
        assert!(e.to_string().contains("--sample-ploidy 1 or 2"), "{e}");
        assert!(names(dir.path()).is_empty());
    }
}

#[test]
fn index_can_be_turned_off() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf.gz", 1);
    c.create_index = false;
    run_haplotype_caller(&c).unwrap();
    assert_eq!(names(dir.path()), ["o.vcf.gz"]);
}

#[test]
fn bcf_output_is_a_usage_error_and_creates_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let c = run_config(dir.path(), "o.bcf", 1);
    let e = run_haplotype_caller(&c).unwrap_err();
    assert!(matches!(e, HcError::Usage(_)), "{e}");
    assert!(names(dir.path()).is_empty());
}

/// The calls of every region, as a normal run makes them, for a stage that fails later.
fn real_stage(
    c: &HcRunConfig,
) -> impl Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync + '_ {
    let reference = reference::open(&c.reference).unwrap();
    let header = ReadSource::open(&c.input, None, &reference)
        .unwrap()
        .header()
        .clone();
    move |r| call_region(r, &header, c.ploidy, c.annotations)
}

/// A run that fails in the first region of the second contig, after the first contig's records
/// went through the ordered stage; returns how many records the earlier regions produced.
fn run_failing_after_records(c: &HcRunConfig) -> usize {
    let ok = real_stage(c);
    let produced = std::sync::atomic::AtomicUsize::new(0);
    let err = run_with_region_stage(c, |r| {
        if r.span.contig >= 1 {
            Err(HcError::Variant("injected".into()))
        } else {
            let calls = ok(r)?;
            produced.fetch_add(calls.records.len(), std::sync::atomic::Ordering::SeqCst);
            Ok(calls)
        }
    })
    .unwrap_err();
    assert_eq!(err.to_string(), "injected");
    produced.into_inner()
}

#[test]
fn failed_run_leaves_no_output_no_temp_and_keeps_an_existing_file() {
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 4] {
        for name in ["o.vcf", "o.vcf.gz"] {
            let c = run_config(dir.path(), name, threads);
            let before = b"existing output\n".to_vec();
            let tbi = dir.path().join(format!("{name}.tbi"));
            let tbi_before = b"existing index\n".to_vec();
            fs::write(&c.output, &before).unwrap();
            fs::write(&tbi, &tbi_before).unwrap();
            assert!(
                run_failing_after_records(&c) > 0,
                "records before the error"
            );
            assert_eq!(fs::read(&c.output).unwrap(), before, "{name} {threads}");
            assert_eq!(fs::read(&tbi).unwrap(), tbi_before, "{name} {threads}");
            assert_eq!(
                names(dir.path()),
                [name.to_string(), format!("{name}.tbi")],
                "{name} {threads}"
            );
            fs::remove_file(&c.output).unwrap();
            fs::remove_file(&tbi).unwrap();
            // without an existing file: nothing at all
            assert!(run_failing_after_records(&c) > 0);
            assert!(names(dir.path()).is_empty(), "{name} {threads}");
        }
    }
}

#[test]
fn success_with_the_index_off_leaves_a_stale_index_alone() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf.gz", 1);
    c.create_index = false;
    let tbi = dir.path().join("o.vcf.gz.tbi");
    fs::write(&tbi, b"stale").unwrap();
    run_haplotype_caller(&c).unwrap();
    assert_eq!(fs::read(&tbi).unwrap(), b"stale");
}

#[cfg(unix)]
#[test]
fn a_non_regular_output_is_written_directly() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf", 1);
    c.output = "/dev/null".into();
    run_haplotype_caller(&c).unwrap();
    assert!(names(dir.path()).is_empty());
}

/// BGZF output to a path that is not a regular file (a link to `/dev/null`, a character device)
/// at 3 threads, so through the writer pipeline: written directly, the link kept, and the `.tbi`
/// beside it the one a regular file gets.
#[cfg(unix)]
#[test]
fn a_non_regular_bgzf_output_is_written_directly() {
    let dir = tempfile::tempdir().unwrap();
    let c = run_config(dir.path(), "out.vcf.gz", 3);
    std::os::unix::fs::symlink("/dev/null", &c.output).unwrap();
    run_haplotype_caller(&c).unwrap();
    assert_eq!(names(dir.path()), ["out.vcf.gz", "out.vcf.gz.tbi"]);
    let link = fs::symlink_metadata(&c.output).unwrap();
    assert!(link.file_type().is_symlink(), "the link is written through");
    let regular = tempfile::tempdir().unwrap();
    run_haplotype_caller(&run_config(regular.path(), "out.vcf.gz", 1)).unwrap();
    assert_eq!(
        fs::read(dir.path().join("out.vcf.gz.tbi")).unwrap(),
        fs::read(regular.path().join("out.vcf.gz.tbi")).unwrap()
    );
}

/// The regions of a run of `c` in traversal order, by (contig, start): a one-thread run, writing
/// elsewhere, whose region stage records them.
fn region_order(c: &HcRunConfig) -> HashMap<(usize, i32), usize> {
    let elsewhere = tempfile::tempdir().unwrap();
    let mut one = c.clone();
    one.threads = Threads::ONE;
    one.output = elsewhere.path().join("order.vcf");
    let seen = Mutex::new(Vec::new());
    run_with_region_stage(&one, |r| {
        seen.lock().unwrap().push((r.span.contig, r.span.start));
        Ok(RegionCalls::default())
    })
    .unwrap();
    let seen = seen.into_inner().unwrap();
    seen.iter().enumerate().map(|(i, &k)| (k, i)).collect()
}

/// A finished call at the start of `r` whose genotype names allele 9 of its two alleles: htsjdk's
/// encoder refuses it.
fn call_with_a_bad_allele(r: &AssemblyRegion) -> FinishedCall {
    let start = r.span.start;
    let mut vc = VariantContext::new(
        r.span.contig,
        start,
        start,
        vec![
            Allele::create(b"A", true).unwrap(),
            Allele::create(b"C", false).unwrap(),
        ],
    )
    .unwrap();
    vc.genotype = Some(Genotype {
        alleles: vec![Some(0), Some(9)],
        ..Genotype::default()
    });
    FinishedCall {
        vc,
        deletion_sizes: Vec::new(),
        call_contig: r.span.contig,
        call_start: start,
        qd: QdValue::None,
        called_haplotypes: Vec::new(),
    }
}

/// Region 2's record cannot be encoded and region 5 fails: at 3 threads the record is encoded on
/// the writer pipeline's thread after the ordered stage has moved on, and still the run's error
/// is the encoder's, as at 1 thread; no file is left.
#[test]
fn pipeline_failure_leaves_no_files() {
    let mut errors = Vec::new();
    for threads in [1, 3] {
        let dir = tempfile::tempdir().unwrap();
        let c = run_config(dir.path(), "o.vcf.gz", threads);
        let order = region_order(&c);
        assert!(order.len() > 5, "{} regions", order.len());
        let e = run_with_region_stage(&c, |r| match order[&(r.span.contig, r.span.start)] {
            2 => Ok(RegionCalls {
                records: vec![PendingRecord::Finished(call_with_a_bad_allele(r))],
                ..Default::default()
            }),
            5 => Err(HcError::Internal("later".into())),
            _ => Ok(RegionCalls::default()),
        })
        .unwrap_err();
        assert!(names(dir.path()).is_empty(), "{threads} threads");
        errors.push(e.to_string());
    }
    assert_eq!(
        errors,
        ["Allele 9 is not an allele in the variant context"; 2]
    );
}

#[test]
fn cancelled_run_leaves_nothing() {
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 4] {
        let c = run_config(dir.path(), "o.vcf.gz", threads);
        let cancel = CancelFlag::new();
        let mut c = c;
        c.cancel = cancel.clone();
        let ok = real_stage(&c);
        let err = run_with_region_stage(&c, |r| {
            if r.span.contig >= 1 {
                cancel.cancel();
            }
            ok(r)
        })
        .unwrap_err();
        assert!(matches!(err, HcError::Interrupted), "{err}");
        assert!(names(dir.path()).is_empty(), "{threads}");
    }
}

#[test]
fn panicking_run_leaves_nothing() {
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 4] {
        let c = run_config(dir.path(), "o.vcf", threads);
        let ok = real_stage(&c);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _ = run_with_region_stage(&c, |r| {
                if r.span.contig >= 1 {
                    panic!("injected panic")
                }
                ok(r)
            });
        }));
        assert!(result.is_err());
        assert!(names(dir.path()).is_empty(), "{threads}");
    }
}

#[test]
fn success_replaces_an_existing_output() {
    let dir = tempfile::tempdir().unwrap();
    let c = run_config(dir.path(), "o.vcf", 2);
    fs::write(&c.output, b"old\n").unwrap();
    run_haplotype_caller(&c).unwrap();
    assert_eq!(fs::read(&c.output).unwrap(), golden("snv_indel.p2", "vcf"));
    assert_eq!(names(dir.path()), ["o.vcf"]);
}

#[test]
fn unwritable_directory_is_an_io_error() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf", 1);
    c.output = dir.path().join("missing").join("o.vcf");
    let e = run_haplotype_caller(&c).unwrap_err();
    assert!(matches!(e, HcError::Io { .. }), "{e}");
}

#[test]
fn two_samples_in_the_read_groups_are_refused_without_output() {
    // GATK (4.6.2.0) calls both samples; rgatk supports one and says so.
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf", 1);
    c.input = root().join("tests/golden/hc/inputs/two_samples.bam");
    let e = run_haplotype_caller(&c).unwrap_err();
    assert!(matches!(e, HcError::MultipleSamples { .. }), "{e}");
    assert!(names(dir.path()).is_empty());
}

fn header_lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("##"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn command_line_header_is_placed_and_formatted_as_gatk() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = run_config(dir.path(), "o.vcf", 1);
    c.command_line = "HaplotypeCaller -R r.fa -I \"in put.bam\" -O o.vcf".to_owned();
    run_haplotype_caller(&c).unwrap();
    let lines = header_lines(&c.output);
    let at = lines
        .iter()
        .position(|l| l.starts_with("##GATKCommandLine"))
        .unwrap();
    assert!(lines[at - 1].starts_with("##FORMAT="));
    assert!(lines[at + 1].starts_with("##INFO="));
    assert_eq!(
        lines.iter().filter(|l| l.starts_with("##FORMAT=")).count(),
        5
    );
    let line = &lines[at];
    let prefix = "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"HaplotypeCaller -R r.fa -I \
                  \\\"in put.bam\\\" -O o.vcf\",Version=\"rgatk ";
    let rest = line.strip_prefix(prefix).unwrap();
    let (version, date) = rest.split_once("\",Date=\"").unwrap();
    assert_eq!(version, env!("CARGO_PKG_VERSION"));
    let date = date.strip_suffix("\">").unwrap();
    assert_date_shape(date);
    // everything else is the golden
    let want = golden("snv_indel.p2", "vcf");
    let got: Vec<String> = fs::read_to_string(&c.output)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("##GATKCommandLine"))
        .map(str::to_owned)
        .collect();
    let want: Vec<&str> = std::str::from_utf8(&want).unwrap().lines().collect();
    assert_eq!(got, want);
}

/// `--add-output-vcf-command-line false`: GATK leaves out both of the tool's default header lines,
/// `##GATKCommandLine` and `##source` (`GATKTool.getDefaultToolVCFHeaderLines`), whatever the
/// command line; everything else is the golden.
#[test]
fn no_vcf_command_line_drops_the_source_line_too() {
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 3] {
        let mut c = run_config(dir.path(), "o.vcf", threads);
        c.command_line = "HaplotypeCaller -R r.fa".to_owned();
        c.add_output_vcf_command_line = false;
        run_haplotype_caller(&c).unwrap();
        let want: Vec<u8> = std::str::from_utf8(&golden("snv_indel.p2", "vcf"))
            .unwrap()
            .split_inclusive('\n')
            .filter(|l| !l.starts_with("##source="))
            .flat_map(|l| l.bytes())
            .collect();
        assert_eq!(fs::read(&c.output).unwrap(), want, "{threads}");
    }
}

/// `EEE MMM dd HH:mm:ss zzz yyyy`.
fn assert_date_shape(date: &str) {
    let f: Vec<&str> = date.split(' ').collect();
    assert_eq!(f.len(), 6, "{date}");
    assert!(
        ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"].contains(&f[0]),
        "{date}"
    );
    assert!(
        ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
            .contains(&f[1]),
        "{date}"
    );
    assert!(
        f[2].len() == 2 && f[2].bytes().all(|b| b.is_ascii_digit()),
        "{date}"
    );
    let t: Vec<&str> = f[3].split(':').collect();
    assert!(t.len() == 3 && t.iter().all(|p| p.len() == 2), "{date}");
    assert!(
        !f[4].is_empty()
            && f[4]
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'+' || b == b'-'),
        "{date}"
    );
    assert!(
        f[5].len() == 4 && f[5].bytes().all(|b| b.is_ascii_digit()),
        "{date}"
    );
}

#[test]
fn empty_command_line_has_no_line_and_the_date_is_java_style() {
    let dir = tempfile::tempdir().unwrap();
    let c = run_config(dir.path(), "o.vcf", 1);
    run_haplotype_caller(&c).unwrap();
    assert!(!header_lines(&c.output)
        .iter()
        .any(|l| l.starts_with("##GATKCommandLine")));
    assert_eq!(gatk_command_line_header("HaplotypeCaller", "", "x"), "");
    assert_date_shape(&java_date_string(1_796_905_696));
    let tz = |n: &str| jiff::tz::TimeZone::get(n).unwrap();
    // checked against java.util.Date.toString() on the oracle JDK (jshell, Europe/Helsinki): 14:28:16 EET, 16:46:40 EEST, 02:00:00 EET
    assert_eq!(
        java_date_string_in(1_796_905_696, tz("Europe/Helsinki")),
        "Thu Dec 10 14:28:16 EET 2026"
    );
    assert_eq!(
        java_date_string_in(1_796_905_696, tz("America/New_York")),
        "Thu Dec 10 07:28:16 EST 2026"
    );
    assert_eq!(
        java_date_string_in(1_783_000_000, tz("Europe/Helsinki")),
        "Thu Jul 02 16:46:40 EEST 2026"
    );
    assert_eq!(
        java_date_string_in(0, tz("Europe/Helsinki")),
        "Thu Jan 01 02:00:00 EET 1970"
    );
}
