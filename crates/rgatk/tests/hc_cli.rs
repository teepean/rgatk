//! `rgatk HaplotypeCaller`, and `gatk HaplotypeCaller` through a symlink (a copy on Windows),
//! against GATK 4.6.2.0: the `vcf_golden` goldens (tests/golden/hc/vcf/), the wgsextract-cli
//! argument set (tests/golden/cli/hc-wgse.vcf) and the oracle's verdict on every command line of
//! tests/fixtures/cli/hc-spellings.tsv (tests/golden/cli/hc-spellings.exit.tsv, both from
//! scripts/oracle/make-cli-spellings.sh). VCFs are compared without their `##GATKCommandLine`
//! line, which carries the run's date and arguments.
use std::collections::HashMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use md5::{Digest, Md5};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn s(p: &Path) -> String {
    p.to_str().unwrap().to_string()
}

fn reference() -> PathBuf {
    root().join("tests/fixtures/hc/ref.fa")
}

/// The reference of the GVCF fixture without calls (`gvcf_allref`).
fn gvcf_reference() -> PathBuf {
    root().join("tests/fixtures/hc/ref_asm.fa")
}

fn gvcf_golden(case: &str) -> Vec<u8> {
    std::fs::read(root().join(format!("tests/golden/hc/gvcf/{case}.g.vcf"))).unwrap()
}

fn hc_input(name: &str) -> PathBuf {
    root().join("tests/golden/hc/inputs").join(name)
}

fn cli_fixture(name: &str) -> PathBuf {
    root().join("tests/fixtures/cli/hc").join(name)
}

fn vcf_golden(case: &str) -> Vec<u8> {
    std::fs::read(root().join(format!("tests/golden/hc/vcf/{case}.vcf"))).unwrap()
}

/// The rgatk binary under `name` (`rgatk`, `gatk` or `picard`) in `dir`.
fn bin_as(dir: &Path, name: &str) -> PathBuf {
    let exe = PathBuf::from(env!("CARGO_BIN_EXE_rgatk"));
    if name == "rgatk" {
        return exe;
    }
    let link = dir.join(format!("{name}{}", std::env::consts::EXE_SUFFIX));
    if !link.exists() {
        #[cfg(unix)]
        std::os::unix::fs::symlink(&exe, &link).unwrap();
        #[cfg(not(unix))]
        std::fs::copy(&exe, &link).unwrap();
    }
    link
}

fn run_in(dir: &Path, bin: &Path, args: &[String]) -> Output {
    Command::new(bin)
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap()
}

/// `rgatk HaplotypeCaller <args>` in `dir`.
fn rgatk_hc(dir: &Path, args: &[String]) -> Output {
    let mut all = vec!["HaplotypeCaller".to_string()];
    all.extend_from_slice(args);
    run_in(dir, &bin_as(dir, "rgatk"), &all)
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn strs(v: &[&str]) -> Vec<String> {
    v.iter().map(|a| a.to_string()).collect()
}

/// A VCF's text: gunzipped for a `.gz` name.
fn vcf_text(path: &Path) -> Vec<u8> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    if path.extension().is_some_and(|e| e == "gz") {
        let mut out = Vec::new();
        noodles::bgzf::io::Reader::new(&bytes[..])
            .read_to_end(&mut out)
            .unwrap();
        out
    } else {
        bytes
    }
}

/// `vcf` without its `##GATKCommandLine` lines.
fn without_command_line(vcf: &[u8]) -> Vec<u8> {
    std::str::from_utf8(vcf)
        .unwrap()
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("##GATKCommandLine"))
        .flat_map(str::bytes)
        .collect()
}

/// The `##GATKCommandLine` lines of `vcf`.
fn command_lines(vcf: &[u8]) -> Vec<String> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("##GATKCommandLine"))
        .map(str::to_owned)
        .collect()
}

fn names_in(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// The `vcf_golden` case `synthetic.p2` (default ploidy 2) through `rgatk HaplotypeCaller` and
/// `gatk HaplotypeCaller`: GATK's VCF, plus a `##GATKCommandLine` line recording the command line.
#[test]
fn synthetic_case_equals_golden_as_rgatk_and_gatk() {
    let bins = tempfile::tempdir().unwrap();
    for name in ["rgatk", "gatk"] {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("x.vcf");
        let args = strs(&[
            "HaplotypeCaller",
            "-R",
            &s(&reference()),
            "-I",
            &s(&hc_input("synthetic.bam")),
            "-O",
            &s(&out),
        ]);
        let o = run_in(dir.path(), &bin_as(bins.path(), name), &args);
        assert_eq!(o.status.code(), Some(0), "{name}: {}", stderr(&o));
        let vcf = std::fs::read(&out).unwrap();
        assert_eq!(
            without_command_line(&vcf),
            vcf_golden("synthetic.p2"),
            "{name}"
        );
        let cl = command_lines(&vcf);
        assert_eq!(cl.len(), 1, "{name}");
        assert!(
            cl[0].contains(&format!("CommandLine=\"{}", args.join(" ")))
                || cl[0].contains(&format!(" {}\"", args[1..].join(" "))),
            "{name}: {}",
            cl[0]
        );
        // The one-line summary; a plain VCF gets no index, as in rgatk-hc.
        assert!(
            stderr(&o).contains("rgatk HaplotypeCaller: wrote"),
            "{}",
            stderr(&o)
        );
        assert_eq!(names_in(dir.path()), ["x.vcf"], "{name}");
    }
}

/// What wgsextract-cli passes (spec "What wgsextract-cli passes"): `--java-options`, a CRAM with
/// `--read-index`, `.vcf.gz` output, `--tmp-dir`, `--sample-ploidy`, two `-L` files (BED and
/// `.intervals`) and both native-PairHMM flags. GATK's VCF (tests/golden/cli/hc-wgse.vcf), a
/// `.tbi` beside it, nothing left in the temporary directory.
#[test]
fn wgsextract_argument_set_on_cram() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let tmp = dir.path().join("tmp");
    std::fs::create_dir(&tmp).unwrap();
    let out = dir.path().join("out.vcf.gz");
    let args = strs(&[
        "--java-options",
        "-Xmx4g",
        "HaplotypeCaller",
        "-R",
        &s(&reference()),
        "-I",
        &s(&hc_input("synthetic.cram")),
        "--read-index",
        &s(&hc_input("synthetic.cram.crai")),
        "-O",
        &s(&out),
        "--tmp-dir",
        &s(&tmp),
        "--sample-ploidy",
        "2",
        "-L",
        &s(&cli_fixture("wgse.bed")),
        "-L",
        &s(&cli_fixture("wgse.intervals")),
        "--native-pair-hmm-threads",
        "4",
        "--native-pair-hmm-use-double-precision",
        "true",
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "gatk"), &args);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let golden = std::fs::read(root().join("tests/golden/cli/hc-wgse.vcf")).unwrap();
    assert_eq!(without_command_line(&vcf_text(&out)), golden);
    assert_eq!(
        names_in(dir.path()),
        ["out.vcf.gz", "out.vcf.gz.tbi", "tmp"]
    );
    assert!(names_in(&tmp).is_empty());
}

/// `--arguments_file`: a file holding the arguments (Barclay's rules: `#` lines and blank lines
/// skipped, whitespace-separated tokens).
#[test]
fn arguments_file() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let args = dir.path().join("args.txt");
    std::fs::write(
        &args,
        format!(
            "# HaplotypeCaller\n-R {}\n\n-I {}   -O {}\n-AX\tQualByDepth\n",
            s(&reference()),
            s(&hc_input("synthetic.bam")),
            s(&out)
        ),
    )
    .unwrap();
    let o = rgatk_hc(dir.path(), &strs(&["--arguments_file", &s(&args)]));
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    assert_eq!(
        without_command_line(&std::fs::read(&out).unwrap()),
        vcf_golden("synthetic.noqd")
    );
}

fn base_args(out: &Path) -> Vec<String> {
    strs(&[
        "-R",
        &s(&reference()),
        "-I",
        &s(&hc_input("synthetic.bam")),
        "-O",
        &s(out),
    ])
}

/// A usage error (exit 2) whose message contains `needle`, with no output left behind.
fn assert_usage_error(extra: &[&str], needle: &str) {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let mut args = base_args(&out);
    args.extend(strs(extra));
    let o = rgatk_hc(dir.path(), &args);
    assert_eq!(o.status.code(), Some(2), "{extra:?}: {}", stderr(&o));
    let e = stderr(&o);
    assert!(
        e.starts_with("rgatk HaplotypeCaller: error: ") && e.contains(needle),
        "{extra:?}: {e}"
    );
    assert!(names_in(dir.path()).is_empty(), "{extra:?}");
}

#[test]
fn options_rgatk_does_not_reproduce_are_usage_errors() {
    assert_usage_error(
        &["--emit-ref-confidence", "BP_RESOLUTION"],
        "--emit-ref-confidence",
    );
    assert_usage_error(&["-ERC", "BP_RESOLUTION"], "BP_RESOLUTION");
    // GVCF: ploidy 1 or 2 only; --dont-genotype and --flow-mode refused (any mode).
    assert_usage_error(&["-ERC", "GVCF", "-ploidy", "3"], "--sample-ploidy 1 or 2");
    assert_usage_error(&["-ERC", "GVCF", "--dont-genotype"], "--dont-genotype");
    assert_usage_error(&["-ERC", "GVCF", "--flow-mode", "STANDARD"], "--flow-mode");
    assert_usage_error(
        &[
            "-ERC",
            "GVCF",
            "--indel-size-to-eliminate-in-ref-model",
            "5",
        ],
        "--indel-size-to-eliminate-in-ref-model",
    );
    assert_usage_error(
        &["-ERC", "GVCF", "--reference-model-deletion-quality", "20"],
        "--reference-model-deletion-quality",
    );
    // GATK's error for --floor-blocks without reference confidence mode.
    assert_usage_error(
        &["--floor-blocks"],
        "floor-blocks refers to GVCF blocks, so reference confidence mode \
         (emit-ref-confidence) must be specified.",
    );
    assert_usage_error(&["-AX", "FisherStrand"], "--annotations-to-exclude");
    assert_usage_error(&["-AX", "FisherStrand"], "FisherStrand");
    assert_usage_error(&["-AX", "QualByDepth", "-AX", "QualByDepth"], "QualByDepth");
    assert_usage_error(&["--flow-mode", "STANDARD"], "--flow-mode");
    assert_usage_error(&["-bamout", "haps.bam"], "--bam-output");
    assert_usage_error(&["--dbsnp", "dbsnp.vcf"], "--dbsnp");
    assert_usage_error(&["--alleles", "a.vcf"], "--alleles");
    assert_usage_error(&["-A", "FisherStrand"], "--annotation");
    assert_usage_error(
        &["--max-reads-per-alignment-start", "0"],
        "--max-reads-per-alignment-start",
    );
    assert_usage_error(&["-mbq", "20"], "--min-base-quality-score");
    assert_usage_error(
        &["--smith-waterman-dangling-end-match-value", "20"],
        "--smith-waterman-dangling-end-match-value",
    );
    assert_usage_error(&["-I", "second.bam"], "--input");
    assert_usage_error(
        &["--read-index", "a.bai", "--read-index", "b.bai"],
        "--read-index",
    );
    // A plugin argument whose read filter is not enabled (GATK: "only valid when ...").
    assert_usage_error(
        &["--max-clipped-bases", "1000"],
        "ExcessiveEndClippedReadFilter",
    );
    assert_usage_error(&["--sample-ploidy", "0"], "--sample-ploidy");
    assert_usage_error(&["--verbosity", "LOUD"], "--verbosity");
    assert_usage_error(&["-VS", "lenient"], "--read-validation-stringency");
    assert_usage_error(
        &["--native-pair-hmm-threads", "x"],
        "--native-pair-hmm-threads",
    );
    assert_usage_error(
        &["--seconds-between-progress-updates", "inf"],
        "--seconds-between-progress-updates",
    );
    assert_usage_error(&["--RGATK_THREADS", "0"], "RGATK_THREADS");
}

#[test]
fn unknown_option_and_bad_syntax_are_usage_errors() {
    assert_usage_error(&["--not-an-option", "1"], "--not-an-option");
    assert_usage_error(&["--sample_ploidy", "1"], "--sample_ploidy");
    assert_usage_error(&["extra"], "extra");
    assert_usage_error(&["-OVI", "yes"], "yes");
    assert_usage_error(&["--output", "y.vcf"], "--output");
    // GATK tools have no Picard NAME=value syntax.
    let dir = tempfile::tempdir().unwrap();
    let o = rgatk_hc(
        dir.path(),
        &strs(&[
            &format!("R={}", s(&reference())),
            &format!("I={}", s(&hc_input("synthetic.bam"))),
            "O=x.vcf",
        ]),
    );
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(stderr(&o).contains("R="), "{}", stderr(&o));
}

/// Values compared with the date of the `##GATKCommandLine` line blanked.
fn without_date(vcf: &[u8]) -> String {
    let text = String::from_utf8(vcf.to_vec()).unwrap();
    text.lines()
        .map(|l| match l.find(",Date=\"") {
            Some(i) if l.starts_with("##GATKCommandLine") => format!("{}>", &l[..i]),
            _ => l.to_string(),
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// `--RGATK_THREADS N` in any spelling: the same VCF bytes as one thread, and the option is not in
/// the recorded command line.
#[test]
fn thread_count_changes_nothing_in_the_output() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf.gz");
    let run = |threads: &[&str]| {
        let mut args = base_args(&out);
        args.extend(strs(threads));
        let o = rgatk_hc(dir.path(), &args);
        assert_eq!(o.status.code(), Some(0), "{threads:?}: {}", stderr(&o));
        vcf_text(&out)
    };
    let one = run(&["--RGATK_THREADS", "1"]);
    for threads in [
        &["--RGATK_THREADS", "3"][..],
        &["--RGATK_THREADS=3"],
        &["-RGATK_THREADS", "8"],
        &[],
    ] {
        let vcf = run(threads);
        assert_eq!(without_date(&vcf), without_date(&one), "{threads:?}");
        let cl = command_lines(&vcf);
        assert_eq!(cl.len(), 1);
        assert!(!cl[0].contains("RGATK_THREADS"), "{}", cl[0]);
        assert!(cl[0].contains("HaplotypeCaller -R "), "{}", cl[0]);
    }
    assert_eq!(without_command_line(&one), vcf_golden("synthetic.p2"));
}

#[test]
fn output_files_follow_the_options() {
    let dir = tempfile::tempdir().unwrap();
    let golden = vcf_golden("synthetic.p2");
    let run = |name: &str, extra: &[&str]| {
        let out = dir.path().join(name);
        let mut args = base_args(&out);
        args.extend(strs(extra));
        let o = rgatk_hc(dir.path(), &args);
        assert_eq!(o.status.code(), Some(0), "{name} {extra:?}: {}", stderr(&o));
        vcf_text(&out)
    };
    // BGZF with its index by default; -OVI false: no index.
    assert_eq!(without_command_line(&run("a.vcf.gz", &[])), golden);
    assert!(dir.path().join("a.vcf.gz.tbi").exists());
    assert_eq!(
        without_command_line(&run("b.vcf.gz", &["-OVI", "false"])),
        golden
    );
    assert!(!dir.path().join("b.vcf.gz.tbi").exists());
    // --add-output-vcf-command-line false: neither ##GATKCommandLine nor ##source, as GATK.
    let vcf = run("c.vcf", &["--add-output-vcf-command-line", "false"]);
    let want: Vec<u8> = std::str::from_utf8(&golden)
        .unwrap()
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("##source="))
        .flat_map(str::bytes)
        .collect();
    assert_eq!(vcf, want);
    // BCF is refused before anything is written.
    let out = dir.path().join("d.bcf");
    let o = rgatk_hc(dir.path(), &base_args(&out));
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(stderr(&o).contains("BCF"), "{}", stderr(&o));
    assert!(!out.exists());
}

/// No-effect options are checked and ignored; `-L` files and literals, ploidy and -AX QualByDepth
/// change the run as GATK's (the goldens of vcf_cases.tsv).
#[test]
fn implemented_and_no_effect_options() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let run = |extra: &[&str]| {
        let mut args = base_args(&out);
        args.extend(strs(extra));
        let o = rgatk_hc(dir.path(), &args);
        assert_eq!(o.status.code(), Some(0), "{extra:?}: {}", stderr(&o));
        without_command_line(&std::fs::read(&out).unwrap())
    };
    assert_eq!(
        run(&[
            "--tmp-dir",
            &s(dir.path()),
            "--verbosity",
            "ERROR",
            "--QUIET",
            "-jdk-deflater",
            "--use-jdk-inflater",
            "true",
            "-VS",
            "STRICT",
            "--seconds-between-progress-updates",
            "0.5",
            "--native-pair-hmm-threads",
            "16",
            "--native-pair-hmm-use-double-precision",
            // Defaults of options rgatk otherwise refuses.
            "-ERC",
            "NONE",
            "--max-reads-per-alignment-start",
            "50",
            "--minimum-mapping-quality",
            "20",
            "--indel-heterozygosity",
            "1.25E-4",
        ]),
        vcf_golden("synthetic.p2")
    );
    assert_eq!(run(&["-ploidy", "1"]), vcf_golden("synthetic.p1"));
    assert_eq!(
        run(&["--annotations-to-exclude", "QualByDepth"]),
        vcf_golden("synthetic.noqd")
    );
    assert_eq!(
        run(&["-AX", "QualByDepth", "-AX", "null"]),
        vcf_golden("synthetic.p2")
    );
}

/// A missing `--tmp-dir` fails as in GATK (it must exist with read/write access).
#[test]
fn tmp_dir_must_exist() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let mut args = base_args(&out);
    args.extend(strs(&["--tmp-dir", &s(&dir.path().join("missing"))]));
    let o = rgatk_hc(dir.path(), &args);
    assert_ne!(o.status.code(), Some(0));
    assert!(stderr(&o).contains("--tmp-dir"), "{}", stderr(&o));
    assert!(names_in(dir.path()).is_empty());
}

/// Runtime errors exit 1 with `rgatk HaplotypeCaller: error:` and leave no output.
#[test]
fn runtime_errors_exit_one_without_output() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let o = rgatk_hc(
        dir.path(),
        &strs(&[
            "-R",
            &s(&reference()),
            "-I",
            &s(&dir.path().join("missing.bam")),
            "-O",
            &s(&out),
        ]),
    );
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).starts_with("rgatk HaplotypeCaller: error: "),
        "{}",
        stderr(&o)
    );
    assert!(names_in(dir.path()).is_empty());
    // An interval outside the reference.
    let mut args = base_args(&out);
    args.extend(strs(&["-L", "chr9"]));
    let o = rgatk_hc(dir.path(), &args);
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(stderr(&o).contains("chr9"), "{}", stderr(&o));
    assert!(names_in(dir.path()).is_empty());
}

/// A CRAM of a version htsjdk does not read (2.0) fails as GATK fails (`CramIO.java:131-132`;
/// GATK exits 3, rgatk 1), before any index is looked for, and leaves no output.
#[test]
fn cram_2_0_is_refused_like_gatk() {
    let inputs = tempfile::tempdir().unwrap();
    let input = inputs.path().join("v20.cram");
    let mut bytes = b"CRAM\x02\x00".to_vec();
    bytes.extend_from_slice(&[0u8; 20]);
    std::fs::write(&input, bytes).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.vcf");
    let o = rgatk_hc(
        dir.path(),
        &strs(&["-R", &s(&reference()), "-I", &s(&input), "-O", &s(&out)]),
    );
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("CRAM version 2.0 is not supported"),
        "{}",
        stderr(&o)
    );
    assert!(!out.exists());
    assert!(names_in(dir.path()).is_empty());
}

#[test]
fn help_and_version() {
    let bins = tempfile::tempdir().unwrap();
    for name in ["rgatk", "gatk"] {
        let bin = bin_as(bins.path(), name);
        for args in [
            &["HaplotypeCaller", "--help"][..],
            &["HaplotypeCaller", "-h"],
            &["HaplotypeCaller", "-R", "x.fa", "--help", "true"],
            &["HaplotypeCaller", "--version"],
        ] {
            let o = run_in(bins.path(), &bin, &strs(args));
            assert_eq!(o.status.code(), Some(0), "{name} {args:?}: {}", stderr(&o));
            let out = String::from_utf8_lossy(&o.stdout);
            if args.contains(&"--version") {
                assert!(out.contains(env!("CARGO_PKG_VERSION")), "{out}");
            } else {
                for opt in [
                    "--sample-ploidy",
                    "--intervals",
                    "--read-index",
                    "RGATK_THREADS",
                ] {
                    assert!(out.contains(opt), "{name} {args:?}: {opt} in {out}");
                }
            }
        }
        // The top-level help names both tools.
        let o = run_in(bins.path(), &bin, &strs(&["--help"]));
        let out = String::from_utf8_lossy(&o.stdout);
        assert!(
            out.contains("HaplotypeCaller") && out.contains("MarkDuplicates"),
            "{out}"
        );
    }
}

/// Picard has no HaplotypeCaller.
#[test]
fn picard_has_no_haplotype_caller() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let args = strs(&[
        "HaplotypeCaller",
        "-R",
        "ref.fa",
        "-I",
        "in.bam",
        "-O",
        "out.vcf",
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "picard"), &args);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("picard HaplotypeCaller"),
        "{}",
        stderr(&o)
    );
}

struct Spelling {
    name: String,
    expect: String,
    tokens: Vec<String>,
}

fn spellings() -> Vec<Spelling> {
    let text = std::fs::read_to_string(root().join("tests/fixtures/cli/hc-spellings.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t').map(str::to_owned);
            Spelling {
                name: f.next().unwrap(),
                expect: f.next().unwrap(),
                tokens: f.collect(),
            }
        })
        .collect()
}

/// case → (oracle exit status, md5 of its VCF without `##GATKCommandLine`, if any).
fn oracle_verdicts() -> HashMap<String, (i32, Option<String>)> {
    let text =
        std::fs::read_to_string(root().join("tests/golden/cli/hc-spellings.exit.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let md5 = (f[2] != "-").then(|| f[2].to_string());
            (f[0].to_string(), (f[1].parse().unwrap(), md5))
        })
        .collect()
}

/// Expands make-cli-spellings.sh's HaplotypeCaller placeholders for a case run in `dir`.
fn expand(t: &str, dir: &Path) -> String {
    let d = s(dir);
    t.replace("{REF}", &s(&reference()))
        .replace("{BAM}", &s(&hc_input("synthetic.bam")))
        .replace("{CRAM}", &s(&hc_input("synthetic.cram")))
        .replace("{CRAI}", &s(&hc_input("synthetic.cram.crai")))
        .replace("{OUTGZ}", &format!("{d}/out.vcf.gz"))
        .replace("{OUTGGZ}", &format!("{d}/out.g.vcf.gz"))
        .replace("{OUTG}", &format!("{d}/out.g.vcf"))
        .replace("{OUT}", &format!("{d}/out.vcf"))
        .replace("{GVCF_REF}", &s(&gvcf_reference()))
        .replace("{GVCF_BAM}", &s(&hc_input("gvcf_allref.bam")))
        .replace("{GVCF_CRAM}", &s(&hc_input("gvcf_allref.cram")))
        .replace("{GVCF_CRAI}", &s(&hc_input("gvcf_allref.cram.crai")))
        .replace(
            "{GVCF_BED}",
            &s(&root().join("tests/fixtures/hc/gvcf_allref.bed")),
        )
        .replace(
            "{FLOW_REF}",
            &s(&root().join("tests/fixtures/hc/flow/ref_flow.fa")),
        )
        .replace("{FLOW_BAM}", &s(&hc_input("flow_basic.bam")))
        .replace("{TMP}", &format!("{d}/tmp"))
        .replace("{BED}", &s(&cli_fixture("wgse.bed")))
        .replace("{INTERVALS}", &s(&cli_fixture("wgse.intervals")))
        .replace("{ILIST}", &s(&cli_fixture("wgse.interval_list")))
        .replace("{LIST}", &s(&cli_fixture("wgse.list")))
        .replace("{IN_LIST}", &format!("{d}/in.list"))
        .replace("{ARGS_FILE}", &format!("{d}/args1.txt"))
        .replace("{DIR}", &d)
}

/// md5 of the VCF a case wrote (out.vcf, out.g.vcf or their `.gz`), without
/// `##GATKCommandLine`.
fn case_md5(dir: &Path) -> Option<String> {
    let path = ["out.vcf.gz", "out.g.vcf.gz", "out.vcf", "out.g.vcf"]
        .iter()
        .map(|n| dir.join(n))
        .find(|p| p.exists())?;
    let digest = Md5::digest(without_command_line(&vcf_text(&path)));
    Some(digest.iter().map(|b| format!("{b:02x}")).collect())
}

/// Every command line of hc-spellings.tsv run as `gatk HaplotypeCaller …`, against the oracle's
/// verdict: `ok` cases give GATK's VCF, `usage` cases exit 2, `fail` cases fail as GATK's do,
/// leaving no output, and `ext:<case>` cases (rgatk extensions GATK refuses) give GATK's VCF of
/// `<case>`.
#[test]
fn spellings_match_gatk() {
    let verdicts = oracle_verdicts();
    let cases = spellings();
    assert!(cases.len() >= 75, "{} cases", cases.len());
    let bins = tempfile::tempdir().unwrap();
    let gatk = bin_as(bins.path(), "gatk");
    let mut failures = Vec::new();
    for c in &cases {
        let (oracle_exit, oracle_md5) = verdicts.get(&c.name).cloned().unwrap_or_else(|| {
            panic!("{}: no oracle verdict; rerun make-cli-spellings.sh", c.name)
        });
        let dir = tempfile::tempdir().unwrap();
        std::fs::create_dir(dir.path().join("tmp")).unwrap();
        std::fs::write(
            dir.path().join("in.list"),
            format!("{}\n", s(&hc_input("synthetic.bam"))),
        )
        .unwrap();
        let t = root().join(format!("tests/fixtures/cli/argfiles/hc/{}.txt", c.name));
        if t.exists() {
            let text = std::fs::read_to_string(t).unwrap();
            let text = format!("{}\n", expand(text.trim_end_matches('\n'), dir.path()));
            std::fs::write(dir.path().join("args1.txt"), text).unwrap();
        }
        let mut args = vec!["HaplotypeCaller".to_string()];
        args.extend(c.tokens.iter().map(|t| expand(t, dir.path())));
        let o = run_in(dir.path(), &gatk, &args);
        let code = o.status.code();
        let problem = match c.expect.as_str() {
            "ok" if oracle_exit != 0 => Some(format!("oracle exited {oracle_exit}")),
            "ok" if code != Some(0) => Some(format!("rgatk exited {code:?}: {}", stderr(&o))),
            "ok" => (case_md5(dir.path()) != oracle_md5)
                .then(|| "VCF differs from the oracle's".to_string()),
            "usage" => (code != Some(2))
                .then(|| format!("rgatk must exit 2, exited {code:?}: {}", stderr(&o))),
            "fail" if oracle_exit == 0 => Some("the oracle ran it".to_string()),
            "fail" if code == Some(0) => Some("rgatk succeeded".to_string()),
            "fail" => {
                (case_md5(dir.path()).is_some()).then(|| "a failed run left an output".to_string())
            }
            ext => {
                let base = ext.strip_prefix("ext:").expect("expect column");
                if oracle_exit == 0 {
                    Some("an rgatk extension the oracle accepts".to_string())
                } else if code != Some(0) {
                    Some(format!("rgatk exited {code:?}: {}", stderr(&o)))
                } else {
                    (case_md5(dir.path()) != verdicts[base].1)
                        .then(|| format!("VCF differs from the oracle's for {base}"))
                }
            }
        };
        if let Some(p) = problem {
            failures.push(format!("{} ({}): {p}", c.name, c.expect));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {} HaplotypeCaller spellings differ from the oracle:\n{}",
        failures.len(),
        cases.len(),
        failures.join("\n")
    );
}

/// Writes `dir/ref.fa` (+ `.fai`): one contig `chr1` of `len` pseudo-random bases.
#[cfg(unix)]
fn write_random_reference(dir: &Path, len: usize) -> Vec<u8> {
    let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
    let bases: Vec<u8> = (0..len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect();
    let mut fa = b">chr1\n".to_vec();
    for line in bases.chunks(60) {
        fa.extend_from_slice(line);
        fa.push(b'\n');
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), format!("chr1\t{len}\t6\t60\t61\n")).unwrap();
    // GATK, and rgatk HaplotypeCaller, need the reference's .dict.
    std::fs::write(
        dir.join("ref.dict"),
        format!("@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:chr1\tLN:{len}\n"),
    )
    .unwrap();
    bases
}

/// Writes `dir/in.bam` (+ `.bai`): 100 bp reads of sample `s` starting every 5 bases of `bases`
/// (20x), half of them with a SNP every 300 bases, so that every 300 bases is an active region.
#[cfg(unix)]
fn write_snp_bam(dir: &Path, bases: &[u8]) {
    use noodles::{bam, bgzf, sam};
    use std::io::Write as _;
    const LEN: usize = 100;
    let header: sam::Header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n@RG\tID:rg\tSM:s\n",
        bases.len()
    )
    .parse()
    .unwrap();
    let path = dir.join("in.bam");
    let inner = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::FAST)
        .build_from_writer(std::fs::File::create(&path).unwrap());
    let mut w = bam::io::Writer::from(inner);
    w.write_header(&header).unwrap();
    let code = |b: u8| match b {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 4,
        _ => 8,
    };
    let mut rec = Vec::new();
    for (i, start) in (0..bases.len() - LEN).step_by(5).enumerate() {
        let mut seq = bases[start..start + LEN].to_vec();
        if i % 2 == 1 {
            for (k, b) in seq.iter_mut().enumerate() {
                if (start + k) % 300 == 150 {
                    *b = if *b == b'A' { b'C' } else { b'A' };
                }
            }
        }
        let name = format!("r{i}");
        let flag: u16 = if i % 2 == 0 { 0 } else { 16 };
        rec.clear();
        rec.extend_from_slice(&0i32.to_le_bytes()); // ref id
        rec.extend_from_slice(&(start as i32).to_le_bytes()); // pos
        rec.push(name.len() as u8 + 1);
        rec.push(60); // mapq
        let bin = 4681 + (start >> 14) as u16; // reg2bin for a 100 bp read inside a 16 kb bin
        let bin = if start >> 14 == (start + LEN - 1) >> 14 {
            bin
        } else {
            585 + (start >> 17) as u16
        };
        rec.extend_from_slice(&bin.to_le_bytes());
        rec.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        rec.extend_from_slice(&flag.to_le_bytes());
        rec.extend_from_slice(&(LEN as u32).to_le_bytes()); // l_seq
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&0i32.to_le_bytes());
        rec.extend_from_slice(name.as_bytes());
        rec.push(0);
        rec.extend_from_slice(&((LEN as u32) << 4).to_le_bytes()); // 100M
        for pair in seq.chunks(2) {
            rec.push(code(pair[0]) << 4 | code(pair[1]));
        }
        rec.extend(std::iter::repeat_n(30u8, LEN));
        rec.extend_from_slice(b"RGZrg\0");
        let inner = w.get_mut();
        inner.write_all(&(rec.len() as u32).to_le_bytes()).unwrap();
        inner.write_all(&rec).unwrap();
    }
    w.into_inner().finish().unwrap();
    match bam::fs::index(&path).unwrap() {
        bam::Index::Bai(index) => bam::bai::fs::write(dir.join("in.bam.bai"), &index).unwrap(),
        bam::Index::Csi(_) => unreachable!("a short contig gets a BAI"),
    }
}

/// SIGTERM during a run: rgatk stops, removes its hidden temporary output, writes no output and
/// exits 130 (as `rgatk MarkDuplicates`).
#[cfg(unix)]
#[test]
fn sigterm_removes_the_temporary_output() {
    use std::process::Stdio;
    use std::time::{Duration, Instant};
    let dir = tempfile::tempdir().unwrap();
    // Several Mb of reference and reads: the run lasts many seconds, so it cannot finish before
    // the signal arrives.
    let bases = write_random_reference(dir.path(), 4_000_000);
    write_snp_bam(dir.path(), &bases);
    let inputs = names_in(dir.path());
    let out = dir.path().join("out.vcf");
    let mut child = Command::new(env!("CARGO_BIN_EXE_rgatk"))
        .args(strs(&[
            "HaplotypeCaller",
            "-R",
            &s(&dir.path().join("ref.fa")),
            "-I",
            &s(&dir.path().join("in.bam")),
            "-O",
            &s(&out),
            "--RGATK_THREADS",
            "2",
        ]))
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // Wait for the temporary output, so the run is under way with a file to clean up.
    let temporary = |d: &Path| -> Vec<String> {
        names_in(d)
            .into_iter()
            .filter(|n| n.starts_with(".out.vcf.") && n.ends_with(".tmp"))
            .collect()
    };
    let deadline = Instant::now() + Duration::from_secs(120);
    while temporary(dir.path()).is_empty() {
        assert!(
            child.try_wait().unwrap().is_none(),
            "rgatk finished before its temporary output appeared"
        );
        assert!(Instant::now() < deadline, "no temporary output appeared");
        std::thread::sleep(Duration::from_millis(2));
    }
    std::thread::sleep(Duration::from_millis(200));
    assert!(
        child.try_wait().unwrap().is_none(),
        "rgatk finished too soon"
    );
    let killed = Command::new("kill")
        .args(["-TERM", &child.id().to_string()])
        .status()
        .unwrap();
    assert!(killed.success());
    let o = child.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(130), "stderr: {}", stderr(&o));
    assert!(stderr(&o).contains("interrupted"), "{}", stderr(&o));
    assert_eq!(names_in(dir.path()), inputs);
}

fn gvcf_args(out: &Path) -> Vec<String> {
    strs(&[
        "-R",
        &s(&gvcf_reference()),
        "-I",
        &s(&hc_input("gvcf_allref.bam")),
        "-O",
        &s(out),
    ])
}

/// `-ERC GVCF` with wgsextract-cli's bands through `rgatk HaplotypeCaller` and `gatk
/// HaplotypeCaller`, every spelling of the GVCF options: GATK's GVCF (the `allref.wgse.p2`
/// golden of gvcf_cases.tsv), BGZF with a `.tbi` for `.g.vcf.gz`, and a `##GATKCommandLine` line
/// (between the FORMAT and GVCFBlock lines, as GATK places it) recording the command line as
/// given, one `-GQB` per band value.
#[test]
fn gvcf_with_wgsextract_bands_equals_golden() {
    let bins = tempfile::tempdir().unwrap();
    let golden = gvcf_golden("allref.wgse.p2");
    for (name, extra) in [
        (
            "rgatk",
            &[
                "-ERC", "GVCF", "-GQB", "10", "-GQB", "20", "-GQB", "30", "-GQB", "60",
            ][..],
        ),
        (
            "gatk",
            &[
                "--emit-ref-confidence",
                "GVCF",
                "--gvcf-gq-bands",
                "10",
                "--gvcf-gq-bands",
                "20",
                "--gvcf-gq-bands",
                "30",
                "--gvcf-gq-bands",
                "60",
                "--floor-blocks",
                "false",
            ],
        ),
    ] {
        for file in ["x.g.vcf", "x.g.vcf.gz"] {
            let dir = tempfile::tempdir().unwrap();
            let out = dir.path().join(file);
            let mut args = vec!["HaplotypeCaller".to_string()];
            args.extend(gvcf_args(&out));
            args.extend(strs(extra));
            let o = run_in(dir.path(), &bin_as(bins.path(), name), &args);
            assert_eq!(o.status.code(), Some(0), "{name}: {}", stderr(&o));
            let text = vcf_text(&out);
            assert_eq!(without_command_line(&text), golden, "{name} {file}");
            let cl = command_lines(&text);
            assert_eq!(cl.len(), 1);
            assert!(
                cl[0].contains(&format!(" {}\"", extra.join(" "))),
                "{}",
                cl[0]
            );
            let header: Vec<&str> = std::str::from_utf8(&text)
                .unwrap()
                .lines()
                .take_while(|l| l.starts_with("##"))
                .collect();
            let at = header
                .iter()
                .position(|l| l.starts_with("##GATKCommandLine"))
                .unwrap();
            assert!(header[at - 1].starts_with("##FORMAT"), "{}", header[at - 1]);
            assert!(
                header[at + 1].starts_with("##GVCFBlock"),
                "{}",
                header[at + 1]
            );
            let mut want = vec![file.to_string()];
            if file.ends_with(".gz") {
                want.push(format!("{file}.tbi"));
            }
            assert_eq!(names_in(dir.path()), want, "{name} {file}");
        }
    }
}

/// Malformed bands fail as in GATK (exit 1, `Argument GQBands has a bad value: are
/// malformed: ...`) before any output is created.
#[test]
fn gvcf_band_errors_leave_no_output() {
    for (bands, message) in [
        (
            &["-GQB", "0"][..],
            "Argument GQBands has a bad value: are malformed: The value 0 appears more than \
             once in the list of GQ partitions.",
        ),
        (
            &["-GQB", "30", "-GQB", "20"],
            "Argument GQBands has a bad value: are malformed: The list of GQ partitions is out \
             of order. Previous value is 30 but the next is 20.",
        ),
        // Barclay empties the list at `null`: given only as null, it is empty, not the default.
        (
            &["-GQB", "null"],
            "Argument GQBands has a bad value: are malformed: The collection is empty: \
             collection must not be null or empty.",
        ),
        (
            &["-GQB", "10", "-GQB", "null"],
            "Argument GQBands has a bad value: are malformed: The collection is empty: \
             collection must not be null or empty.",
        ),
        (
            &["-GQB", "101"],
            "Argument GQBands has a bad value: are malformed: The value 101 in the list of GQ \
             partitions is greater than VCFConstants.MAX_GENOTYPE_QUAL + 1 = 100.",
        ),
    ] {
        for file in ["x.g.vcf", "x.g.vcf.gz"] {
            let dir = tempfile::tempdir().unwrap();
            let mut args = gvcf_args(&dir.path().join(file));
            args.extend(strs(&["-ERC", "GVCF"]));
            args.extend(strs(bands));
            let o = rgatk_hc(dir.path(), &args);
            assert_eq!(o.status.code(), Some(1), "{bands:?}: {}", stderr(&o));
            assert_eq!(
                stderr(&o),
                format!("rgatk HaplotypeCaller: error: {message}\n"),
                "{bands:?}"
            );
            assert!(names_in(dir.path()).is_empty(), "{bands:?}");
        }
    }
    // Bands are not checked without -ERC GVCF, as in GATK: the VCF is unchanged.
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let mut args = base_args(&out);
    args.extend(strs(&["-GQB", "0", "-GQB", "200"]));
    let o = rgatk_hc(dir.path(), &args);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    assert_eq!(
        without_command_line(&std::fs::read(&out).unwrap()),
        vcf_golden("synthetic.p2")
    );
}

/// A GVCF run reaching a region whose events carry a `*` allele (`spandel`; the ordered stage
/// finishes such regions against the run-wide upstream-deletion queue) writes GATK's GVCF (the
/// `spandel.p2` golden), plain and BGZF, at one thread and at several.
#[test]
fn gvcf_run_with_span_deletion_equals_golden() {
    let golden = gvcf_golden("spandel.p2");
    for threads in ["1", "4"] {
        for file in ["x.g.vcf", "x.g.vcf.gz"] {
            let dir = tempfile::tempdir().unwrap();
            let out = dir.path().join(file);
            let args = strs(&[
                "-R",
                &s(&gvcf_reference()),
                "-I",
                &s(&hc_input("spandel.bam")),
                "-O",
                &s(&out),
                "-ERC",
                "GVCF",
                "--RGATK_THREADS",
                threads,
            ]);
            let o = rgatk_hc(dir.path(), &args);
            assert_eq!(o.status.code(), Some(0), "{file} {threads}: {}", stderr(&o));
            assert!(
                without_command_line(&vcf_text(&out)) == golden,
                "{file} {threads}"
            );
            let mut want = vec![file.to_string()];
            if file.ends_with(".gz") {
                want.push(format!("{file}.tbi"));
            }
            assert_eq!(names_in(dir.path()), want, "{file} {threads}");
        }
    }
}

/// `-GQB` from an arguments file that can be read only once (bash process substitution, a pipe):
/// the bands given are used (the arguments are parsed in one pass; a second read of the pipe
/// would find it empty and fall back to the default bands).
#[cfg(unix)]
#[test]
fn gvcf_bands_from_a_one_shot_arguments_file() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.g.vcf");
    let o = Command::new("bash")
        .arg("-c")
        .arg(
            "exec \"$0\" HaplotypeCaller -R \"$1\" -I \"$2\" -O \"$3\" \
             --arguments_file <(printf '%s\\n' '-ERC GVCF' '-GQB 10 -GQB 20' '-GQB 30 -GQB 60')",
        )
        .arg(bin_as(dir.path(), "rgatk"))
        .arg(gvcf_reference())
        .arg(hc_input("gvcf_allref.bam"))
        .arg(&out)
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let text = without_command_line(&vcf_text(&out));
    let blocks = String::from_utf8_lossy(&text)
        .lines()
        .filter(|l| l.starts_with("##GVCFBlock"))
        .count();
    assert_eq!(blocks, 5, "##GVCFBlock lines (65: the default bands)");
    assert!(text == gvcf_golden("allref.wgse.p2"));
}

/// The reference and dictionary cases of scripts/oracle/make-hc-dict-cases.sh: (case, reference,
/// input, extra arguments), as the script runs them.
const DICT_CASES: &[(&str, &str, &str, &[&str])] = &[
    ("ok", "std/ref.fa", "std/reads.bam", &[]),
    ("cram_ok", "std/ref.fa", "std/reads.cram", &[]),
    ("no_dict", "nodict/ref.fa", "std/reads.bam", &[]),
    ("no_fai", "nofai/ref.fa", "std/reads.bam", &[]),
    ("dict_len", "dictlen/ref.fa", "std/reads.bam", &[]),
    ("dict_order", "dictorder/ref.fa", "std/reads.bam", &[]),
    ("bam_no_common", "std/ref.fa", "nocommon/reads.bam", &[]),
    ("bam_len", "std/ref.fa", "len/reads.bam", &[]),
    ("bam_extra", "std/ref.fa", "extra/reads.bam", &[]),
    (
        "bam_extra_L",
        "std/ref.fa",
        "extra/reads.bam",
        &["-L", "chr1"],
    ),
    ("bam_extra_reads", "std/ref.fa", "extrareads/reads.bam", &[]),
    (
        "bam_extra_reads_L",
        "std/ref.fa",
        "extrareads/reads.bam",
        &["-L", "chr1"],
    ),
    ("bam_extra_mq0", "std/ref.fa", "extramq0/reads.bam", &[]),
    ("bam_m5", "std/ref.fa", "m5/reads.bam", &[]),
    ("cram_extra", "std/ref.fa", "cramextra/reads.cram", &[]),
    // GVCF mode fetches the reference of every region, inactive ones included: a reads contig
    // the reference lacks fails there even without reads.
    (
        "gvcf_bam_extra",
        "std/ref.fa",
        "extra/reads.bam",
        &["-ERC", "GVCF"],
    ),
    (
        "gvcf_bam_extra_L",
        "std/ref.fa",
        "extra/reads.bam",
        &["-ERC", "GVCF", "-L", "chr1"],
    ),
    (
        "gvcf_bam_extra_reads",
        "std/ref.fa",
        "extrareads/reads.bam",
        &["-ERC", "GVCF"],
    ),
    (
        "gvcf_bam_extra_mq0",
        "std/ref.fa",
        "extramq0/reads.bam",
        &["-ERC", "GVCF"],
    ),
    // GATK checks the GQ bands (onTraversalStart) before traversal reaches the contig.
    (
        "gvcf_bam_extra_gqb",
        "std/ref.fa",
        "extra/reads.bam",
        &["-ERC", "GVCF", "-GQB", "0"],
    ),
    (
        "gvcf_bam_extra_reads_gqb",
        "std/ref.fa",
        "extrareads/reads.bam",
        &["-ERC", "GVCF", "-GQB", "0"],
    ),
];

/// `msg` with the repository root removed as the oracle script removes it from GATK's output
/// (`file://<root>/` and `<root>/`), `\` as `/`.
fn dict_relative(msg: &str, root: &Path) -> String {
    let uri = format!("{}/", rgatk_common::dictionary::path_uri(root));
    let plain = format!("{}{}", root.display(), std::path::MAIN_SEPARATOR);
    msg.replace(&uri, "").replace(&plain, "").replace('\\', "/")
}

/// GATK accepts or refuses each reads/reference pair; rgatk does the same, with GATK's message
/// (runtime errors exit 1, rgatk's convention) and, when accepted, GATK's records, at 1, 2, 3
/// and 8 threads.
#[test]
fn reference_and_dictionary_checks_follow_gatk() {
    let root = root().canonicalize().unwrap();
    let fix = root.join("tests/fixtures/hc/dict");
    for threads in ["1", "2", "3", "8"] {
        for &(case, reference, input, extra) in DICT_CASES {
            check_dict_case(&root, &fix, threads, case, reference, input, extra);
        }
    }
}

fn check_dict_case(
    root: &Path,
    fix: &Path,
    threads: &str,
    case: &str,
    reference: &str,
    input: &str,
    extra: &[&str],
) {
    let label = format!("{case} ({threads} threads)");
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.vcf");
    let mut args = strs(&[
        "-R",
        &s(&fix.join(reference)),
        "-I",
        &s(&fix.join(input)),
        "-O",
        &s(&out),
        "--RGATK_THREADS",
        threads,
    ]);
    args.extend(strs(extra));
    let o = rgatk_hc(dir.path(), &args);
    let gatk_exit: i32 =
        std::fs::read_to_string(root.join(format!("tests/golden/hc/dict/{case}.exit")))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
    if gatk_exit == 0 {
        assert_eq!(o.status.code(), Some(0), "{label}: {}", stderr(&o));
        let golden = std::fs::read(root.join(format!("tests/golden/hc/dict/{case}.vcf"))).unwrap();
        assert_eq!(
            without_command_line(&std::fs::read(&out).unwrap()),
            without_command_line(&golden),
            "{label}"
        );
    } else {
        assert_eq!(o.status.code(), Some(1), "{label}: {}", stderr(&o));
        let error =
            std::fs::read_to_string(root.join(format!("tests/golden/hc/dict/{case}.error")))
                .unwrap();
        let message = error
            .trim_end_matches('\n')
            .strip_prefix("A USER ERROR has occurred: ")
            .unwrap();
        assert!(
            dict_relative(&stderr(&o), root).contains(message),
            "{label}: rgatk said\n{}\nGATK said\n{message}",
            stderr(&o)
        );
        assert!(names_in(dir.path()).is_empty(), "{label}");
    }
}

/// A reference name without a FASTA extension: GATK fails (an IllegalArgumentException, exit 3);
/// rgatk refuses it as a runtime error.
#[test]
fn reference_without_a_fasta_extension_is_refused() {
    let root = root().canonicalize().unwrap();
    let fix = root.join("tests/fixtures/hc/dict");
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.vcf");
    let o = rgatk_hc(
        dir.path(),
        &strs(&[
            "-R",
            &s(&fix.join("seqext/ref.seq")),
            "-I",
            &s(&fix.join("std/reads.bam")),
            "-O",
            &s(&out),
        ]),
    );
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("not a supported reference file type"),
        "{}",
        stderr(&o)
    );
}

/// `gatk HaplotypeCaller --flow-mode ADVANCED` on the synthetic Ultima fixture `flow_basic`:
/// GATK's VCF (tests/golden/hc/flow/flow_basic.vcf), plus one `##GATKCommandLine` line recording
/// the command line, placed as GATK places it.
#[test]
fn flow_mode_runs() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.vcf");
    let args = strs(&[
        "HaplotypeCaller",
        "-R",
        &s(&root().join("tests/fixtures/hc/flow/ref_flow.fa")),
        "-I",
        &s(&hc_input("flow_basic.bam")),
        "-O",
        &s(&out),
        "--flow-mode",
        "ADVANCED",
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "gatk"), &args);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let vcf = std::fs::read(&out).unwrap();
    let golden = std::fs::read(root().join("tests/golden/hc/flow/flow_basic.vcf")).unwrap();
    assert!(
        without_command_line(&vcf) == golden,
        "the VCF differs from GATK's flow_basic"
    );
    let lines = command_lines(&vcf);
    assert_eq!(lines.len(), 1, "{lines:?}");
    assert!(
        lines[0].contains(&format!("CommandLine=\"{}", args.join(" ")))
            || lines[0].contains(&format!(" {}\"", args[1..].join(" "))),
        "{}",
        lines[0]
    );
    // GATK's place: after the last ##FORMAT line, before the first ##INFO line
    let text = String::from_utf8(vcf).unwrap();
    let header: Vec<&str> = text.lines().take_while(|l| l.starts_with("##")).collect();
    let at = header
        .iter()
        .position(|l| l.starts_with("##GATKCommandLine"))
        .unwrap();
    assert!(header[at - 1].starts_with("##FORMAT") && header[at + 1].starts_with("##INFO"));
}

/// wgsextract-cli's flow-mode gVCF command (`core/reference_evidence.py`: `-O`, `--tmp-dir`, the
/// flow arguments, `--sample-ploidy`, then `-ERC GVCF` and its bands `GATK_BANDS = "10,20,30,60"`)
/// as `gatk HaplotypeCaller` on the synthetic Ultima fixture `flow_basic`: GATK's gVCF
/// (tests/golden/hc/flow/flow_basic.g.g.vcf), header and records, BGZF with a `.tbi`, plus one
/// `##GATKCommandLine` line recording the command line (between the FORMAT and GVCFBlock lines,
/// as GATK places it).
#[test]
fn flow_gvcf_wgsextract_command_equals_golden() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.g.vcf.gz");
    let args = strs(&[
        "HaplotypeCaller",
        "-R",
        &s(&root().join("tests/fixtures/hc/flow/ref_flow.fa")),
        "-I",
        &s(&hc_input("flow_basic.bam")),
        "-O",
        &s(&out),
        "--tmp-dir",
        &s(dir.path()),
        "--flow-mode",
        "ADVANCED",
        "--sample-ploidy",
        "2",
        "-ERC",
        "GVCF",
        "-GQB",
        "10",
        "-GQB",
        "20",
        "-GQB",
        "30",
        "-GQB",
        "60",
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "gatk"), &args);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let text = vcf_text(&out);
    let golden = std::fs::read(root().join("tests/golden/hc/flow/flow_basic.g.g.vcf")).unwrap();
    assert!(
        without_command_line(&text) == golden,
        "the gVCF differs from GATK's flow_basic.g"
    );
    let lines = command_lines(&text);
    assert_eq!(lines.len(), 1, "{lines:?}");
    assert!(
        lines[0].contains(&format!(" {}\"", args[1..].join(" "))),
        "{}",
        lines[0]
    );
    let text = String::from_utf8(text).unwrap();
    let header: Vec<&str> = text.lines().take_while(|l| l.starts_with("##")).collect();
    let at = header
        .iter()
        .position(|l| l.starts_with("##GATKCommandLine"))
        .unwrap();
    assert!(header[at - 1].starts_with("##FORMAT"), "{}", header[at - 1]);
    assert!(
        header[at + 1].starts_with("##GVCFBlock"),
        "{}",
        header[at + 1]
    );
    assert_eq!(
        names_in(dir.path()),
        ["out.g.vcf.gz", "out.g.vcf.gz.tbi"],
        "the output and its index only"
    );
}

/// `--flow-mode ADVANCED --sample-ploidy 1` with allele filtering (GATK stops there), as a VCF
/// and as a gVCF with wgsextract-cli's bands: the run completes with rgatk's ploidy-1 note in the
/// header and the warning printed once; with `--flow-filter-alleles false` (GATK's haploid run)
/// neither, and the output is GATK's. `RGATK_HC_STATS=1` names the pruner's tie cut-off regions
/// (none on this fixture).
#[test]
fn flow_mode_ploidy1_note_and_warning() {
    const TEXT: &str = "--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 \
                        equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele \
                        filtering at ploidy 2 and everything else at ploidy 1.";
    let bins = tempfile::tempdir().unwrap();
    let gvcf = [
        "-ERC", "GVCF", "-GQB", "10", "-GQB", "20", "-GQB", "30", "-GQB", "60",
    ];
    for ((file, erc, unnoted_golden), (extra, noted)) in [
        ("out.vcf", &[][..], "flow_basic.p1nf.vcf"),
        ("out.g.vcf", &gvcf[..], "flow_basic.g.p1nf.g.vcf"),
    ]
    .into_iter()
    .flat_map(|output| {
        [
            (output, (&[][..], true)),
            (output, (&["--flow-filter-alleles", "false"][..], false)),
        ]
    }) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join(file);
        let mut args = strs(&[
            "HaplotypeCaller",
            "-R",
            &s(&root().join("tests/fixtures/hc/flow/ref_flow.fa")),
            "-I",
            &s(&hc_input("flow_basic.bam")),
            "-O",
            &s(&out),
            "--flow-mode",
            "ADVANCED",
            "--sample-ploidy",
            "1",
            "--RGATK_THREADS",
            "3",
        ]);
        args.extend(strs(erc));
        args.extend(strs(extra));
        let o = Command::new(bin_as(bins.path(), "gatk"))
            .args(&args)
            .current_dir(dir.path())
            .env("RGATK_HC_STATS", "1")
            .output()
            .unwrap();
        assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
        let err = stderr(&o);
        let warning = format!("rgatk HaplotypeCaller: warning: {TEXT}\n");
        assert_eq!(err.matches(&warning).count(), usize::from(noted), "{err}");
        assert!(
            err.contains("RGATK_HC_STATS flow pruner tie cut-off regions 0\n"),
            "{err}"
        );
        let vcf = String::from_utf8(std::fs::read(&out).unwrap()).unwrap();
        let note = format!("##rgatkNote=<ID=FlowModePloidy1,Description=\"{TEXT}\">");
        let header: Vec<&str> = vcf.lines().take_while(|l| l.starts_with('#')).collect();
        assert_eq!(header.contains(&note.as_str()), noted, "{file} {extra:?}");
        if noted {
            let at = header.iter().position(|l| *l == note).unwrap();
            assert!(header[at - 1].starts_with("##contig="));
            assert_eq!(header[at + 1], "##source=HaplotypeCaller");
        } else {
            let golden =
                std::fs::read(root().join("tests/golden/hc/flow").join(unnoted_golden)).unwrap();
            assert!(without_command_line(vcf.as_bytes()) == golden, "{file}");
        }
    }
}
