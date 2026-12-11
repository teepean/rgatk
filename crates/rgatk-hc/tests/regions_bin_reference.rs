//! `rgatk-hc-regions` opens references as `rgatk HaplotypeCaller` does (GATK's `.fai`/`.dict`
//! rules, tests/golden/hc/dict/): a reference without a `.dict` is refused with GATK's message.
use std::path::Path;
use std::process::Command;

#[test]
fn regions_binary_refuses_a_reference_without_a_dict() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap();
    let fix = root.join("tests/fixtures/hc/dict");
    let o = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"))
        .arg("-R")
        .arg(fix.join("nodict/ref.fa"))
        .arg("-I")
        .arg(fix.join("std/reads.bam"))
        .output()
        .unwrap();
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("Fasta dict file "), "{err}");
    assert!(err.contains("nodict/ref.dict for reference "), "{err}");
}
