//! The reference's `.dict`, GATK's reference opening and `SequenceDictionaryUtils.validateDictionaries`,
//! against the GATK 4.6.2.0 messages recorded by scripts/oracle/make-hc-dict-cases.sh
//! (tests/golden/hc/dict/<case>.error).
use rgatk_common::dictionary::{
    dict_path, path_uri, read_dict, validate_dictionaries, DictContig, SequenceDictionary,
};
use rgatk_common::error::RefError;
use rgatk_common::reference;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap()
}

fn fixture(rel: &str) -> PathBuf {
    root().join("tests/fixtures/hc/dict").join(rel)
}

/// GATK's message of a case: the `.error` golden without `A USER ERROR has occurred: ` and the
/// trailing blank line.
fn golden(case: &str) -> String {
    let text =
        std::fs::read_to_string(root().join(format!("tests/golden/hc/dict/{case}.error"))).unwrap();
    text.trim_end_matches('\n')
        .strip_prefix("A USER ERROR has occurred: ")
        .unwrap()
        .to_string()
}

/// `msg` with the repository root removed the way the oracle script removes it from GATK's
/// output (`file://<root>/` and `<root>/`), with `\` as `/` (Windows paths).
fn relative(msg: &str) -> String {
    let r = root();
    let uri = format!("{}/", path_uri(&r));
    let plain = format!("{}{}", r.display(), std::path::MAIN_SEPARATOR);
    msg.replace(&uri, "").replace(&plain, "").replace('\\', "/")
}

fn dict(contigs: &[(&str, u64)]) -> SequenceDictionary {
    SequenceDictionary {
        contigs: contigs
            .iter()
            .map(|&(name, length)| DictContig {
                name: name.to_string(),
                length,
            })
            .collect(),
    }
}

/// The error of `reference::open_gatk` on `path` (which must fail).
fn open_err(path: &Path) -> RefError {
    match reference::open_gatk(path) {
        Ok(_) => panic!("{} opened", path.display()),
        Err(e) => e,
    }
}

const REF: &[(&str, u64)] = &[("chr1", 3000), ("chr2", 1500)];

#[test]
fn dict_path_replaces_the_fasta_extension() {
    for name in [
        "ref.fa",
        "ref.fasta",
        "ref.fa.gz",
        "ref.fna",
        "ref.fas.gz",
        "ref.txt",
    ] {
        assert_eq!(
            dict_path(Path::new("/d").join(name).as_path()).unwrap(),
            Path::new("/d/ref.dict"),
            "{name}"
        );
    }
    assert!(dict_path(Path::new("/d/ref.seq")).is_err());
}

#[test]
fn read_dict_gives_names_and_lengths_in_order() {
    let d = read_dict(&root().join("tests/fixtures/hc/ref.dict")).unwrap();
    assert_eq!(d, dict(REF));
    assert_eq!(d.get("chr2").map(|(i, c)| (i, c.length)), Some((1, 1500)));
    assert_eq!(d.get("chr3"), None);
}

#[test]
fn identical_superset_and_common_subset_pass() {
    let r = dict(REF);
    validate_dictionaries("reference", &r, "reads", &dict(REF), false).unwrap();
    // The reads lack chr2: the reference is a superset.
    validate_dictionaries("reference", &r, "reads", &dict(&[("chr1", 3000)]), true).unwrap();
    // The reads add chr3: a common subset, accepted without requireSuperset (bam_extra).
    let extra = dict(&[("chr1", 3000), ("chr2", 1500), ("chr3", 100)]);
    validate_dictionaries("reference", &r, "reads", &extra, false).unwrap();
    // A length of 0 is unknown and matches any length.
    validate_dictionaries("reference", &r, "reads", &dict(&[("chr1", 0)]), false).unwrap();
}

#[test]
fn no_common_contigs_is_gatks_message() {
    let e = validate_dictionaries(
        "reference",
        &dict(REF),
        "reads",
        &dict(&[("cX1", 3000), ("cX2", 1500)]),
        false,
    )
    .unwrap_err();
    assert_eq!(e.to_string(), golden("bam_no_common"));
}

#[test]
fn unequal_common_contig_is_gatks_message() {
    let e = validate_dictionaries(
        "reference",
        &dict(REF),
        "reads",
        &dict(&[("chr1", 3000), ("chr2", 1600)]),
        false,
    )
    .unwrap_err();
    assert_eq!(e.to_string(), golden("bam_len"));
}

#[test]
fn missing_contigs_with_require_superset_is_gatks_message() {
    let extra = dict(&[("chr1", 3000), ("chr2", 1500), ("chr3", 100)]);
    let e = validate_dictionaries("reference", &dict(REF), "reads", &extra, true).unwrap_err();
    assert_eq!(e.to_string(), golden("cram_extra"));
}

#[test]
fn open_gatk_refuses_a_missing_dict() {
    let e = open_err(&fixture("nodict/ref.fa"));
    assert!(matches!(e, RefError::MissingDict { .. }), "{e:?}");
    assert_eq!(relative(&e.to_string()), golden("no_dict"));
}

#[test]
fn open_gatk_refuses_a_missing_fai() {
    let e = open_err(&fixture("nofai/ref.fa"));
    assert!(matches!(e, RefError::MissingFai { .. }), "{e:?}");
    assert_eq!(relative(&e.to_string()), golden("no_fai"));
}

#[test]
fn open_gatk_refuses_a_dict_whose_length_disagrees_with_the_fai() {
    let e = open_err(&fixture("dictlen/ref.fa"));
    assert!(matches!(e, RefError::DictIndexMismatch { .. }), "{e:?}");
    assert_eq!(relative(&e.to_string()), golden("dict_len"));
}

#[test]
fn open_gatk_refuses_a_dict_in_another_order() {
    let e = open_err(&fixture("dictorder/ref.fa"));
    assert!(matches!(e, RefError::DictIndexMismatch { .. }), "{e:?}");
    assert_eq!(relative(&e.to_string()), golden("dict_order"));
}

#[test]
fn open_gatk_opens_a_complete_reference() {
    let r = match reference::open_gatk(&fixture("std/ref.fa")) {
        Ok(r) => r,
        Err(e) => panic!("{e}"),
    };
    let names: Vec<(String, u64)> = REF.iter().map(|&(n, l)| (n.to_string(), l)).collect();
    assert_eq!(r.dictionary(), names);
}

#[test]
fn path_uri_is_javas_path_to_uri() {
    if cfg!(windows) {
        assert_eq!(path_uri(Path::new(r"C:\a b\r.fa")), "file:///C:/a%20b/r.fa");
    } else {
        assert_eq!(path_uri(Path::new("/a b/r.fa")), "file:///a%20b/r.fa");
    }
}
