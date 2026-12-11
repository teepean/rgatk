// Ported from GATK 4.6.2.0 SequenceDictionaryUtils.java, UserException.java and ReadUtils.java (messages reproduced verbatim) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// `dict_path` ports htsjdk 4.2.0 ReferenceSequenceFileFactory.java (MIT).
//! A reference's sequence dictionary (`.dict`) and GATK's comparison of two dictionaries
//! (`SequenceDictionaryUtils.validateDictionaries` without contig-order checks).
use crate::error::RefError;
use crate::reference::FASTA_EXTENSIONS;
use std::path::{Path, PathBuf};

/// One `@SQ` of a dictionary. A length of 0 is htsjdk's `UNKNOWN_SEQUENCE_LENGTH`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DictContig {
    pub name: String,
    pub length: u64,
}

/// A sequence dictionary: the contigs in order.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SequenceDictionary {
    pub contigs: Vec<DictContig>,
}

impl SequenceDictionary {
    /// The contig called `name` and its index.
    pub fn get(&self, name: &str) -> Option<(usize, &DictContig)> {
        self.contigs
            .iter()
            .enumerate()
            .find(|(_, c)| c.name == name)
    }

    /// `ReadUtils.prettyPrintSequenceRecords`: `Arrays.deepToString` of the names.
    fn pretty(&self) -> String {
        let names: Vec<&str> = self.contigs.iter().map(|c| c.name.as_str()).collect();
        format!("[{}]", names.join(", "))
    }
}

/// `ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence`
/// (ReferenceSequenceFileFactory.java:221-225): the FASTA file name with its FASTA extension
/// (`FileExtensions.FASTA`) replaced by `.dict`. A name without one is refused, as htsjdk's
/// `getFastaExtension` refuses it.
pub fn dict_path(fasta: &Path) -> Result<PathBuf, RefError> {
    let name = fasta
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let ext = FASTA_EXTENSIONS
        .iter()
        .find(|ext| name.ends_with(*ext))
        .ok_or_else(|| RefError::UnsupportedReference {
            path: fasta.to_path_buf(),
        })?;
    Ok(fasta.with_file_name(format!("{}.dict", &name[..name.len() - ext.len()])))
}

/// Reads a `.dict` (SAM header text): every `@SQ` line's `SN` and `LN`, in order.
pub fn read_dict(path: &Path) -> Result<SequenceDictionary, RefError> {
    let io_err = |source| RefError::PathIo {
        action: "cannot read the sequence dictionary",
        path: path.to_path_buf(),
        source,
    };
    let text = std::fs::read_to_string(path).map_err(io_err)?;
    let mut contigs = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("@SQ\t")) {
        let mut name = None;
        let mut length = None;
        for field in line.split('\t').skip(1) {
            if let Some(v) = field.strip_prefix("SN:") {
                name = Some(v.to_string());
            } else if let Some(v) = field.strip_prefix("LN:") {
                length = v.parse::<u64>().ok();
            }
        }
        match (name, length) {
            (Some(name), Some(length)) => contigs.push(DictContig { name, length }),
            _ => {
                return Err(io_err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!("an @SQ line without a valid SN and LN: {line}"),
                )))
            }
        }
    }
    Ok(SequenceDictionary { contigs })
}

/// The dictionary of a SAM/BAM/CRAM header: its `@SQ` names and lengths, in order.
pub fn dictionary_from_sam_header(header: &noodles::sam::Header) -> SequenceDictionary {
    SequenceDictionary {
        contigs: header
            .reference_sequences()
            .iter()
            .map(|(name, sq)| DictContig {
                name: String::from_utf8_lossy(name.as_ref()).into_owned(),
                length: sq.length().get() as u64,
            })
            .collect(),
    }
}

/// `Path.toUri()` of `path` made absolute: `file://` and the absolute path with `/` separators
/// (Windows drives as `/C:/…`), bytes outside the URI path characters percent-encoded.
pub fn path_uri(path: &Path) -> String {
    let abs = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    let mut s = abs.to_string_lossy().replace('\\', "/");
    if !s.starts_with('/') {
        s.insert(0, '/');
    }
    let mut out = String::from("file://");
    for b in s.bytes() {
        let keep = b.is_ascii_alphanumeric() || b"/-._~!$&'()*+,;=:@".contains(&b);
        if keep {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// `sequenceRecordsAreEquivalent` for two records of the same name: equal lengths, or either
/// unknown (0).
fn equivalent(a: &DictContig, b: &DictContig) -> bool {
    a.length == b.length || a.length == 0 || b.length == 0
}

/// `SequenceDictionaryUtils.validateDictionaries(name1, dict1, name2, dict2, requireSuperset,
/// checkContigOrdering = false)` (SequenceDictionaryUtils.java:128-195, `compareDictionaries`
/// 197-233): no common contig, or a common contig with another length, is an error; so, with
/// `require_superset`, is a contig of `dict2` missing from `dict1`. Contig order is not checked.
pub fn validate_dictionaries(
    name1: &str,
    dict1: &SequenceDictionary,
    name2: &str,
    dict2: &SequenceDictionary,
    require_superset: bool,
) -> Result<(), RefError> {
    let incompatible = |message: String| {
        RefError::IncompatibleDictionaries {
        message: format!(
            "Input files {name1} and {name2} have incompatible contigs: {message}.\n  {name1} contigs = {}\n  {name2} contigs = {}",
            dict1.pretty(),
            dict2.pretty()
        ),
    }
    };
    // getCommonContigsByName: a LinkedHashSet of dict1's names, retaining dict2's.
    let common: Vec<(&DictContig, &DictContig)> = dict1
        .contigs
        .iter()
        .filter_map(|c1| dict2.get(&c1.name).map(|(_, c2)| (c1, c2)))
        .collect();
    if common.is_empty() {
        return Err(incompatible("No overlapping contigs found".to_string()));
    }
    if let Some((c1, c2)) = common.iter().find(|(c1, c2)| !equivalent(c1, c2)) {
        return Err(incompatible(format!(
            "Found contigs with the same name but different lengths:\n  contig {name1} = {} / {}\n  contig {name2} = {} / {}",
            c1.name, c1.length, c2.name, c2.length
        )));
    }
    // IDENTICAL and SUPERSET pass; what is left is COMMON_SUBSET.
    let superset = dict2.contigs.iter().all(|c2| {
        dict1
            .get(&c2.name)
            .is_some_and(|(_, c1)| equivalent(c1, c2))
    });
    if !superset && require_superset {
        let missing: Vec<&str> = dict2
            .contigs
            .iter()
            .filter(|c2| dict1.get(&c2.name).is_none())
            .map(|c2| c2.name.as_str())
            .collect();
        return Err(incompatible(format!(
            "Dictionary {name1} is missing contigs found in dictionary {name2}.  Missing contigs: \n {} \n",
            missing.join(", ")
        )));
    }
    Ok(())
}
