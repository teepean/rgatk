// Ported from GATK 4.6.2.0 CommandLineProgram.java (BadTempDir) (Copyright Broad Institute, Inc.;
// Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk
// contributors, 2026.

//! Argument checks shared by the GATK tools' commands (`hc_cmd`, `ggvcf_cmd`).
use std::path::Path;

use rgatk_common::threads::Threads;
use rgatk_java::jparse::parse_double;

/// The command-line value meaning null (see `cli_compat`).
const NULL: &str = "null";

/// A boolean as `cli_compat::normalize_gatk_tool` spells it.
pub fn parse_bool(s: &str) -> Result<bool, String> {
    match s {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(format!("expected true or false, got {s:?}")),
    }
}

/// A Java `double` (`Double.valueOf`, [`rgatk_java::jparse::parse_double`]: no hexadecimal).
/// Null is refused, as for GATK's primitive fields.
pub fn java_double(s: &str) -> Result<f64, String> {
    parse_double(s).ok_or_else(|| format!("expected a number, got {s:?}"))
}

/// htsjdk `Log.LogLevel`.
pub fn log_level(s: &str) -> Result<String, String> {
    match s {
        "ERROR" | "WARNING" | "INFO" | "DEBUG" => Ok(s.to_string()),
        _ => Err(format!("expected ERROR, WARNING, INFO or DEBUG, got {s:?}")),
    }
}

/// htsjdk `ValidationStringency` (case sensitive, as Barclay converts enums).
pub fn stringency(s: &str) -> Result<String, String> {
    match s {
        "STRICT" | "LENIENT" | "SILENT" => Ok(s.to_string()),
        _ => Err(format!("expected STRICT, LENIENT or SILENT, got {s:?}")),
    }
}

/// `--RGATK_THREADS`: a positive number of threads.
pub fn parse_threads(s: &str) -> Result<Threads, String> {
    s.parse::<usize>()
        .ok()
        .and_then(Threads::new)
        .ok_or_else(|| format!("expected a number of threads, 1 or more, got {s:?}"))
}

/// GATK: `CommandLineProgram.instanceMainPostParseArgs` (`UserException.BadTempDir`): `--tmp-dir`
/// must be an existing directory with read/write access. `null` means the option is not given.
pub fn check_tmp_dir(dir: &Path) -> Result<(), String> {
    if dir.as_os_str() == NULL {
        return Ok(());
    }
    let usable = std::fs::metadata(dir)
        .map(|m| m.is_dir() && !m.permissions().readonly())
        .unwrap_or(false);
    if usable {
        Ok(())
    } else {
        Err(format!(
            "--tmp-dir {}: must be an existing directory with read/write access",
            dir.display()
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn booleans_threads_and_tmp_dir() {
        assert_eq!(parse_bool("true"), Ok(true));
        assert_eq!(parse_bool("false"), Ok(false));
        assert!(parse_bool("T").is_err());
        assert_eq!(parse_threads("3").unwrap().get(), 3);
        for s in ["0", "-1", "x", ""] {
            assert!(parse_threads(s).is_err(), "{s}");
        }
        let dir = tempfile::tempdir().unwrap();
        assert!(check_tmp_dir(dir.path()).is_ok());
        assert!(check_tmp_dir(Path::new("null")).is_ok());
        let msg = check_tmp_dir(&dir.path().join("missing")).unwrap_err();
        assert!(msg.contains("must be an existing directory"), "{msg}");
    }
}
