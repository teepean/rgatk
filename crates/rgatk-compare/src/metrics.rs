//! Picard metrics file comparison.

use anyhow::{Context, Result};
use std::path::Path;

fn significant(line: &str) -> bool {
    !(line.starts_with("# ") || line.starts_with("## htsjdk.samtools.metrics.StringHeader"))
}

/// Compare two metrics files. Lines starting with `# ` and the
/// `## htsjdk.samtools.metrics.StringHeader` line are ignored; every other
/// line (including blank lines) must match exactly.
pub fn diff_metrics(expected: &Path, actual: &Path) -> Result<Vec<String>> {
    let read = |p: &Path| -> Result<Vec<String>> {
        let text =
            std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
        Ok(text
            .lines()
            .filter(|l| significant(l))
            .map(str::to_owned)
            .collect())
    };
    let (e, a) = (read(expected)?, read(actual)?);
    let mut diffs = Vec::new();
    for i in 0..e.len().max(a.len()) {
        match (e.get(i), a.get(i)) {
            (Some(x), Some(y)) if x == y => {}
            (x, y) => diffs.push(format!(
                "metrics line {} (after ignoring comments): expected {:?}, actual {:?}",
                i + 1,
                x,
                y
            )),
        }
    }
    Ok(diffs)
}
