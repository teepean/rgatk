//! Flow duplication metrics and the metrics file writer.
//!
//! Column order observed in the GATK 4.6.2.0 golden files (`tests/golden/markdup/*.metrics.txt`),
//! class `picard.sam.FlowBasedDuplicationMetrics`. The golden files win over any other source:
//!
//! UNPAIRED_WITH_TLEN, UNPAIRED_DUPS_WITHOUT_TLEN, UNPAIRED_DUPS_WITH_TLEN,
//! UNPAIRED_DUP_RATE_WITHOUT_TLEN, UNPAIRED_DUP_RATE_WITH_TLEN, LIBRARY,
//! UNPAIRED_READS_EXAMINED, READ_PAIRS_EXAMINED, SECONDARY_OR_SUPPLEMENTARY_RDS, UNMAPPED_READS,
//! UNPAIRED_READ_DUPLICATES, READ_PAIR_DUPLICATES, READ_PAIR_OPTICAL_DUPLICATES,
//! PERCENT_DUPLICATION, ESTIMATED_LIBRARY_SIZE
//!
//! The five flow fields come first, then LIBRARY and the standard `DuplicationMetrics` columns
//! (the library column is the sixth, between the flow fields and the standard ones).

use crate::error::MarkDupError;
use rgatk_java::{format_metric_double, format_metric_long};
use std::path::Path;

/// Port of `picard.sam.FlowBasedDuplicationMetrics` (extends `DuplicationMetrics`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FlowDuplicationMetrics {
    pub library: String,
    pub unpaired_reads_examined: i64,
    pub read_pairs_examined: i64,
    pub secondary_or_supplementary_rds: i64,
    pub unmapped_reads: i64,
    pub unpaired_read_duplicates: i64,
    pub read_pair_duplicates: i64,
    pub read_pair_optical_duplicates: i64,
    pub unpaired_with_tlen: i64,
    pub unpaired_dups_without_tlen: i64,
    pub unpaired_dups_with_tlen: i64,
}

impl FlowDuplicationMetrics {
    // Port of picard/src/main/java/picard/sam/DuplicationMetrics.java:264
    // and picard/src/main/java/picard/sam/FlowBasedDuplicationMetrics.java:90
    pub fn add_read(
        &mut self,
        unmapped: bool,
        secondary_or_supplementary: bool,
        paired: bool,
        mate_unmapped: bool,
        known_fragment: bool,
    ) {
        if unmapped {
            self.unmapped_reads += 1;
        } else if secondary_or_supplementary {
            self.secondary_or_supplementary_rds += 1;
        } else if !paired || mate_unmapped {
            self.unpaired_reads_examined += 1;
        } else {
            self.read_pairs_examined += 1; // halved when finalized
        }
        // Flow: counted independently of the branch above (no secondary check in
        // isSingleEndReadKnownFragment).
        if known_fragment {
            self.unpaired_with_tlen += 1;
        }
    }

    // Port of picard/src/main/java/picard/sam/DuplicationMetrics.java:248
    // and picard/src/main/java/picard/sam/FlowBasedDuplicationMetrics.java:76
    pub fn add_duplicate(
        &mut self,
        unmapped: bool,
        secondary_or_supplementary: bool,
        paired: bool,
        mate_unmapped: bool,
        known_fragment: bool,
    ) {
        if !secondary_or_supplementary && !unmapped {
            if !paired || mate_unmapped {
                self.unpaired_read_duplicates += 1;
                if known_fragment {
                    self.unpaired_dups_with_tlen += 1;
                } else {
                    self.unpaired_dups_without_tlen += 1;
                }
            } else {
                self.read_pair_duplicates += 1; // halved when finalized
            }
        }
    }
}

// Port of picard/src/main/java/picard/util/MathUtil.java:158
fn divide(numerator: f64, denominator: f64) -> f64 {
    if (0.0 - denominator).abs() > 0.000001 {
        numerator / denominator
    } else {
        0.0
    }
}

const COLUMNS: [&str; 15] = [
    "UNPAIRED_WITH_TLEN",
    "UNPAIRED_DUPS_WITHOUT_TLEN",
    "UNPAIRED_DUPS_WITH_TLEN",
    "UNPAIRED_DUP_RATE_WITHOUT_TLEN",
    "UNPAIRED_DUP_RATE_WITH_TLEN",
    "LIBRARY",
    "UNPAIRED_READS_EXAMINED",
    "READ_PAIRS_EXAMINED",
    "SECONDARY_OR_SUPPLEMENTARY_RDS",
    "UNMAPPED_READS",
    "UNPAIRED_READ_DUPLICATES",
    "READ_PAIR_DUPLICATES",
    "READ_PAIR_OPTICAL_DUPLICATES",
    "PERCENT_DUPLICATION",
    "ESTIMATED_LIBRARY_SIZE",
];

/// Finalise (pairs / 2, derived fields) and format one row.
// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:170,
// picard/src/main/java/picard/sam/DuplicationMetrics.java:108 and
// picard/src/main/java/picard/sam/FlowBasedDuplicationMetrics.java:69
fn finalized_row(m: &FlowDuplicationMetrics) -> Result<String, MarkDupError> {
    if m.read_pairs_examined > 0 || m.read_pair_duplicates > 0 {
        return Err(MarkDupError::Unsupported(format!(
            "library {:?} has paired reads; the pair metrics path (ESTIMATED_LIBRARY_SIZE, histograms) is not ported",
            m.library
        )));
    }
    let read_pairs_examined = m.read_pairs_examined / 2;
    let read_pair_duplicates = m.read_pair_duplicates / 2;
    // ESTIMATED_LIBRARY_SIZE is null: no read pairs, so no estimate.
    let percent = if m.unpaired_reads_examined + read_pairs_examined != 0 {
        (m.unpaired_read_duplicates + read_pair_duplicates * 2) as f64
            / (m.unpaired_reads_examined + read_pairs_examined * 2) as f64
    } else {
        0.0
    };
    let rate_without = divide(
        m.unpaired_dups_without_tlen as f64,
        (m.unpaired_reads_examined - m.unpaired_with_tlen) as f64,
    );
    let rate_with = divide(
        m.unpaired_dups_with_tlen as f64,
        m.unpaired_with_tlen as f64,
    );
    let cells = [
        format_metric_long(m.unpaired_with_tlen),
        format_metric_long(m.unpaired_dups_without_tlen),
        format_metric_long(m.unpaired_dups_with_tlen),
        format_metric_double(rate_without),
        format_metric_double(rate_with),
        m.library.clone(),
        format_metric_long(m.unpaired_reads_examined),
        format_metric_long(read_pairs_examined),
        format_metric_long(m.secondary_or_supplementary_rds),
        format_metric_long(m.unmapped_reads),
        format_metric_long(m.unpaired_read_duplicates),
        format_metric_long(read_pair_duplicates),
        format_metric_long(m.read_pair_optical_duplicates),
        format_metric_double(percent),
        String::new(),
    ];
    Ok(cells.join("\t"))
}

// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:170
// and htsjdk/src/main/java/htsjdk/samtools/metrics/MetricsFile.java:148 (`write`).
pub fn write_metrics_file(
    path: &Path,
    command_line: &str,
    started_on: &str,
    metrics: Vec<FlowDuplicationMetrics>,
) -> Result<(), MarkDupError> {
    let mut out = String::new();
    // printHeaders: two StringHeaders (command line, start time)
    for line in [
        command_line.to_string(),
        format!("Started on: {started_on}"),
    ] {
        out.push_str("## htsjdk.samtools.metrics.StringHeader\n# ");
        out.push_str(&line);
        out.push('\n');
    }
    out.push('\n');
    // printBeanMetrics: nothing when there are no metrics
    if !metrics.is_empty() {
        out.push_str("## METRICS CLASS\tpicard.sam.FlowBasedDuplicationMetrics\n");
        out.push_str(&COLUMNS.join("\t"));
        out.push('\n');
        for m in &metrics {
            out.push_str(&finalized_row(m)?);
            out.push('\n');
        }
    }
    out.push('\n');
    // printHistogram: no histograms in flow mode
    out.push('\n');
    std::fs::write(path, out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn golden(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/golden/markdup")
            .join(name)
    }

    fn write_to_string(m: Vec<FlowDuplicationMetrics>) -> String {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("m.txt");
        write_metrics_file(&p, "cmd", "now", m).unwrap();
        std::fs::read_to_string(p).unwrap()
    }

    fn data_row(text: &str) -> Vec<String> {
        let l: Vec<&str> = text.lines().collect();
        let i = l
            .iter()
            .position(|x| x.starts_with("UNPAIRED_WITH_TLEN"))
            .unwrap();
        l[i + 1].split('\t').map(str::to_owned).collect()
    }

    #[test]
    fn known_fragment_counts() {
        // (unmapped, secondary, paired, mate_unmapped, known)
        let mut m = FlowDuplicationMetrics::default();
        m.add_read(true, false, false, false, false);
        assert_eq!((m.unmapped_reads, m.unpaired_with_tlen), (1, 0));
        m.add_read(false, true, false, false, true); // secondary known fragment still counts
        assert_eq!(
            (m.secondary_or_supplementary_rds, m.unpaired_with_tlen),
            (1, 1)
        );
        m.add_read(false, false, false, false, true);
        m.add_read(false, false, true, true, false); // mate unmapped -> unpaired
        assert_eq!((m.unpaired_reads_examined, m.unpaired_with_tlen), (2, 2));
        m.add_read(false, false, true, false, false);
        assert_eq!(m.read_pairs_examined, 1);

        let mut d = FlowDuplicationMetrics::default();
        d.add_duplicate(false, false, false, false, true);
        d.add_duplicate(false, false, true, true, false);
        assert_eq!(
            (
                d.unpaired_read_duplicates,
                d.unpaired_dups_with_tlen,
                d.unpaired_dups_without_tlen
            ),
            (2, 1, 1)
        );
        d.add_duplicate(false, false, true, false, true);
        assert_eq!(d.read_pair_duplicates, 1);
        assert_eq!(d.unpaired_dups_with_tlen, 1);
        d.add_duplicate(false, true, false, false, true); // secondary ignored
        d.add_duplicate(true, false, false, false, true); // unmapped ignored
        assert_eq!(d.unpaired_read_duplicates, 2);
        assert_eq!(d.unpaired_dups_with_tlen, 1);
    }

    #[test]
    fn percent_duplication_formatting() {
        let m = FlowDuplicationMetrics {
            library: "l".into(),
            unpaired_reads_examined: 7,
            unpaired_read_duplicates: 3,
            ..Default::default()
        };
        let row = data_row(&write_to_string(vec![m]));
        assert_eq!(row[13], "0.428571");
    }

    #[test]
    fn rate_with_zero_denominator_is_zero() {
        let m = FlowDuplicationMetrics {
            library: "l".into(),
            unpaired_reads_examined: 4,
            unpaired_with_tlen: 4,
            ..Default::default()
        };
        let row = data_row(&write_to_string(vec![m]));
        assert_eq!(row[3], "0"); // without-tlen: denominator 0
        assert_eq!(row[4], "0"); // with-tlen: 0 / 4
        assert_eq!(row[14], "");
    }

    #[test]
    fn pairs_are_rejected() {
        let m = FlowDuplicationMetrics {
            read_pairs_examined: 2,
            ..Default::default()
        };
        let dir = tempfile::tempdir().unwrap();
        assert!(write_metrics_file(&dir.path().join("m"), "c", "s", vec![m]).is_err());
    }

    #[test]
    fn no_metrics_layout() {
        let t = write_to_string(vec![]);
        assert_eq!(
            t,
            "## htsjdk.samtools.metrics.StringHeader\n# cmd\n## htsjdk.samtools.metrics.StringHeader\n# Started on: now\n\n\n\n"
        );
    }

    /// Parse the raw count columns of the golden rows back into metrics.
    fn parse_golden(name: &str) -> Vec<FlowDuplicationMetrics> {
        let text = std::fs::read_to_string(golden(name)).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        let hdr = lines
            .iter()
            .position(|l| l.starts_with("UNPAIRED_WITH_TLEN"))
            .unwrap();
        let cols: Vec<&str> = lines[hdr].split('\t').collect();
        let mut out = vec![];
        for l in &lines[hdr + 1..] {
            if l.is_empty() {
                break;
            }
            let cells: Vec<&str> = l.split('\t').collect();
            let c = |n: &str| cells[cols.iter().position(|x| *x == n).unwrap()];
            let n = |name: &str| c(name).parse::<i64>().unwrap();
            out.push(FlowDuplicationMetrics {
                library: c("LIBRARY").to_string(),
                unpaired_reads_examined: n("UNPAIRED_READS_EXAMINED"),
                read_pairs_examined: n("READ_PAIRS_EXAMINED"),
                secondary_or_supplementary_rds: n("SECONDARY_OR_SUPPLEMENTARY_RDS"),
                unmapped_reads: n("UNMAPPED_READS"),
                unpaired_read_duplicates: n("UNPAIRED_READ_DUPLICATES"),
                read_pair_duplicates: n("READ_PAIR_DUPLICATES"),
                read_pair_optical_duplicates: n("READ_PAIR_OPTICAL_DUPLICATES"),
                unpaired_with_tlen: n("UNPAIRED_WITH_TLEN"),
                unpaired_dups_without_tlen: n("UNPAIRED_DUPS_WITHOUT_TLEN"),
                unpaired_dups_with_tlen: n("UNPAIRED_DUPS_WITH_TLEN"),
            });
        }
        out
    }

    #[test]
    fn metrics_file_matches_golden_layout() {
        let dir = tempfile::tempdir().unwrap();
        for stem in [
            "basic.wgse",
            "libraries.wgse",
            "empty.wgse",
            "tm_tags.wgse",
            "mixed.wgse",
            "qcfail.wgse",
            "strands.endquality",
            "clipping.flowdefault",
        ] {
            let name = format!("{stem}.metrics.txt");
            let metrics = parse_golden(&name);
            assert!(!metrics.is_empty(), "{name}");
            let out = dir.path().join(&name);
            write_metrics_file(&out, "cmd", "Started", metrics).unwrap();
            let diffs = rgatk_compare::metrics::diff_metrics(&golden(&name), &out).unwrap();
            assert!(diffs.is_empty(), "{name}: {diffs:?}");
        }
    }
}
