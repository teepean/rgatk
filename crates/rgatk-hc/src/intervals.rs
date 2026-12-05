// Ported from GATK 4.6.2.0 IntervalUtils.java, GenomeLocParser.java and IntervalArgumentCollection.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// BED parsing follows htsjdk 4.2.0 BEDCodec.java (MIT).
//! `-L` interval parsing and merging as GATK resolves it for a tool (`GATKTool.initializeIntervals`):
//! set rule UNION, merging rule ALL, padding 0, validated against the reference dictionary.

use crate::HcError;
use std::cmp::Ordering;
use std::path::Path;

/// 1-based closed interval; `contig` is the index in the reference sequence dictionary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Interval {
    pub contig: usize,
    pub start: i32,
    pub end: i32,
}

impl Interval {
    fn key(&self) -> (usize, i32, i32) {
        (self.contig, self.start, self.end)
    }
}

impl PartialOrd for Interval {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Interval {
    /// GenomeLoc ordering: contig index, then start, then end.
    fn cmp(&self, other: &Self) -> Ordering {
        self.key().cmp(&other.key())
    }
}

fn err(msg: String) -> HcError {
    HcError::Interval(msg)
}

/// No `-L`: every contig in full (`GenomeLocSortedSet.createSetFromSequenceDictionary`).
pub fn whole_contigs(dict: &[(String, u64)]) -> Vec<Interval> {
    dict.iter()
        .enumerate()
        .map(|(contig, (_, len))| Interval {
            contig,
            start: 1,
            end: *len as i32,
        })
        .collect()
}

/// GenomeLocParser.validateGenomeLoc with mustBeOnReference = true.
fn create(
    dict: &[(String, u64)],
    contig: usize,
    start: i32,
    end: i32,
    what: &str,
) -> Result<Interval, HcError> {
    let (name, len) = &dict[contig];
    let bad = |m: String| {
        err(format!(
            "{what}: Parameters to GenomeLocParser are incorrect:{m}"
        ))
    };
    if end < start {
        return Err(bad(format!(
            "The stop position {end} is less than start {start} in contig {name}"
        )));
    }
    if start < 1 {
        return Err(bad(format!("The start position {start} is less than 1")));
    }
    if end < 1 {
        return Err(bad(format!("The stop position {end} is less than 1")));
    }
    if i64::from(start) > *len as i64 || i64::from(end) > *len as i64 {
        return Err(bad(format!(
            "The genome loc coordinates {start}-{end} exceed the contig size ({len})"
        )));
    }
    Ok(Interval { contig, start, end })
}

fn contig_index(dict: &[(String, u64)], name: &str) -> Option<usize> {
    dict.iter().position(|(n, _)| n == name)
}

/// Java `Integer.parseInt` after `SimpleInterval.parsePositionThrowOnFailure` (commas stripped).
fn parse_position(s: &str) -> Option<i32> {
    s.replace(',', "").parse::<i32>().ok()
}

/// `GenomeLocParser.parseGenomeLoc` + `IntervalUtils.getResolvedIntervals`: `contig`,
/// `contig:start`, `contig:start-end`, `contig:start+`; the whole string is tried as a contig name
/// first and the text before the last colon second; two readings is an ambiguity error.
fn parse_literal(dict: &[(String, u64)], raw: &str) -> Result<Interval, HcError> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(err("intervalQueryString should not be empty".to_string()));
    }
    if s.eq_ignore_ascii_case("unmapped") {
        return Err(err(format!(
            "{s}: unmapped reads are not supported as an interval"
        )));
    }
    let mut resolved: Vec<Interval> = Vec::new();
    if let Some(c) = contig_index(dict, s) {
        resolved.push(Interval {
            contig: c,
            start: 1,
            end: dict[c].1 as i32,
        });
    }
    if let Some(colon) = s.rfind(':') {
        if let Some(c) = contig_index(dict, &s[..colon]) {
            let tail = &s[colon + 1..];
            let dash = s.rfind('-');
            let parsed: Option<(i32, i32)> = if let Some(t) = tail.strip_suffix('+') {
                parse_position(t).map(|a| (a, dict[c].1 as i32))
            } else if dash.is_some_and(|d| d > colon) {
                let d = dash.unwrap();
                match (
                    parse_position(&s[colon + 1..d]),
                    parse_position(&s[d + 1..]),
                ) {
                    (Some(a), Some(b)) => Some((a, b)),
                    _ => None,
                }
            } else {
                parse_position(tail).map(|a| (a, a))
            };
            match parsed {
                Some((a, b)) => {
                    // SimpleInterval.isValid: start > 0, end >= start
                    if a > 0 && b >= a {
                        resolved.push(Interval {
                            contig: c,
                            start: a,
                            end: b,
                        });
                    } else if resolved.is_empty() {
                        return Err(err(format!(
                            "Failed to parse Genome Location string: {s}: Invalid interval. Contig:{} start:{a} end:{b}",
                            dict[c].0
                        )));
                    }
                }
                None => {
                    if resolved.is_empty() {
                        return Err(err(format!(
                            "Failed to parse Genome Location string: {s}: bad start or end position"
                        )));
                    }
                    // else: whole-contig reading kept (GATK warns)
                }
            }
        }
    }
    match resolved.len() {
        0 => Err(err(format!(
            "Contig '{s}' does not match any contig in the sequence dictionary derived from the reference; are you sure you are using the correct reference fasta file?"
        ))),
        1 => {
            let i = resolved[0];
            create(dict, i.contig, i.start, i.end, s)
        }
        _ => Err(err(format!(
            "The interval string \"{s}\" is ambiguous: it matches more than one contig in the dictionary"
        ))),
    }
}

fn read(path: &Path) -> Result<String, HcError> {
    std::fs::read_to_string(path).map_err(|source| HcError::Io {
        path: path.to_path_buf(),
        source,
    })
}

/// `IntervalUtils.gatkIntervalFileToList`: one interval per non-blank line; an empty file is an error.
fn parse_text_file(dict: &[(String, u64)], path: &Path) -> Result<Vec<Interval>, HcError> {
    let text = read(path)?;
    let mut out = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if !t.is_empty() {
            out.push(parse_literal(dict, t)?);
        }
    }
    if out.is_empty() {
        return Err(err(format!(
            "File {} is malformed: It contains no intervals.",
            path.display()
        )));
    }
    Ok(out)
}

fn parse_java_int(s: &str, path: &Path, line: &str) -> Result<i32, HcError> {
    s.parse::<i32>().map_err(|_| {
        err(format!(
            "File {} is malformed: Failure while loading intervals from file (bad number {s:?} in line {line:?})",
            path.display()
        ))
    })
}

/// BED via htsjdk `BEDCodec` (start offset ONE): `#`/`track`/`browser` and blank lines skipped,
/// delimiters are each tab or each run of spaces, fewer than 2 columns skipped, 2 columns is a
/// single base. An empty BED gives no intervals (no error in GATK).
fn parse_bed(dict: &[(String, u64)], path: &Path) -> Result<Vec<Interval>, HcError> {
    let text = read(path)?;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let tokens = split_bed(line);
        if tokens.len() < 2 {
            continue;
        }
        let start = parse_java_int(tokens[1], path, line)?.wrapping_add(1);
        let end = if tokens.len() > 2 {
            parse_java_int(tokens[2], path, line)?
        } else {
            start
        };
        let c = contig_index(dict, tokens[0]).ok_or_else(|| {
            err(format!(
                "Badly formed genome unclippedLoc: Contig {} given as location, but this contig isn't present in the Fasta sequence dictionary",
                tokens[0]
            ))
        })?;
        out.push(create(dict, c, start, end, tokens[0])?);
    }
    Ok(out)
}

/// Split on `\t|( +)` keeping empty fields (Java `Pattern.split(line, -1)`).
fn split_bed(line: &str) -> Vec<&str> {
    let b = line.as_bytes();
    let mut out = Vec::new();
    let (mut i, mut from) = (0, 0);
    while i < b.len() {
        if b[i] == b'\t' {
            out.push(&line[from..i]);
            i += 1;
            from = i;
        } else if b[i] == b' ' {
            out.push(&line[from..i]);
            while i < b.len() && b[i] == b' ' {
                i += 1;
            }
            from = i;
        } else {
            i += 1;
        }
    }
    out.push(&line[from..]);
    out
}

/// Picard `.interval_list` (via the Picard codec in GATK): `@` header lines ignored, rows are
/// `contig start end [strand name]`, 1-based closed.
fn parse_picard(dict: &[(String, u64)], path: &Path) -> Result<Vec<Interval>, HcError> {
    let text = read(path)?;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() || line.starts_with('@') {
            continue;
        }
        let tokens: Vec<&str> = line.split('\t').collect();
        if tokens.len() < 3 {
            return Err(err(format!(
                "File {} is malformed: interval list row needs contig, start, end: {line:?}",
                path.display()
            )));
        }
        let start = parse_java_int(tokens[1], path, line)?;
        let end = parse_java_int(tokens[2], path, line)?;
        let c = contig_index(dict, tokens[0]).ok_or_else(|| {
            err(format!(
                "Badly formed genome unclippedLoc: Contig {} given as location, but this contig isn't present in the Fasta sequence dictionary",
                tokens[0]
            ))
        })?;
        out.push(create(dict, c, start, end, tokens[0])?);
    }
    Ok(out)
}

/// `IntervalUtils.parseIntervalArguments` for one argument.
fn parse_one(dict: &[(String, u64)], arg: &str) -> Result<Vec<Interval>, HcError> {
    if arg.contains(';') {
        return Err(err(format!(
            "-L {arg}: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead."
        )));
    }
    let lower = arg.to_lowercase();
    let path = Path::new(arg);
    let feature = if lower.ends_with(".bed") {
        Some(parse_bed as fn(&[(String, u64)], &Path) -> Result<Vec<Interval>, HcError>)
    } else if lower.ends_with(".interval_list") {
        Some(parse_picard as _)
    } else if lower.ends_with(".list") || lower.ends_with(".intervals") {
        Some(parse_text_file as _)
    } else {
        None
    };
    if let Some(f) = feature {
        if !path.exists() {
            return Err(err(format!(
                "Could not read input file {arg}: The interval file does not exist."
            )));
        }
        return f(dict, path);
    }
    if path.exists() {
        return Err(err(format!(
            "Could not read input file {arg}: The file exists, but is not a supported interval file (.bed, .interval_list, .list, .intervals). If it is not supposed to be a file, move or rename it."
        )));
    }
    Ok(vec![parse_literal(dict, arg)?])
}

/// Sort and merge overlapping and abutting intervals (`IntervalMergingRule.ALL`).
fn sort_and_merge(mut v: Vec<Interval>) -> Vec<Interval> {
    v.sort();
    let mut out: Vec<Interval> = Vec::with_capacity(v.len());
    for i in v {
        match out.last_mut() {
            Some(l) if l.contig == i.contig && i64::from(i.start) <= i64::from(l.end) + 1 => {
                l.end = l.end.max(i.end);
            }
            _ => out.push(i),
        }
    }
    out
}

/// Resolve `-L` arguments as GATK does for a walker: union of every argument, abutting intervals
/// merged, sorted in dictionary order. Each argument is a file (`.bed`, `.interval_list`,
/// `.list`/`.intervals`) or a literal interval string.
pub fn parse_intervals(args: &[String], dict: &[(String, u64)]) -> Result<Vec<Interval>, HcError> {
    let mut all = Vec::new();
    for a in args {
        all.extend(parse_one(dict, a)?);
    }
    Ok(sort_and_merge(all))
}

/// Pad each interval by `pad` on both sides, clip to `[1, contig_len]`, then merge overlapping and
/// abutting results. The input is on one contig.
pub fn padded(intervals_on_contig: &[Interval], pad: i32, contig_len: i32) -> Vec<Interval> {
    let v = intervals_on_contig
        .iter()
        .map(|i| Interval {
            contig: i.contig,
            start: i.start.saturating_sub(pad).max(1),
            end: i.end.saturating_add(pad).min(contig_len),
        })
        .collect();
    sort_and_merge(v)
}
