//! `--flow-mode ADVANCED` at `--sample-ploidy 1` with allele filtering, where GATK 4.6.2.0 stops
//! in `AlleleFilteringHC` and rgatk runs the filtering's RPL genotyping at ploidy 2
//! (`rpl_ploidy`) and everything else at ploidy 1, with its `##rgatkNote=<ID=FlowModePloidy1,...>`
//! header line. There is no GATK truth for it, so these are indirect checks:
//!
//! - `flow_ploidy1_runs_with_note`: `flow_basic.p1` and `flow_weak.p1` (`flow_weak` at ploidy 1)
//!   run at 1, 2, 3 and 8 threads with the same bytes and exactly one note, between the last
//!   `##contig` and `##source` (and still there with `--add-output-vcf-command-line false`); their
//!   records pass [`haploid_record_checks`] against GATK's ploidy-2 goldens, with every region's
//!   filter digest (`flow_filter_digest`, from the run's observer) compared. A run that genotyped
//!   the filtering at ploidy 1 would fail as GATK does, and this test with it.
//! - `no_note_otherwise`: no note at ploidy 2, without filtering, or in normal mode.
//! - `flow_ploidy1_real_data_checks` (ignored): the same checks on the files
//!   `scripts/gate/hc-flow-ploidy1.sh` writes (`FLOW_P1_VCF`, `FLOW_P2_VCF`, `FLOW_P1_DIGEST`,
//!   `FLOW_P2_DIGEST`: plain-text VCFs and digests). It prints aggregate figures only.
//!
//! And the same in `-ERC GVCF` mode (plan 3c-2), with the wgsextract-cli bands:
//!
//! - `flow_ploidy1_gvcf_runs_with_note`: `flow_basic.g.p1` and `flow_weak.g.p1` at 1, 2, 3 and 8
//!   threads with the same bytes and one note before `##source`; their records pass
//!   [`haploid_gvcf_record_checks`] against GATK's `.g` goldens (ploidy 2), with every digest
//!   region compared.
//! - `no_gvcf_note_otherwise`: no note at ploidy 2, without filtering, or in normal mode.
//! - `haploid_gvcf_checks_catch_broken_records`: each gVCF check fails on a record broken for it.
//! - `flow_ploidy1_gvcf_real_data_checks` (ignored): the checks on the files
//!   `MODE=gvcf scripts/gate/hc-flow-ploidy1.sh` writes (`FLOW_P1_GVCF`, `FLOW_P2_GVCF`,
//!   `FLOW_P1_GVCF_DIGEST`, `FLOW_P2_GVCF_DIGEST`).
//! - `gvcf_digest_out_is_the_observers`: `rgatk-hc-regions -ERC GVCF -GQB …` with
//!   `--flow-filter-digest-out`.

mod common;

use std::collections::{BTreeSet, HashMap};
use std::fs;

use common::flowcases::{
    first_difference, flow_case, flow_golden, flow_gvcf_run_config, flow_run_config, FlowCase,
    PLOIDY1_NOTE,
};
use common::vcfcases::{case as vcf_case, config as vcf_config, gvcf_case};
use rgatk_hc::call_region::flow_filter_digest;
use rgatk_hc::run::{run_haplotype_caller, run_with_observer};
use rgatk_hc::HcRunConfig;

/// One row of a filter digest: `contig \t start \t end \t reads \t haplotypes \t suspicious \t
/// filtered \t events`.
#[derive(Clone, Debug, PartialEq, Eq)]
struct DigestRow {
    contig: String,
    start: i64,
    end: i64,
    reads: String,
    haplotypes: String,
    suspicious: String,
    filtered: String,
    events: BTreeSet<i64>,
}

impl DigestRow {
    fn key(&self) -> (String, i64, i64) {
        (self.contig.clone(), self.start, self.end)
    }

    /// The filter's outcome: what must agree between ploidy 1 and 2 on the same reads.
    fn outcome(&self) -> (&str, &str, &str) {
        (&self.haplotypes, &self.suspicious, &self.filtered)
    }
}

fn parse_digest(text: &str) -> Result<Vec<DigestRow>, String> {
    text.lines()
        .filter(|l| !l.is_empty())
        .enumerate()
        .map(|(i, l)| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != 8 {
                return Err(format!("digest row {}: {} fields, not 8", i + 1, f.len()));
            }
            let int = |s: &str| {
                s.parse::<i64>()
                    .map_err(|e| format!("digest row {}: {s:?}: {e}", i + 1))
            };
            let events = if f[7].is_empty() {
                BTreeSet::new()
            } else {
                f[7].split(',').map(int).collect::<Result<_, _>>()?
            };
            Ok(DigestRow {
                contig: f[0].to_owned(),
                start: int(f[1])?,
                end: int(f[2])?,
                reads: f[3].to_owned(),
                haplotypes: f[4].to_owned(),
                suspicious: f[5].to_owned(),
                filtered: f[6].to_owned(),
                events,
            })
        })
        .collect()
}

/// A VCF record's fields used here.
struct Record<'a> {
    chrom: &'a str,
    pos: i64,
    alt: &'a str,
    alts: usize,
    qual: &'a str,
    info: Vec<(&'a str, Option<&'a str>)>,
    sample: HashMap<&'a str, &'a str>,
}

impl<'a> Record<'a> {
    fn parse(line: &'a str) -> Result<Record<'a>, String> {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 10 {
            return Err(format!("a record with {} fields", f.len()));
        }
        let pos = f[1].parse().map_err(|e| format!("POS {:?}: {e}", f[1]))?;
        let info = f[7]
            .split(';')
            .map(|kv| match kv.split_once('=') {
                Some((k, v)) => (k, Some(v)),
                None => (kv, None),
            })
            .collect();
        let sample = f[8].split(':').zip(f[9].split(':')).collect();
        Ok(Record {
            chrom: f[0],
            pos,
            alt: f[4],
            alts: f[4].split(',').count(),
            qual: f[5],
            info,
            sample,
        })
    }

    fn info(&self, key: &str) -> Option<Option<&'a str>> {
        self.info.iter().find(|(k, _)| *k == key).map(|(_, v)| *v)
    }

    fn label(&self) -> String {
        format!("{}:{}", self.chrom, self.pos)
    }
}

fn vcf_records(vcf: &str) -> Vec<&str> {
    vcf.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect()
}

fn ints(s: &str) -> Result<Vec<i64>, String> {
    s.split(',')
        .map(|v| v.parse::<i64>().map_err(|e| format!("{v:?}: {e}")))
        .collect()
}

/// The genotype checks shared by VCF and gVCF records: GT one allele (an ALT, or with
/// `allow_ref` any allele), PL with one entry per allele and `PL[GT] == 0`, GQ
/// `min(99, smallest other PL)`. Returns the failures and GT's allele, if it is one.
fn genotype_failures(r: &Record<'_>, allow_ref: bool) -> (Vec<String>, Option<usize>) {
    let mut out = Vec::new();
    let at = r.label();
    let n = r.alts + 1;
    let Some(&gt_text) = r.sample.get("GT") else {
        return (vec![format!("{at}: no GT")], None);
    };
    let Ok(gt) = gt_text.parse::<usize>() else {
        return (
            vec![format!("{at}: GT {gt_text:?} is not one allele")],
            None,
        );
    };
    if gt >= n || (gt == 0 && !allow_ref) {
        out.push(format!("{at}: GT {gt} is not one of the {} ALTs", r.alts));
    }
    match r.sample.get("PL").map(|pl| ints(pl)) {
        Some(Ok(pl)) => {
            if pl.len() != n {
                out.push(format!("{at}: {} PL entries for {n} alleles", pl.len()));
            } else if gt < n {
                if pl[gt] != 0 {
                    out.push(format!("{at}: PL[GT] is {}, not 0", pl[gt]));
                }
                let other = (0..n).filter(|&i| i != gt).map(|i| pl[i]).min();
                let want = other.map_or(99, |o| o.min(99));
                match r.sample.get("GQ").map(|g| g.parse::<i64>()) {
                    Some(Ok(gq)) if gq == want => {}
                    gq => out.push(format!("{at}: GQ {gq:?}, not min(99, {other:?})")),
                }
            }
        }
        pl => out.push(format!("{at}: PL {pl:?}")),
    }
    (out, Some(gt))
}

/// The checks of one haploid VCF record: [`genotype_failures`] with GT an ALT, `AN == 1`, AC 1
/// at GT's ALT and 0 at the others, AF equal to AC, QUAL at least 30.
fn haploid_record_failures(r: &Record<'_>) -> Vec<String> {
    let (mut out, gt) = genotype_failures(r, false);
    let Some(gt) = gt else {
        return out;
    };
    let at = r.label();
    let n = r.alts + 1;
    if r.info("AN") != Some(Some("1")) {
        out.push(format!("{at}: AN {:?}, not 1", r.info("AN")));
    }
    let want_ac: Vec<i64> = (1..n).map(|i| i64::from(i == gt)).collect();
    match r.info("AC").flatten().map(ints) {
        Some(Ok(ac)) if ac == want_ac => {}
        ac => out.push(format!("{at}: AC {ac:?}, not {want_ac:?}")),
    }
    let af: Option<Result<Vec<f64>, String>> = r.info("AF").flatten().map(|v| {
        v.split(',')
            .map(|x| x.parse::<f64>().map_err(|e| format!("{x:?}: {e}")))
            .collect()
    });
    match af {
        Some(Ok(af))
            if af.len() == want_ac.len()
                && af.iter().zip(&want_ac).all(|(&f, &c)| f == c as f64) => {}
        af => out.push(format!("{at}: AF {af:?}, not AC {want_ac:?}")),
    }
    match r.qual.parse::<f64>() {
        Ok(q) if q >= 30.0 => {}
        q => out.push(format!("{at}: QUAL {q:?} below 30")),
    }
    out
}

/// The digest row whose span holds the record, if any.
fn region_of<'d>(rows: &'d [DigestRow], r: &Record<'_>) -> Option<&'d DigestRow> {
    rows.iter()
        .find(|d| d.contig == r.chrom && d.start <= r.pos && r.pos <= d.end)
}

/// The checks of a ploidy-1 flow run with allele filtering, against the ploidy-2 run of the same
/// input: every record of `vcf` passes the haploid checks (one allele in GT, `PL[GT] == 0` with
/// one PL per allele, GQ the smallest other PL capped at 99, `AN == 1`, AC one-hot at GT's ALT, AF
/// equal to AC, QUAL at least 30); every POS is an event start of its region in `p1_digest`; and
/// in each region whose digest rows are equal at ploidy 1 and 2, `ASSEMBLED_HAPS`,
/// `FILTERED_HAPS` and `SUSP_NOISY_ADJACENT_TP_VARIANT` equal `p2_vcf`'s at the positions both
/// have. No failures means pass; `info_compared` counts the ploidy-1 records whose three INFO
/// values were compared.
fn haploid_record_checks(
    vcf: &str,
    p2_vcf: &str,
    p1_digest: &str,
    p2_digest: &str,
) -> HaploidChecks {
    haploid_checks_of(
        &vcf_records(vcf),
        &vcf_records(p2_vcf),
        p1_digest,
        p2_digest,
        &haploid_record_failures,
    )
}

/// The checks of [`haploid_record_checks`] and [`haploid_gvcf_record_checks`] on the ploidy-1
/// record lines `p1` (each through `record_failures`, then the digest checks) against the
/// ploidy-2 record lines `p2`.
fn haploid_checks_of(
    p1: &[&str],
    p2: &[&str],
    p1_digest: &str,
    p2_digest: &str,
    record_failures: &dyn Fn(&Record<'_>) -> Vec<String>,
) -> HaploidChecks {
    let mut out = Vec::new();
    let mut info_compared = 0;
    let (p1_rows, p2_rows) = match (parse_digest(p1_digest), parse_digest(p2_digest)) {
        (Ok(a), Ok(b)) => (a, b),
        (a, b) => {
            return HaploidChecks {
                failures: vec![format!("digests: {:?} {:?}", a.err(), b.err())],
                info_compared,
            }
        }
    };
    let p2_by_key: HashMap<_, _> = p2_rows.iter().map(|d| (d.key(), d)).collect();
    let mut p2_records = HashMap::new();
    for line in p2 {
        match Record::parse(line) {
            Ok(r) => {
                p2_records.insert((r.chrom, r.pos), r);
            }
            Err(e) => out.push(format!("p2: {e}")),
        }
    }
    for line in p1 {
        let r = match Record::parse(line) {
            Ok(r) => r,
            Err(e) => {
                out.push(format!("p1: {e}"));
                continue;
            }
        };
        out.extend(record_failures(&r));
        let at = r.label();
        let Some(region) = region_of(&p1_rows, &r) else {
            out.push(format!("{at}: in no region of the ploidy-1 digest"));
            continue;
        };
        if !region.events.contains(&r.pos) {
            out.push(format!("{at}: not an event start of its region's digest"));
        }
        // digest-equal regions: the filter saw the same reads and gave the same outcome
        if p2_by_key.get(&region.key()) != Some(&region) {
            continue;
        }
        let Some(p2) = p2_records.get(&(r.chrom, r.pos)) else {
            continue;
        };
        info_compared += 1;
        for key in [
            "ASSEMBLED_HAPS",
            "FILTERED_HAPS",
            "SUSP_NOISY_ADJACENT_TP_VARIANT",
        ] {
            if r.info(key) != p2.info(key) {
                out.push(format!(
                    "{at}: {key} {:?} at ploidy 1, {:?} at ploidy 2",
                    r.info(key),
                    p2.info(key)
                ));
            }
        }
    }
    HaploidChecks {
        failures: out,
        info_compared,
    }
}

/// The record lines of a gVCF, split into variant records and reference blocks (`END=`).
fn gvcf_split(gvcf: &str) -> (Vec<&str>, Vec<&str>) {
    vcf_records(gvcf).into_iter().partition(|l| {
        !l.split('\t')
            .nth(7)
            .is_some_and(|i| i.split(';').any(|kv| kv.starts_with("END=")))
    })
}

/// The `##GVCFBlock` bands of a gVCF header: `[minGQ, maxGQ)` each.
fn gvcf_bands(gvcf: &str) -> Result<Vec<(i64, i64)>, String> {
    gvcf.lines()
        .take_while(|l| l.starts_with('#'))
        .filter_map(|l| l.strip_prefix("##GVCFBlock"))
        .map(|l| {
            let bound = |key: &str, end: &str| {
                l.split_once(key)
                    .and_then(|(_, v)| v.split_once(end))
                    .and_then(|(v, _)| v.parse::<i64>().ok())
                    .ok_or_else(|| format!("##GVCFBlock{l}: no {key}"))
            };
            Ok((
                bound("minGQ=", "(inclusive)")?,
                bound("maxGQ=", "(exclusive)")?,
            ))
        })
        .collect()
}

/// The checks of one ploidy-1 gVCF variant record: ALT ends with `<NON_REF>`, and
/// [`genotype_failures`] with GT any allele; or GT `.`, GATK's haploid no-call, with one PL per
/// allele, at least two of them 0 (a tie) and GQ 0, as GATK's own ploidy-1 gVCFs have it.
fn gvcf_variant_failures(r: &Record<'_>) -> Vec<String> {
    let at = r.label();
    let mut out = Vec::new();
    if r.alt.rsplit(',').next() != Some("<NON_REF>") {
        out.push(format!("{at}: ALT does not end with <NON_REF>"));
    }
    if r.sample.get("GT") == Some(&".") {
        let pl = r.sample.get("PL").map(|pl| ints(pl));
        let tie = matches!(&pl, Some(Ok(pl)) if pl.len() == r.alts + 1
            && pl.iter().filter(|&&p| p == 0).count() >= 2);
        if !tie || r.sample.get("GQ") != Some(&"0") {
            out.push(format!(
                "{at}: a no-call without tied PLs and GQ 0 ({pl:?}, GQ {:?})",
                r.sample.get("GQ")
            ));
        }
        return out;
    }
    out.extend(genotype_failures(r, true).0);
    out
}

/// The checks of one ploidy-1 reference block: GT `0`, two PLs with `PL[0] == 0`, GQ
/// `min(99, PL[1] - PL[0])` (GATK's `calculateGQFromPLs` of the block's min PLs),
/// `MIN_DP <= DP`, and GQ inside one of the header's `bands`.
fn gvcf_block_failures(r: &Record<'_>, bands: &[(i64, i64)]) -> Vec<String> {
    let at = r.label();
    let mut out = Vec::new();
    if r.sample.get("GT") != Some(&"0") {
        out.push(format!("{at}: block GT {:?}, not 0", r.sample.get("GT")));
    }
    let pl = r.sample.get("PL").map(|pl| ints(pl));
    // GATK's block GQ is calculateGQFromPLs of its min PLs (HomRefBlock), capped at 99
    let want_gq = match &pl {
        Some(Ok(pl)) if pl.len() == 2 && pl[0] == 0 => Some((pl[1] - pl[0]).min(99)),
        pl => {
            out.push(format!("{at}: block PL {pl:?}, not two with PL[0] 0"));
            None
        }
    };
    let int = |key: &str| r.sample.get(key).and_then(|v| v.parse::<i64>().ok());
    if let Some(want) = want_gq {
        if int("GQ") != Some(want) {
            out.push(format!(
                "{at}: block GQ {:?}, not min(99, PL[1] - PL[0]) = {want}",
                int("GQ")
            ));
        }
    }
    match (int("MIN_DP"), int("DP")) {
        (Some(min), Some(dp)) if min <= dp => {}
        (min, dp) => out.push(format!("{at}: block MIN_DP {min:?}, DP {dp:?}")),
    }
    match int("GQ") {
        Some(gq) if bands.iter().any(|&(lo, hi)| lo <= gq && gq < hi) => {}
        gq => out.push(format!("{at}: block GQ {gq:?} in no ##GVCFBlock band")),
    }
    out
}

/// The checks of a ploidy-1 flow gVCF with allele filtering against the ploidy-2 gVCF of the
/// same input (the same bands):
///
/// - every variant record passes [`gvcf_variant_failures`] (ALT ends with `<NON_REF>`; GT one
///   allele, one PL per allele, `PL[GT] == 0`, GQ the smallest other PL capped at 99; or GATK's
///   haploid no-call);
/// - its POS is an event start of its region in `p1_digest`, and in each region whose digest
///   rows are equal at ploidy 1 and 2, `ASSEMBLED_HAPS`, `FILTERED_HAPS` and
///   `SUSP_NOISY_ADJACENT_TP_VARIANT` equal those of `p2_gvcf`'s variant record at the same
///   position (as [`haploid_record_checks`] does);
/// - every block passes [`gvcf_block_failures`] (GT `0`, two PLs with `PL[0] == 0`, GQ
///   `min(99, PL[1] - PL[0])`, `MIN_DP <= DP`, GQ inside one of the header's `##GVCFBlock`
///   bands).
///
/// No failures means pass; `info_compared` counts the ploidy-1 variant records whose three INFO
/// values were compared.
fn haploid_gvcf_record_checks(
    gvcf: &str,
    p2_gvcf: &str,
    p1_digest: &str,
    p2_digest: &str,
) -> HaploidChecks {
    let (variants, blocks) = gvcf_split(gvcf);
    let (p2_variants, _) = gvcf_split(p2_gvcf);
    let mut checks = haploid_checks_of(
        &variants,
        &p2_variants,
        p1_digest,
        p2_digest,
        &gvcf_variant_failures,
    );
    let bands = match gvcf_bands(gvcf) {
        Ok(b) if !b.is_empty() => b,
        Ok(_) => {
            checks.failures.push("no ##GVCFBlock lines".to_owned());
            return checks;
        }
        Err(e) => {
            checks.failures.push(e);
            return checks;
        }
    };
    for line in blocks {
        match Record::parse(line) {
            Ok(r) => checks.failures.extend(gvcf_block_failures(&r, &bands)),
            Err(e) => checks.failures.push(format!("p1 block: {e}")),
        }
    }
    checks
}

/// What [`haploid_record_checks`] and [`haploid_gvcf_record_checks`] found.
struct HaploidChecks {
    /// Empty means pass.
    failures: Vec<String>,
    /// The ploidy-1 records whose `ASSEMBLED_HAPS`, `FILTERED_HAPS` and
    /// `SUSP_NOISY_ADJACENT_TP_VARIANT` were compared with the ploidy-2 run's.
    info_compared: usize,
}

/// The filter equivalence of two digests: the ploidy-1 rows that have a ploidy-2 row of the same
/// span with the same `reads`, how many ploidy-1 rows there are, and those compared rows whose
/// `haplotypes`, `suspicious` or `filtered` differ.
fn filter_equivalence(p1_digest: &str, p2_digest: &str) -> (usize, usize, Vec<String>) {
    let (p1, p2) = match (parse_digest(p1_digest), parse_digest(p2_digest)) {
        (Ok(a), Ok(b)) => (a, b),
        (a, b) => return (0, 0, vec![format!("digests: {:?} {:?}", a.err(), b.err())]),
    };
    let p2_by_key: HashMap<_, _> = p2.iter().map(|d| (d.key(), d)).collect();
    let mut compared = 0;
    let mut differ = Vec::new();
    for d in &p1 {
        let Some(other) = p2_by_key.get(&d.key()).filter(|o| o.reads == d.reads) else {
            continue;
        };
        compared += 1;
        if d.outcome() != other.outcome() {
            differ.push(format!(
                "{}:{}-{}: filter outcome {:?} at ploidy 1, {:?} at ploidy 2",
                d.contig,
                d.start,
                d.end,
                d.outcome(),
                other.outcome()
            ));
        }
    }
    (compared, p1.len(), differ)
}

/// `config`'s run through `run_with_observer` with `flow_filter_digest` in the observer: the
/// output bytes and the digest text.
fn digest_run(config: &HcRunConfig) -> (Vec<u8>, String) {
    let cfg = config.flow.expect("a flow run");
    let ploidy = config.ploidy;
    let names: Vec<String> = rgatk_common::reference::open(&config.reference)
        .expect("the reference")
        .dictionary()
        .into_iter()
        .map(|(n, _)| n)
        .collect();
    let mut rows = String::new();
    run_with_observer(config, &mut |region, header| {
        if let Some(d) = flow_filter_digest(region, header, &names, ploidy, &cfg)? {
            rows.push_str(&d.row(&names[d.contig]));
            rows.push('\n');
        }
        Ok(())
    })
    .unwrap_or_else(|e| panic!("{}: digest run: {e}", config.output.display()));
    (fs::read(&config.output).unwrap(), rows)
}

fn lines(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf).unwrap().lines().collect()
}

/// The note's checks on one output: exactly one note line, right after the last `##contig`,
/// followed by `##source` when `with_source`.
fn note_failures(name: &str, vcf: &[u8], with_source: bool) -> Vec<String> {
    let lines = lines(vcf);
    let notes: Vec<usize> = (0..lines.len())
        .filter(|&i| lines[i].starts_with("##rgatkNote="))
        .collect();
    let [at] = notes[..] else {
        return vec![format!("{name}: {} note lines, not 1", notes.len())];
    };
    let mut out = Vec::new();
    if lines[at] != PLOIDY1_NOTE {
        out.push(format!("{name}: note {:?}", lines[at]));
    }
    let last_contig = lines.iter().rposition(|l| l.starts_with("##contig="));
    if last_contig.map(|c| c + 1) != Some(at) {
        out.push(format!(
            "{name}: the note is not right after the last ##contig"
        ));
    }
    let source = lines.iter().position(|l| l.starts_with("##source="));
    match (with_source, source) {
        (true, Some(s)) if s == at + 1 => {}
        (false, None) => {}
        (_, s) => out.push(format!("{name}: ##source at {s:?}, note at {at}")),
    }
    out
}

/// A synthetic case at ploidy 1 with allele filtering, its ploidy-2 counterpart (an `ok` row
/// with a GATK golden), and how many of its ploidy-1 records [`haploid_record_checks`] compares
/// the INFO values of (each case has one record at ploidy 1, at a site of the ploidy-2 golden).
fn p1_cases() -> Vec<(FlowCase, &'static str, usize)> {
    let basic = flow_case("flow_basic.p1");
    assert_eq!(basic.ploidy, 1);
    let mut weak = flow_case("flow_weak");
    weak.name = "flow_weak.p1".to_owned();
    weak.ploidy = 1;
    vec![(basic, "flow_basic", 1), (weak, "flow_weak", 1)]
}

#[test]
fn flow_ploidy1_runs_with_note() {
    let dir = tempfile::tempdir().unwrap();
    let mut failures = Vec::new();
    for (case, p2_name, info_compared) in p1_cases() {
        // the real region stage (call_region_in): a run that genotyped the filtering at ploidy 1
        // fails here, as GATK does ("Index 2 out of bounds for length 2")
        let mut first: Option<Vec<u8>> = None;
        for threads in [1, 2, 3, 8] {
            let config = flow_run_config(&case, dir.path(), "vcf", threads);
            let name = format!("{} ({threads} threads)", case.name);
            if let Err(e) = run_haplotype_caller(&config) {
                failures.push(format!("{name}: the run failed: {e}"));
                continue;
            }
            let ours = fs::read(&config.output).unwrap();
            failures.extend(note_failures(&name, &ours, true));
            let first = first.get_or_insert_with(|| ours.clone());
            if ours != *first {
                failures.push(format!(
                    "{name}: output differs from 1 thread's at {}",
                    first_difference(first, &ours)
                ));
            }
        }
        let Some(p1_vcf) = first else {
            continue;
        };

        // --add-output-vcf-command-line false: no ##source, the note stays
        let mut config = flow_run_config(&case, dir.path(), "nocl.vcf", 1);
        config.add_output_vcf_command_line = false;
        match run_haplotype_caller(&config) {
            Ok(_) => {
                let ours = fs::read(&config.output).unwrap();
                let name = format!("{} (no command line)", case.name);
                failures.extend(note_failures(&name, &ours, false));
                if common::flowcases::records(&ours) != common::flowcases::records(&p1_vcf) {
                    failures.push(format!("{name}: records differ"));
                }
            }
            Err(e) => failures.push(format!("{}: no command line: {e}", case.name)),
        }

        // the digests, from the runs' observer (which changes no output)
        let p1_config = flow_run_config(&case, dir.path(), "digest.vcf", 1);
        let (p1_observed, p1_digest) = digest_run(&p1_config);
        if p1_observed != p1_vcf {
            failures.push(format!("{}: the digest run's output differs", case.name));
        }
        let p2_case = flow_case(p2_name);
        let p2_config = flow_run_config(&p2_case, dir.path(), "digest.vcf", 1);
        let (p2_observed, p2_digest) = digest_run(&p2_config);
        let p2_vcf = flow_golden(p2_name, "vcf");
        if p2_observed != p2_vcf {
            failures.push(format!("{p2_name}: the digest run's VCF is not GATK's"));
        }

        let p1_text = String::from_utf8(p1_vcf).unwrap();
        let p2_text = String::from_utf8(p2_vcf).unwrap();
        if vcf_records(&p1_text).is_empty() {
            failures.push(format!("{}: no records", case.name));
        }
        let checks = haploid_record_checks(&p1_text, &p2_text, &p1_digest, &p2_digest);
        failures.extend(
            checks
                .failures
                .into_iter()
                .map(|f| format!("{}: {f}", case.name)),
        );
        if checks.info_compared != info_compared {
            failures.push(format!(
                "{}: INFO values compared on {} records, not {info_compared}",
                case.name, checks.info_compared
            ));
        }
        // no downsampling in the synthetic data: every region is compared
        let (compared, total, differ) = filter_equivalence(&p1_digest, &p2_digest);
        failures.extend(differ.into_iter().map(|f| format!("{}: {f}", case.name)));
        if total == 0 || compared != total {
            failures.push(format!(
                "{}: {compared} of {total} digest regions compared, not all",
                case.name
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn no_note_otherwise() {
    let dir = tempfile::tempdir().unwrap();
    let mut configs: Vec<(String, HcRunConfig)> = ["flow_basic", "flow_basic.p1nf"]
        .into_iter()
        .map(|name| {
            let config = flow_run_config(&flow_case(name), dir.path(), "vcf", 1);
            (name.to_owned(), config)
        })
        .collect();
    let normal = vcf_case("haploid.p1");
    assert_eq!(normal.ploidy, 1);
    configs.push((
        "haploid.p1 (normal mode)".to_owned(),
        vcf_config(&normal, dir.path(), 1),
    ));
    for (name, config) in configs {
        run_haplotype_caller(&config).unwrap_or_else(|e| panic!("{name}: {e}"));
        let ours = fs::read(&config.output).unwrap();
        assert!(
            !lines(&ours).iter().any(|l| l.starts_with("##rgatkNote=")),
            "{name}: has a note"
        );
    }
}

fn env_text(var: &str) -> String {
    let path = std::env::var(var).unwrap_or_else(|_| panic!("{var} is not set"));
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("{var}={path}: {e}"))
}

/// The checks on real data (`scripts/gate/hc-flow-ploidy1.sh` sets the paths). Prints aggregate
/// figures only; on failure the messages go to the script's log under `data/`.
#[test]
#[ignore = "real data: run by scripts/gate/hc-flow-ploidy1.sh"]
fn flow_ploidy1_real_data_checks() {
    let (p1_vcf, p2_vcf) = (env_text("FLOW_P1_VCF"), env_text("FLOW_P2_VCF"));
    let (p1_digest, p2_digest) = (env_text("FLOW_P1_DIGEST"), env_text("FLOW_P2_DIGEST"));
    let HaploidChecks {
        failures,
        info_compared,
    } = haploid_record_checks(&p1_vcf, &p2_vcf, &p1_digest, &p2_digest);
    let (compared, total, differ) = filter_equivalence(&p1_digest, &p2_digest);
    let records = vcf_records(&p1_vcf).len();
    println!(
        "flow_ploidy1: {records} ploidy-1 records checked, {} failures; INFO values compared on \
{info_compared} records; digest regions compared {compared} of {total}, {} filter outcomes differ",
        failures.len(),
        differ.len()
    );
    assert!(records > 0, "no ploidy-1 records");
    assert!(info_compared > 0, "no record's INFO values compared");
    assert!(total > 0, "an empty ploidy-1 digest");
    assert!(
        failures.is_empty() && differ.is_empty(),
        "{}",
        failures
            .iter()
            .chain(&differ)
            .take(50)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

/// `rgatk-hc-regions -O … --flow-filter-digest-out` writes the observer's digest and the run's
/// VCF, at ploidy 1 and 2; it needs one thread, `-O` and flow mode.
#[test]
fn digest_out_is_the_observers() {
    use std::process::Command;
    let dir = tempfile::tempdir().unwrap();
    let case = flow_case("flow_weak");
    let reference = common::vcfcases::root()
        .join("tests/fixtures/hc")
        .join(&case.reference);
    let input = common::flowcases::flow_input(&case);
    for ploidy in [1, 2] {
        let mut config = flow_run_config(&case, dir.path(), &format!("p{ploidy}.vcf"), 1);
        config.ploidy = ploidy;
        let (vcf, digest) = digest_run(&config);
        let (out, tsv) = (
            dir.path().join(format!("bin.p{ploidy}.vcf")),
            dir.path().join(format!("bin.p{ploidy}.tsv")),
        );
        let o = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"))
            .arg("-R")
            .arg(&reference)
            .arg("-I")
            .arg(&input)
            .args([
                "--sample-ploidy",
                &ploidy.to_string(),
                "--flow-mode",
                "ADVANCED",
            ])
            .arg("-O")
            .arg(&out)
            .arg("--flow-filter-digest-out")
            .arg(&tsv)
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "p{ploidy}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(
            fs::read_to_string(&tsv).unwrap(),
            digest,
            "p{ploidy}: digest"
        );
        assert!(!digest.is_empty(), "p{ploidy}: an empty digest");
        // the tool's header has no ##GATKCommandLine line either way
        assert_eq!(
            common::flowcases::records(&fs::read(&out).unwrap()),
            common::flowcases::records(&vcf),
            "p{ploidy}: records"
        );
    }
    let base = |extra: &[&str]| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"));
        c.arg("-R")
            .arg(&reference)
            .arg("-I")
            .arg(&input)
            .args(extra);
        c.output().unwrap()
    };
    let tsv = dir.path().join("x.tsv");
    let tsv = tsv.to_str().unwrap();
    let vcf = dir.path().join("x.vcf");
    let vcf = vcf.to_str().unwrap();
    for extra in [
        &[
            "--flow-mode",
            "ADVANCED",
            "-O",
            vcf,
            "--threads",
            "2",
            "--flow-filter-digest-out",
            tsv,
        ][..],
        &["--flow-mode", "ADVANCED", "--flow-filter-digest-out", tsv][..],
        &["-O", vcf, "--flow-filter-digest-out", tsv][..],
    ] {
        let o = base(extra);
        assert_eq!(o.status.code(), Some(2), "{extra:?}");
    }
}

/// `filter_equivalence` on hand-made digests: a row whose `reads` differ between the ploidies is
/// skipped (whatever its outcome), a compared row with a different outcome is reported, and a
/// compared row with the same outcome is not.
#[test]
fn filter_equivalence_skips_other_reads_and_reports_outcomes() {
    let p1 = "chrT\t10\t20\taaaa\th1\t\t0\t12\n\
              chrT\t30\t40\tbbbb\th1\t\t0\t\n\
              chrT\t50\t60\tdddd\th4\t55\t1\t55\n";
    let p2 = "chrT\t10\t20\taaaa\th2\t\t0\t12\n\
              chrT\t30\t40\tcccc\th9\t33\t2\t\n\
              chrT\t50\t60\tdddd\th4\t55\t1\t55\n";
    let (compared, total, differ) = filter_equivalence(p1, p2);
    assert_eq!((compared, total), (2, 3));
    assert_eq!(differ.len(), 1, "{differ:?}");
    assert!(differ[0].starts_with("chrT:10-20: "), "{differ:?}");
}

/// Each check of `haploid_record_checks` fails on a record broken for it.
#[test]
fn haploid_checks_catch_broken_records() {
    let dir = tempfile::tempdir().unwrap();
    let mut case = flow_case("flow_weak");
    case.ploidy = 1;
    let config = flow_run_config(&case, dir.path(), "p1.vcf", 1);
    let (p1, p1_digest) = digest_run(&config);
    let p2_config = flow_run_config(&flow_case("flow_weak"), dir.path(), "p2.vcf", 1);
    let (p2, p2_digest) = digest_run(&p2_config);
    let (p1, p2) = (
        String::from_utf8(p1).unwrap(),
        String::from_utf8(p2).unwrap(),
    );
    let checks = haploid_record_checks(&p1, &p2, &p1_digest, &p2_digest);
    assert_eq!(checks.failures, Vec::<String>::new());
    assert_eq!(checks.info_compared, 1);
    let record = vcf_records(&p1)[0].to_owned();
    let f: Vec<&str> = record.split('\t').collect();
    let with = |i: usize, v: &str| {
        let mut g = f.clone();
        g[i] = v;
        p1.replace(&record, &g.join("\t"))
    };
    let info_with = |from: &str, to: &str| with(7, &f[7].replace(from, to));
    let sample_with = |v: &str| with(9, v);
    let pos = f[1].parse::<i64>().unwrap();
    let broken = [
        ("GT two alleles", sample_with("0/1:0,30:30:99:165,0")),
        ("GT the REF", sample_with("0:0,30:30:99:0,165")),
        ("PL count", sample_with("1:0,30:30:99:165,0,7")),
        ("PL[GT]", sample_with("1:0,30:30:99:165,3")),
        ("GQ", sample_with("1:0,30:30:98:165,0")),
        ("AN", info_with("AN=1", "AN=2")),
        ("AC", info_with("AC=1", "AC=0")),
        ("AF", info_with("AF=1.00", "AF=0.500")),
        ("QUAL", with(5, "29.99")),
        ("POS", with(1, &(pos + 1).to_string())),
        (
            "FILTERED_HAPS",
            info_with("FILTERED_HAPS=0", "FILTERED_HAPS=1"),
        ),
        (
            "ASSEMBLED_HAPS",
            info_with("ASSEMBLED_HAPS=2", "ASSEMBLED_HAPS=3"),
        ),
        (
            "SUSP",
            info_with("SOR=", "SUSP_NOISY_ADJACENT_TP_VARIANT;SOR="),
        ),
    ];
    for (what, vcf) in broken {
        assert_ne!(vcf, p1, "{what}: the record was not changed");
        assert!(
            !haploid_record_checks(&vcf, &p2, &p1_digest, &p2_digest)
                .failures
                .is_empty(),
            "{what}: not caught"
        );
    }
}

/// The GVCF rows at ploidy 1 with allele filtering (`gatk-crash` rows: GATK stops), their
/// ploidy-2 counterparts (`ok` rows with a GATK `.g.vcf` golden, the same bands), and how many
/// of their ploidy-1 variant records [`haploid_gvcf_record_checks`] compares the INFO values of.
fn p1_gvcf_cases() -> Vec<(FlowCase, &'static str, usize)> {
    let cases = vec![
        (flow_case("flow_basic.g.p1"), "flow_basic.g", 5),
        (flow_case("flow_weak.g.p1"), "flow_weak.g", 2),
    ];
    for (case, _, _) in &cases {
        assert_eq!(case.ploidy, 1, "{}", case.name);
        assert!(case.expect.starts_with("gatk-crash:"), "{}", case.name);
    }
    cases
}

#[test]
fn flow_ploidy1_gvcf_runs_with_note() {
    let dir = tempfile::tempdir().unwrap();
    let mut failures = Vec::new();
    for (case, p2_name, info_compared) in p1_gvcf_cases() {
        let mut first: Option<Vec<u8>> = None;
        for threads in [1, 2, 3, 8] {
            let config = flow_gvcf_run_config(&case, dir.path(), "g.vcf", threads);
            let name = format!("{} ({threads} threads)", case.name);
            if let Err(e) = run_haplotype_caller(&config) {
                failures.push(format!("{name}: the run failed: {e}"));
                continue;
            }
            let ours = fs::read(&config.output).unwrap();
            failures.extend(note_failures(&name, &ours, true));
            let first = first.get_or_insert_with(|| ours.clone());
            if ours != *first {
                failures.push(format!(
                    "{name}: output differs from 1 thread's at {}",
                    first_difference(first, &ours)
                ));
            }
        }
        let Some(p1_gvcf) = first else {
            continue;
        };

        // the digests, from the runs' observer (which changes no output)
        let p1_config = flow_gvcf_run_config(&case, dir.path(), "digest.g.vcf", 1);
        let (p1_observed, p1_digest) = digest_run(&p1_config);
        if p1_observed != p1_gvcf {
            failures.push(format!("{}: the digest run's output differs", case.name));
        }
        let p2_case = flow_case(p2_name);
        let p2_config = flow_gvcf_run_config(&p2_case, dir.path(), "digest.g.vcf", 1);
        let (p2_observed, p2_digest) = digest_run(&p2_config);
        let p2_gvcf = flow_golden(p2_name, "g.vcf");
        if p2_observed != p2_gvcf {
            failures.push(format!("{p2_name}: the digest run's gVCF is not GATK's"));
        }

        let p1_text = String::from_utf8(p1_gvcf).unwrap();
        let p2_text = String::from_utf8(p2_gvcf).unwrap();
        let (variants, blocks) = gvcf_split(&p1_text);
        if variants.is_empty() || blocks.is_empty() {
            failures.push(format!(
                "{}: {} variant records, {} blocks",
                case.name,
                variants.len(),
                blocks.len()
            ));
        }
        let checks = haploid_gvcf_record_checks(&p1_text, &p2_text, &p1_digest, &p2_digest);
        failures.extend(
            checks
                .failures
                .into_iter()
                .map(|f| format!("{}: {f}", case.name)),
        );
        if checks.info_compared != info_compared {
            failures.push(format!(
                "{}: INFO values compared on {} records, not {info_compared}",
                case.name, checks.info_compared
            ));
        }
        // no downsampling in the synthetic data: every region is compared
        let (compared, total, differ) = filter_equivalence(&p1_digest, &p2_digest);
        failures.extend(differ.into_iter().map(|f| format!("{}: {f}", case.name)));
        if total == 0 || compared != total {
            failures.push(format!(
                "{}: {compared} of {total} digest regions compared, not all",
                case.name
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn no_gvcf_note_otherwise() {
    let dir = tempfile::tempdir().unwrap();
    let mut configs: Vec<(String, HcRunConfig)> = ["flow_basic.g", "flow_basic.g.p1nf"]
        .into_iter()
        .map(|name| {
            let config = flow_gvcf_run_config(&flow_case(name), dir.path(), "g.vcf", 1);
            (name.to_owned(), config)
        })
        .collect();
    for name in ["refm_haploid.p1", "adaptor.p1"] {
        let normal = gvcf_case(name);
        assert_eq!(normal.ploidy, 1, "{name}");
        let config = vcf_config(&normal, dir.path(), 1);
        assert!(config.gvcf.is_some(), "{name}: not a GVCF run");
        configs.push((format!("{name} (normal mode)"), config));
    }
    for (name, config) in configs {
        run_haplotype_caller(&config).unwrap_or_else(|e| panic!("{name}: {e}"));
        let ours = fs::read(&config.output).unwrap();
        assert!(
            !lines(&ours).iter().any(|l| l.starts_with("##rgatkNote=")),
            "{name}: has a note"
        );
    }
}

/// `line` with the sample's `key` set to `value` (the FORMAT key must be there).
fn with_sample(line: &str, key: &str, value: &str) -> String {
    let mut f: Vec<String> = line.split('\t').map(str::to_owned).collect();
    let at = f[8]
        .split(':')
        .position(|k| k == key)
        .unwrap_or_else(|| panic!("no {key} in {}", f[8]));
    let mut sample: Vec<&str> = f[9].split(':').collect();
    sample[at] = value;
    f[9] = sample.join(":");
    f.join("\t")
}

/// `line` with field `i` set to `value`.
fn with_field(line: &str, i: usize, value: &str) -> String {
    let mut f: Vec<&str> = line.split('\t').collect();
    f[i] = value;
    f.join("\t")
}

/// Each check of `haploid_gvcf_record_checks` fails on a record broken for it.
#[test]
fn haploid_gvcf_checks_catch_broken_records() {
    let dir = tempfile::tempdir().unwrap();
    let case = flow_case("flow_weak.g.p1");
    let (p1, p1_digest) = digest_run(&flow_gvcf_run_config(&case, dir.path(), "p1.g.vcf", 1));
    let p2_case = flow_case("flow_weak.g");
    let (p2, p2_digest) = digest_run(&flow_gvcf_run_config(&p2_case, dir.path(), "p2.g.vcf", 1));
    let (p1, p2) = (
        String::from_utf8(p1).unwrap(),
        String::from_utf8(p2).unwrap(),
    );
    let checks = haploid_gvcf_record_checks(&p1, &p2, &p1_digest, &p2_digest);
    assert_eq!(checks.failures, Vec::<String>::new());
    assert_eq!(checks.info_compared, 2);
    let (variants, blocks) = gvcf_split(&p1);
    // a variant record whose INFO values are compared (FILTERED_HAPS set) and a block
    let variant = variants
        .iter()
        .find(|l| l.contains("FILTERED_HAPS="))
        .expect("a variant record with FILTERED_HAPS")
        .to_string();
    let block = blocks[0].to_string();
    let vr = Record::parse(&variant).unwrap();
    let gt: usize = vr.sample["GT"].parse().unwrap();
    assert!(gt > 0, "the variant record's GT is the REF");
    let pl = ints(vr.sample["PL"]).unwrap();
    let alts: Vec<&str> = vr.alt.split(',').collect();
    assert_eq!(alts.last(), Some(&"<NON_REF>"));
    let other_alts = alts[..alts.len() - 1].join(",");
    let shifted_pl = {
        let mut p = pl.clone();
        p[gt] = 5;
        p.iter().map(i64::to_string).collect::<Vec<_>>().join(",")
    };
    let gq: i64 = vr.sample["GQ"].parse().unwrap();
    let assembled = vr.info("ASSEMBLED_HAPS").flatten().unwrap();
    let br = Record::parse(&block).unwrap();
    let dp: i64 = br.sample["DP"].parse().unwrap();
    let pos = vr.pos;
    // another GQ inside the block's own band
    let block_gq: i64 = br.sample["GQ"].parse().unwrap();
    let in_band_gq = gvcf_bands(&p1)
        .unwrap()
        .into_iter()
        .find(|&(lo, hi)| lo <= block_gq && block_gq < hi)
        .map(|(lo, hi)| {
            if block_gq + 1 < hi {
                block_gq + 1
            } else {
                lo.max(block_gq - 1)
            }
        })
        .expect("the block's band")
        .to_string();
    assert_ne!(in_band_gq, block_gq.to_string(), "a one-value band");
    let broken: Vec<(&str, &str, String)> = vec![
        (
            "GT two alleles",
            &variant,
            with_sample(&variant, "GT", &format!("0/{gt}")),
        ),
        (
            "GT no allele index",
            &variant,
            with_sample(&variant, "GT", "x"),
        ),
        (
            "GT past the alleles",
            &variant,
            with_sample(&variant, "GT", &alts.len().to_string()),
        ),
        (
            "no <NON_REF>",
            &variant,
            with_field(&variant, 4, &format!("{other_alts},A")),
        ),
        (
            "PL count",
            &variant,
            with_sample(&variant, "PL", &format!("{},7", vr.sample["PL"])),
        ),
        ("PL[GT]", &variant, with_sample(&variant, "PL", &shifted_pl)),
        (
            "GQ",
            &variant,
            with_sample(&variant, "GQ", &(gq + 1).to_string()),
        ),
        (
            "POS",
            &variant,
            with_field(&variant, 1, &(pos + 1).to_string()),
        ),
        (
            "ASSEMBLED_HAPS",
            &variant,
            variant.replace(
                &format!("ASSEMBLED_HAPS={assembled}"),
                &format!("ASSEMBLED_HAPS={}", assembled.parse::<i64>().unwrap() + 1),
            ),
        ),
        ("block GT", &block, with_sample(&block, "GT", "0/0")),
        (
            "block three PLs",
            &block,
            with_sample(&block, "PL", &format!("{},9", br.sample["PL"])),
        ),
        ("block PL[0]", &block, with_sample(&block, "PL", "3,0")),
        (
            "block MIN_DP",
            &block,
            with_sample(&block, "MIN_DP", &(dp + 1).to_string()),
        ),
        ("block GQ", &block, with_sample(&block, "GQ", "100")),
        (
            "a no-call without a PL tie",
            &variant,
            with_sample(&variant, "GT", "."),
        ),
        (
            "block GQ inside its band",
            &block,
            with_sample(&block, "GQ", &in_band_gq),
        ),
    ];
    // GATK's haploid no-call (GT `.`, two PLs 0, GQ 0) passes
    let tied_pl = {
        let mut p = vec![9; pl.len()];
        p[0] = 0;
        p[gt] = 0;
        p.iter().map(i64::to_string).collect::<Vec<_>>().join(",")
    };
    let no_call = with_sample(
        &with_sample(&with_sample(&variant, "GT", "."), "PL", &tied_pl),
        "GQ",
        "0",
    );
    let checks = haploid_gvcf_record_checks(
        &p1.replacen(&variant, &no_call, 1),
        &p2,
        &p1_digest,
        &p2_digest,
    );
    assert_eq!(checks.failures, Vec::<String>::new(), "a no-call");
    for (what, from, to) in broken {
        assert_ne!(*from, to, "{what}: the record was not changed");
        let gvcf = p1.replacen(from, &to, 1);
        assert_ne!(gvcf, p1, "{what}: the gVCF was not changed");
        assert!(
            !haploid_gvcf_record_checks(&gvcf, &p2, &p1_digest, &p2_digest)
                .failures
                .is_empty(),
            "{what}: not caught"
        );
    }
}

/// The checks on real data in GVCF mode (`MODE=gvcf scripts/gate/hc-flow-ploidy1.sh` sets the
/// paths: plain-text gVCFs and digests). Prints aggregate figures only.
#[test]
#[ignore = "real data: run by MODE=gvcf scripts/gate/hc-flow-ploidy1.sh"]
fn flow_ploidy1_gvcf_real_data_checks() {
    let (p1, p2) = (env_text("FLOW_P1_GVCF"), env_text("FLOW_P2_GVCF"));
    let (p1_digest, p2_digest) = (
        env_text("FLOW_P1_GVCF_DIGEST"),
        env_text("FLOW_P2_GVCF_DIGEST"),
    );
    let HaploidChecks {
        failures,
        info_compared,
    } = haploid_gvcf_record_checks(&p1, &p2, &p1_digest, &p2_digest);
    let (compared, total, differ) = filter_equivalence(&p1_digest, &p2_digest);
    let (variants, blocks) = gvcf_split(&p1);
    println!(
        "flow_ploidy1_gvcf: {} ploidy-1 variant records and {} blocks checked, {} failures; INFO \
values compared on {info_compared} records; digest regions compared {compared} of {total}, {} \
filter outcomes differ",
        variants.len(),
        blocks.len(),
        failures.len(),
        differ.len()
    );
    assert!(!variants.is_empty(), "no ploidy-1 variant records");
    assert!(!blocks.is_empty(), "no ploidy-1 blocks");
    assert!(info_compared > 0, "no record's INFO values compared");
    assert!(total > 0, "an empty ploidy-1 digest");
    assert!(
        failures.is_empty() && differ.is_empty(),
        "{}",
        failures
            .iter()
            .chain(&differ)
            .take(50)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

/// `rgatk-hc-regions -O x.g.vcf -ERC GVCF -GQB …` runs in GVCF mode, and its
/// `--flow-filter-digest-out` is the observer's, at ploidy 1 and 2; `-ERC` takes `GVCF` only,
/// and `-ERC` and `-GQB` need `-O` (`-GQB` also `-ERC GVCF`).
#[test]
fn gvcf_digest_out_is_the_observers() {
    use std::process::Command;
    let dir = tempfile::tempdir().unwrap();
    let base = |extra: &[&str]| {
        let case = flow_case("flow_weak.g");
        let mut c = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"));
        c.arg("-R")
            .arg(
                common::vcfcases::root()
                    .join("tests/fixtures/hc")
                    .join(&case.reference),
            )
            .arg("-I")
            .arg(common::flowcases::flow_input(&case))
            .args(extra);
        c.output().unwrap()
    };
    for name in ["flow_weak.g.p1", "flow_weak.g"] {
        let case = flow_case(name);
        let (gvcf, digest) = digest_run(&flow_gvcf_run_config(&case, dir.path(), "g.vcf", 1));
        let (out, tsv) = (
            dir.path().join(format!("bin.{name}.g.vcf")),
            dir.path().join(format!("bin.{name}.tsv")),
        );
        let (out_s, tsv_s) = (out.to_str().unwrap(), tsv.to_str().unwrap());
        let ploidy = case.ploidy.to_string();
        let o = base(&[
            "--sample-ploidy",
            &ploidy,
            "--flow-mode",
            "ADVANCED",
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
            "-O",
            out_s,
            "--flow-filter-digest-out",
            tsv_s,
        ]);
        assert!(
            o.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(fs::read_to_string(&tsv).unwrap(), digest, "{name}: digest");
        assert!(!digest.is_empty(), "{name}: an empty digest");
        assert_eq!(
            common::flowcases::records(&fs::read(&out).unwrap()),
            common::flowcases::records(&gvcf),
            "{name}: records"
        );
        if case.ploidy == 2 {
            // the golden's records: the bands reached the run
            assert_eq!(
                common::flowcases::records(&fs::read(&out).unwrap()),
                common::flowcases::records(&flow_golden(name, "g.vcf")),
                "{name}: not GATK's records"
            );
        }
    }
    let vcf = dir.path().join("x.g.vcf");
    let vcf = vcf.to_str().unwrap();
    for extra in [
        &["-ERC", "GVCF"][..],
        &["-ERC", "GVCF", "-GQB", "10"][..],
        &["-O", vcf, "-GQB", "10"][..],
        &["-O", vcf, "-ERC", "BP_RESOLUTION"][..],
        &["-O", vcf, "-ERC", "GVCF", "-GQB", "x"][..],
    ] {
        let o = base(extra);
        assert_eq!(o.status.code(), Some(2), "{extra:?}");
    }
}
