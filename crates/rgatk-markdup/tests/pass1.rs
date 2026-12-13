use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};
use rgatk_markdup::args::{FlowArgs, FlowDupStrategy};
use rgatk_markdup::dupsets::generate_duplicate_indexes;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::input::{open_input, InputFormat};
use rgatk_markdup::pass1::{self, Pass1};
use rgatk_markdup::read_ends::ReadEnds;
use rgatk_markdup::sorting::ExternalSorter;
use rgatk_markdup::MarkDupArgs;

fn golden_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/golden/markdup")
}

fn golden(name: &str) -> PathBuf {
    golden_dir().join(name)
}

fn wgse() -> FlowArgs {
    FlowArgs {
        use_end_in_unpaired_reads: true,
        use_unpaired_clipped_end: true,
        unpaired_end_uncertainty: 0,
        ..Default::default()
    }
}

/// Pass-1 arguments: `input`, `flow`, `max_in_ram`, defaults otherwise (outputs unused).
fn pass1_args(input: &Path, flow: &FlowArgs, max_in_ram: usize) -> MarkDupArgs {
    MarkDupArgs {
        flow: flow.clone(),
        max_read_ends_in_ram: max_in_ram,
        ..MarkDupArgs::new(input.to_path_buf(), PathBuf::new(), PathBuf::new())
    }
}

/// Pass 1 over `args.input` (a BAM).
fn build_read_ends(args: &MarkDupArgs) -> Result<Pass1, MarkDupError> {
    pass1::build_read_ends(
        open_input(
            &args.input,
            InputFormat::Bam,
            None,
            rgatk_markdup::threads::Threads::available(),
            &rgatk_markdup::cancel::CancelFlag::new(),
        )?,
        args,
    )
}

fn run(input: &Path, flow: &FlowArgs) -> Result<Pass1, MarkDupError> {
    build_read_ends(&pass1_args(input, flow, 1000))
}

/// Writes SAM text as a BAM in `dir`.
fn sam_to_bam(dir: &Path, name: &str, text: &str) -> PathBuf {
    let mut r = sam::io::Reader::new(text.as_bytes());
    let h = r.read_header().unwrap();
    let p = dir.join(name);
    let mut w = bam::io::Writer::new(std::fs::File::create(&p).unwrap());
    w.write_header(&h).unwrap();
    for rec in r.record_bufs(&h) {
        w.write_alignment_record(&h, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
    p
}

const HDR: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@RG\tID:rg1\tSM:s\tLB:lib1\tFO:TGCA\n@RG\tID:rg2\tSM:s\tLB:lib2\n";

fn sam_line(name: &str, flag: u16, rname: &str, pos: u32, cigar: &str, tags: &str) -> String {
    let mut l =
        format!("{name}\t{flag}\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII");
    if !tags.is_empty() {
        l.push('\t');
        l.push_str(tags);
    }
    l.push('\n');
    l
}

fn fragments(p: Pass1) -> Vec<ReadEnds> {
    p.fragments.map(Result::unwrap).collect()
}

#[test]
fn paired_read_is_rejected() {
    let err = run(&golden("paired_error.sorted.bam"), &wgse())
        .err()
        .expect("paired read must be rejected");
    assert!(matches!(err, MarkDupError::PairedReadInFlowMode { .. }));
    assert_eq!(
        err.to_string(),
        "FLOW_MODE does not support paired reads. offending read: pe_1 1/2 40b aligned to chr1:1000-1039."
    );
}

#[test]
fn stops_at_unmapped_tail() {
    let p = golden("mixed.sorted.bam");
    // index of the first unplaced record, read independently
    let mut r = bam::io::Reader::new(std::fs::File::open(&p).unwrap());
    r.read_header().unwrap();
    let first_unplaced = r
        .records()
        .map(Result::unwrap)
        .position(|rec| rec.flags().is_unmapped() && rec.reference_sequence_id().is_none())
        .unwrap() as u64;
    assert_eq!(first_unplaced, 15);
    let p1 = run(&p, &wgse()).unwrap();
    assert_eq!(p1.records_seen, first_unplaced);
    // primary mapped reads only: m_dup1 m_keep m_nopg m_pair_mu m_preflag m_rdup m_rkeep
    // m_c2_keep m_c2_dup
    let idx: Vec<i64> = fragments(p1)
        .iter()
        .map(|e| e.read1_index_in_file)
        .collect();
    let set: BTreeSet<i64> = idx.into_iter().collect();
    assert_eq!(set, BTreeSet::from([0, 1, 2, 7, 10, 11, 12, 13, 14]));
}

#[test]
fn pg_ids_seen_in_first_seen_order() {
    let p1 = run(&golden("mixed.sorted.bam"), &wgse()).unwrap();
    // pgC only appears after the break (m_u2, m_u4)
    assert_eq!(
        p1.pg_ids_seen,
        vec![Some("pgA".to_string()), Some("pgB".to_string()), None]
    );
}

#[test]
fn pg_of_breaking_record_is_seen() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{HDR}{}{}{}",
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1\tPG:Z:pgA"),
        sam_line("u1", 4, "*", 0, "*", "RG:Z:rg1\tPG:Z:pgZ"),
        sam_line("u2", 4, "*", 0, "*", "RG:Z:rg1\tPG:Z:pgY"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    let p1 = run(&p, &wgse()).unwrap();
    assert_eq!(p1.records_seen, 1);
    assert_eq!(
        p1.pg_ids_seen,
        vec![Some("pgA".to_string()), Some("pgZ".to_string())]
    );
}

#[test]
fn rejects_mapped_record_after_unmapped_tail() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{HDR}{}{}{}",
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1"),
        sam_line("u1", 4, "*", 0, "*", "RG:Z:rg1"),
        sam_line("r2", 0, "chr1", 200, "10M", "RG:Z:rg1"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    assert!(matches!(
        run(&p, &wgse()),
        Err(MarkDupError::NotCoordinateSorted { .. })
    ));
}

#[test]
fn rejects_non_coordinate_header() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{}{}",
        HDR.replace("SO:coordinate", "SO:queryname"),
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    assert!(matches!(
        run(&p, &wgse()),
        Err(MarkDupError::NotCoordinateSorted { .. })
    ));
}

/// ASSUME_SORTED / ASSUME_SORT_ORDER=coordinate: the header's order (or its absence) is not
/// checked; the records' order still is.
#[test]
fn assumed_coordinate_order_skips_the_header_check() {
    let d = tempfile::tempdir().unwrap();
    let records = format!(
        "{}{}",
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1"),
        sam_line("r2", 0, "chr1", 100, "10M", "RG:Z:rg1"),
    );
    for (name, hdr) in [
        ("unsorted.bam", HDR.replace("SO:coordinate", "SO:unsorted")),
        ("no_hd.bam", HDR.split_once('\n').unwrap().1.to_string()),
    ] {
        let p = sam_to_bam(d.path(), name, &format!("{hdr}{records}"));
        assert!(
            matches!(
                run(&p, &wgse()),
                Err(MarkDupError::NotCoordinateSorted { .. })
            ),
            "{name}"
        );
        let assumed = MarkDupArgs {
            assume_coordinate_sorted: true,
            ..pass1_args(&p, &wgse(), 1000)
        };
        let p1 = build_read_ends(&assumed).unwrap();
        assert_eq!(p1.records_seen, 2, "{name}");
    }
    // Records out of order are still refused.
    let p = sam_to_bam(
        d.path(),
        "backwards.bam",
        &format!(
            "{}{}{}{}",
            HDR.replace("SO:coordinate", "SO:unsorted"),
            sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1"),
            sam_line("u1", 4, "*", 0, "*", "RG:Z:rg1"),
            sam_line("r2", 0, "chr1", 50, "10M", "RG:Z:rg1"),
        ),
    );
    let assumed = MarkDupArgs {
        assume_coordinate_sorted: true,
        ..pass1_args(&p, &wgse(), 1000)
    };
    assert!(matches!(
        build_read_ends(&assumed),
        Err(MarkDupError::NotCoordinateSorted { .. })
    ));
}

#[test]
fn read_ends_fields() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{HDR}{}{}{}{}{}",
        // rg2 (2nd @RG) with a location name -> read_group 1, lib2 first seen -> library 1
        sam_line("A:1:FC:1:1101:200:300", 0, "chr1", 100, "2S8M", "RG:Z:rg2"),
        // RG not in header -> read_group = @RG count; Unknown Library -> library 2
        sam_line(
            "A:1:FC:1:1102:200:300",
            16,
            "chr1",
            100,
            "8M2S",
            "RG:Z:nope"
        ),
        // no RG -> read_group 0
        sam_line("A:1:FC:1:1103:200:300", 0, "chr1", 100, "10M", ""),
        // no location -> read_group stays -1; rg1 -> library 3
        sam_line("plain", 0, "chr1", 100, "10M", "RG:Z:rg1"),
        // secondary: skipped but counted
        sam_line("sec", 256, "chr1", 100, "10M", "RG:Z:rg1"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    let p1 = run(&p, &wgse()).unwrap();
    assert_eq!(p1.records_seen, 5);
    let mut ends = fragments(p1);
    ends.sort_by_key(|e| e.read1_index_in_file);
    assert_eq!(ends.len(), 4);
    let e = ends[0];
    assert_eq!(
        (e.library_id, e.read_group, e.tile, e.x, e.y),
        (1, 1, 1101, 200, 300)
    );
    // wgse: aligned coordinates; forward read1 = start, read2 = end
    assert_eq!(
        (e.orientation, e.read1_coordinate, e.read2_coordinate),
        (0, 100, 107)
    );
    assert_eq!((e.read1_reference_index, e.read2_reference_index), (0, -1));
    let e = ends[1];
    assert_eq!((e.library_id, e.read_group, e.tile), (2, 2, 1102));
    // reverse: read1 = alignment end, read2 = alignment start
    assert_eq!(
        (e.orientation, e.read1_coordinate, e.read2_coordinate),
        (1, 107, 100)
    );
    let e = ends[2];
    assert_eq!((e.library_id, e.read_group, e.tile), (2, 0, 1103));
    let e = ends[3];
    assert_eq!((e.library_id, e.read_group, e.tile, e.x), (3, -1, -1, -1));
    // default args (flow order from rg1 for rg2 too): unclipped coordinates, read2 unset
    let p1 = run(&p, &FlowArgs::default()).unwrap();
    let mut ends = fragments(p1);
    ends.sort_by_key(|e| e.read1_index_in_file);
    assert_eq!(
        (ends[0].read1_coordinate, ends[0].read2_coordinate),
        (98, -1)
    );
    assert_eq!(
        (ends[1].read1_coordinate, ends[1].read2_coordinate),
        (109, -1)
    );
    // score is computed for read2 == -1 (not END_INSIGNIFICANT): 10 bases of 'I' (40)
    assert_eq!(ends[0].score, 400);
}

#[test]
fn flow_order_falls_back_to_first_rg_with_fo() {
    let d = tempfile::tempdir().unwrap();
    let flow = FlowArgs {
        use_end_in_unpaired_reads: true,
        ..Default::default()
    };
    // rg2 has no FO -> rg1's FO is used -> tm Z makes the end insignificant
    let text = format!(
        "{HDR}{}",
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg2\ttm:Z:Z"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    let ends = fragments(run(&p, &flow).unwrap());
    assert_eq!((ends[0].read2_coordinate, ends[0].score), (0, -1));
    // no FO anywhere -> unclipped end
    let text = format!(
        "{}{}",
        HDR.replace("\tFO:TGCA", ""),
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg2\ttm:Z:Z"),
    );
    let p = sam_to_bam(d.path(), "t2.bam", &text);
    let ends = fragments(run(&p, &flow).unwrap());
    assert_eq!(ends[0].read2_coordinate, 109);
}

#[test]
fn non_string_tm_errors_lazily() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{HDR}{}",
        sam_line("r1", 0, "chr1", 100, "10M", "RG:Z:rg1\ttm:A:A"),
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    // CLIPPED_END: tm never read
    assert!(run(&p, &wgse()).is_ok());
    // default: tm read for the known-end check
    assert!(matches!(
        run(&p, &FlowArgs::default()),
        Err(MarkDupError::NonStringClippingTag { .. })
    ));
}

#[test]
fn missing_qualities_error_where_java_throws() {
    let d = tempfile::tempdir().unwrap();
    let text = format!(
        "{HDR}r1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\tRG:Z:rg1\n\
         r2\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\tRG:Z:rg1\ttm:Z:Z\n"
    );
    let p = sam_to_bam(d.path(), "t.bam", &text);
    assert!(matches!(
        run(&p, &wgse()),
        Err(MarkDupError::MissingQualities { .. })
    ));
    // r2 alone would be fine with an insignificant end (score -1, quals untouched)
    let text =
        format!("{HDR}r2\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\tRG:Z:rg1\ttm:Z:Z\n");
    let p = sam_to_bam(d.path(), "t2.bam", &text);
    let flow = FlowArgs {
        use_end_in_unpaired_reads: true,
        ..Default::default()
    };
    let ends = fragments(run(&p, &flow).unwrap());
    assert_eq!((ends[0].read2_coordinate, ends[0].score), (0, -1));
}

// ---- golden agreement: duplicate indexes vs GATK's 0x400 flags ----

fn parse_argset(s: &str) -> FlowArgs {
    let mut a = FlowArgs::default();
    let toks: Vec<&str> = s.split_whitespace().collect();
    for kv in toks.chunks(2) {
        let (k, v) = (kv[0], kv[1]);
        let b = || v == "true";
        let i = || v.parse::<i32>().unwrap();
        match k {
            "--FLOW_USE_END_IN_UNPAIRED_READS" => a.use_end_in_unpaired_reads = b(),
            "--FLOW_USE_UNPAIRED_CLIPPED_END" => a.use_unpaired_clipped_end = b(),
            "--FLOW_UNPAIRED_END_UNCERTAINTY" => a.unpaired_end_uncertainty = i(),
            "--FLOW_UNPAIRED_START_UNCERTAINTY" => a.unpaired_start_uncertainty = i(),
            "--FLOW_Q_IS_KNOWN_END" => a.q_is_known_end = b(),
            "--FLOW_SKIP_FIRST_N_FLOWS" => a.skip_first_n_flows = i(),
            "--FLOW_EFFECTIVE_QUALITY_THRESHOLD" => a.effective_quality_threshold = i(),
            "--FLOW_DUP_STRATEGY" => {
                a.dup_strategy = match v {
                    "FLOW_QUALITY_SUM_STRATEGY" => FlowDupStrategy::FlowQualitySum,
                    "FLOW_END_QUALITY_STRATEGY" => FlowDupStrategy::FlowEndQuality,
                    o => panic!("unknown strategy {o}"),
                }
            }
            o => panic!("unknown option {o}"),
        }
    }
    a
}

fn argsets() -> Vec<(String, FlowArgs)> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/markdup/argsets.tsv");
    std::fs::read_to_string(p)
        .unwrap()
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let (name, rest) = l.split_once('\t').unwrap_or((l, ""));
            (name.to_string(), parse_argset(rest))
        })
        .collect()
}

fn fixtures() -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(golden_dir())
        .unwrap()
        .filter_map(|e| {
            let n = e.unwrap().file_name().into_string().unwrap();
            n.strip_suffix(".sorted.bam").map(str::to_string)
        })
        .collect();
    v.sort();
    v
}

fn flagged_indexes(p: &Path) -> BTreeSet<i64> {
    let mut r = bam::io::Reader::new(std::fs::File::open(p).unwrap());
    r.read_header().unwrap();
    r.records()
        .map(Result::unwrap)
        .enumerate()
        .filter(|(_, rec)| rec.flags().is_duplicate())
        .map(|(i, _)| i as i64)
        .collect()
}

fn our_duplicates(
    input: &Path,
    flow: &FlowArgs,
    max_in_ram: usize,
) -> Result<BTreeSet<i64>, MarkDupError> {
    let p1 = build_read_ends(&pass1_args(input, flow, max_in_ram))?;
    let mut out: ExternalSorter<i64> = ExternalSorter::new(max_in_ram, &[], i64::cmp);
    let n = generate_duplicate_indexes(p1.fragments, flow, &mut out)?;
    let v: Vec<i64> = out.finish()?.collect::<Result<_, _>>()?;
    assert_eq!(n as usize, v.len());
    let set: BTreeSet<i64> = v.iter().copied().collect();
    assert_eq!(set.len(), v.len(), "duplicate index emitted twice");
    Ok(set)
}

#[test]
fn duplicate_indexes_match_gatk_flags() {
    let mut failures = Vec::new();
    let mut checked = 0;
    let mut flagged_total = 0;
    for fx in fixtures() {
        let input = golden(&format!("{fx}.sorted.bam"));
        for (argset, flow) in argsets() {
            // a shared fixture (make-markdup-golden.sh SHARED: jukebox) runs only some argsets
            let Ok(exit) = std::fs::read_to_string(golden(&format!("{fx}.{argset}.exit"))) else {
                continue;
            };
            for max_in_ram in [1000, 2] {
                let got = our_duplicates(&input, &flow, max_in_ram);
                if exit.trim() != "0" {
                    if got.is_ok() {
                        failures.push(format!("{fx}.{argset}: GATK failed but we succeeded"));
                    }
                    continue;
                }
                let want = flagged_indexes(&golden(&format!("{fx}.{argset}.bam")));
                flagged_total += want.len();
                match got {
                    Ok(got) if got == want => {}
                    Ok(got) => failures.push(format!(
                        "{fx}.{argset} (ram {max_in_ram}): ours {got:?} gatk {want:?}"
                    )),
                    Err(e) => failures.push(format!("{fx}.{argset}: error {e}")),
                }
            }
            checked += 1;
        }
    }
    // 20 fixtures × 4 argsets (cram_edges, cram_multiref and cram_noqual joined in Task 4,
    // past_end in hts-corpus Task 5, hex_lower in Task 6), and the shared jukebox fixture's 2
    // (flowdefault, wgse)
    assert_eq!(checked, 20 * 4 + 2);
    // guard against a vacuous comparison (307 flagged x 2 RAM settings at the time of writing)
    assert!(
        flagged_total > 100,
        "only {flagged_total} flagged reads compared"
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
