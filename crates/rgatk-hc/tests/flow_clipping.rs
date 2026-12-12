//! `rgatk_hc::clipping::ReadClipper` with the flow tags and `finalize::finalize_region_in` under
//! `--flow-mode ADVANCED` against GATK 4.6.2.0: `tests/data/flow_clipping.tsv` (ReadClipper's
//! hard clips, the soft-clip revert and the `os`/`oe` wrapper over reads in a read group with
//! `FO`, one without, none, and one the header lacks) and `tests/data/flow_finalize.tsv`
//! (`finalizeRegion` with the flow-mode arguments over four regions), both written by
//! `scripts/oracle/hc-flow-fixtures.jsh` (section "clipping").
//!
//! The reads are SAM text lines, parsed here by noodles and there by htsjdk's `SAMLineParser`.
//! A read is compared as the script prints it: flags, start, end, CIGAR, bases, qualities,
//! MAPQ, TLEN and every tag with its type. htsjdk holds an `H` value as a `byte[]`, so a
//! `Value::Hex` prints as the signed byte array (`Bc`) htsjdk has in memory, and a scalar
//! integer prints as `i` whatever its width (htsjdk's `Integer`).

mod common;

use std::sync::Arc;

use common::fixture;
use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_hc::cigar::{cigar_string, reference_length};
use rgatk_hc::clipping::ReadClipper;
use rgatk_hc::finalize::{
    finalize_region, finalize_region_in, revert_soft_clipped_bases_with_tags,
    ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG,
};
use rgatk_hc::flow::read_group::FlowOrderReadGroups;
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_order::{read_end, read_start};
use rgatk_hc::region_assembly::{
    filter_non_passing_reads, filter_non_passing_reads_in, trim_region_reads, trim_region_reads_in,
};
use rgatk_hc::{AssemblyRegion, HcError, HcRead};

const FLOW: EngineMode = EngineMode::Flow(FlowConfig::ADVANCED);
const CONTIG_LEN: i32 = 1_000_000;

/// The header and the SAM lines (`read_lines`) parsed by noodles into reads.
fn parse_sam(header_lines: &[String], read_lines: &[String]) -> (sam::Header, Vec<HcRead>) {
    let mut text = String::new();
    for l in header_lines.iter().chain(read_lines) {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let reads: Vec<HcRead> = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            let cigar: Vec<_> = r
                .cigar()
                .as_ref()
                .iter()
                .map(|op| (op.kind(), op.len() as u32))
                .collect();
            let start = r.alignment_start().map_or(0, |p| usize::from(p) as i32);
            HcRead {
                name: r.name().map_or_else(|| b"*".to_vec(), |n| n.to_vec()),
                flags: u16::from(r.flags()),
                contig: r.reference_sequence_id().unwrap_or(0),
                start,
                end: start + reference_length(&cigar) - 1,
                cigar,
                bases: r.sequence().as_ref().to_vec(),
                quals: r.quality_scores().as_ref().to_vec(),
                mapq: r.mapping_quality().map_or(255, u8::from),
                mate_contig: r.mate_reference_sequence_id(),
                mate_start: r.mate_alignment_start().map(|p| usize::from(p) as i32),
                template_len: r.template_length(),
                data: r.data().clone(),
            }
        })
        .collect();
    assert_eq!(reads.len(), read_lines.len());
    (header, reads)
}

fn join<T: ToString>(v: impl IntoIterator<Item = T>) -> String {
    v.into_iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn hex_bytes(h: &[u8]) -> Vec<i8> {
    let s = std::str::from_utf8(h).unwrap();
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap() as i8)
        .collect()
}

/// A tag value as the script prints it.
fn tag_value(v: &Value) -> String {
    match v {
        Value::String(s) => format!("Z:{s}"),
        Value::Character(c) => format!("A:{}", *c as char),
        Value::Float(f) => format!("f:{:08x}", f.to_bits()),
        Value::Hex(h) => format!("Bc:{}", join(hex_bytes(h))),
        Value::Array(a) => match a {
            Array::Int8(v) => format!("Bc:{}", join(v)),
            Array::UInt8(v) => format!("BC:{}", join(v)),
            Array::Int16(v) => format!("Bs:{}", join(v)),
            Array::UInt16(v) => format!("BS:{}", join(v)),
            Array::Int32(v) => format!("Bi:{}", join(v)),
            Array::UInt32(v) => format!("BI:{}", join(v)),
            Array::Float(v) => format!(
                "Bf:{}",
                join(v.iter().map(|f| format!("{:08x}", f.to_bits())))
            ),
        },
        other => format!("i:{}", other.as_int().unwrap()),
    }
}

/// A read as the script's `flowDescribe` prints it.
fn describe(r: &HcRead, with_name: bool) -> String {
    let mut tags: Vec<String> = r
        .data
        .iter()
        .map(|(tag, v)| {
            let t: [u8; 2] = tag.into();
            format!("{}:{}", String::from_utf8_lossy(&t), tag_value(v))
        })
        .collect();
    tags.sort();
    let quals: String = r.quals.iter().map(|q| format!("{q:02x}")).collect();
    format!(
        "{}{}|{}|{}|{}|{}|{}|{}|{}|{}",
        if with_name {
            format!("{}|", r.name_str())
        } else {
            String::new()
        },
        r.flags,
        read_start(r),
        read_end(r),
        cigar_string(&r.cigar),
        String::from_utf8_lossy(&r.bases),
        quals,
        r.mapq,
        r.template_len,
        tags.join(";")
    )
}

fn header_lines(text: &str) -> Vec<String> {
    text.lines()
        .filter_map(|l| l.strip_prefix("header\t"))
        .map(str::to_string)
        .collect()
}

fn apply(op: &str, c: ReadClipper, r: &HcRead, a: i32, b: i32) -> Result<HcRead, HcError> {
    match op {
        "lowQualEnds" => c.hard_clip_low_qual_ends(r, a as i8 as u8),
        "softClipped" => c.hard_clip_soft_clipped_bases(r),
        "revert" => c.revert_soft_clipped_bases(r),
        "revertWithTags" => revert_soft_clipped_bases_with_tags(c, r),
        "toRegion" => c.hard_clip_to_region(r, a, b),
        "leftTail" => c.hard_clip_by_reference_coordinates_left_tail(r, a),
        "rightTail" => c.hard_clip_by_reference_coordinates_right_tail(r, a),
        "bothEnds" => c.hard_clip_both_ends_by_reference_coordinates(r, a, b),
        "adaptor" => c.hard_clip_adaptor_sequence(r),
        _ => panic!("unknown op {op}"),
    }
}

#[test]
fn flow_clipping_matches_gatk() {
    let text = fixture("flow_clipping.tsv");
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| l.starts_with("clip\t"))
        .map(|l| l.split('\t').collect())
        .collect();
    let lines: Vec<String> = rows.iter().map(|f| f[6..].join("\t")).collect();
    let (header, reads) = parse_sam(&header_lines(&text), &lines);
    let groups = FlowOrderReadGroups::from_header(&header);
    let mut sliced = 0;
    for (f, read) in rows.iter().zip(&reads) {
        let (case, op) = (f[1], f[2]);
        let (a, b): (i32, i32) = (f[3].parse().unwrap(), f[4].parse().unwrap());
        let clipper = ReadClipper {
            flow_tags: groups.has_flow_order(read),
        };
        assert_eq!(clipper.flow_tags, case.ends_with(".rg1"), "{case}");
        let got = apply(op, clipper, read, a, b)
            .map_or_else(|_| "EXC".to_string(), |r| describe(&r, false));
        assert_eq!(got, f[5], "{case} {op} {a} {b}");
        if clipper.flow_tags
            && got
                != apply(op, ReadClipper::NORMAL, read, a, b)
                    .map_or_else(|_| "EXC".to_string(), |r| describe(&r, false))
        {
            sliced += 1;
        }
    }
    // 7 reads x 4 read-group variants x 11 operations
    assert_eq!(rows.len(), 308);
    // the flow tags change 35 of the 77 rg1 results (the others hard-clip no base, or empty the read)
    assert_eq!(sliced, 35);
}

#[test]
fn flow_finalize_matches_gatk() {
    let text = fixture("flow_finalize.tsv");
    let mut spans: Vec<(i32, i32)> = Vec::new();
    let mut read_rows: Vec<(usize, String)> = Vec::new();
    let mut want: Vec<Vec<String>> = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "header" => {}
            "region" => {
                assert_eq!(f[1].parse::<usize>().unwrap(), spans.len());
                spans.push((f[2].parse().unwrap(), f[3].parse().unwrap()));
                want.push(Vec::new());
            }
            "read" => read_rows.push((f[1].parse().unwrap(), f[2..].join("\t"))),
            "out" => want[f[1].parse::<usize>().unwrap()].push(f[2..].join("\t")),
            other => panic!("unknown row {other}"),
        }
    }
    let lines: Vec<String> = read_rows.iter().map(|(_, l)| l.clone()).collect();
    let (header, reads) = parse_sam(&header_lines(&text), &lines);
    assert_eq!(spans.len(), 4);
    for (i, &(start, end)) in spans.iter().enumerate() {
        let mut region = AssemblyRegion::new(
            RegionSpan {
                contig: 0,
                start,
                end,
                active: true,
            },
            0,
            CONTIG_LEN,
        );
        region.reads = read_rows
            .iter()
            .zip(&reads)
            .filter(|((k, _), _)| *k == i)
            .map(|(_, r)| Arc::new(r.clone()))
            .collect();
        let got: Vec<String> = match finalize_region_in(&region, &header, &FLOW) {
            Ok(out) => out.iter().map(|r| describe(r, true)).collect(),
            Err(_) => vec!["EXC".to_string()],
        };
        assert_eq!(got, want[i], "region {i}");

        // Normal mode is finalize_region, without os/oe.
        let normal = finalize_region_in(&region, &header, &EngineMode::Normal).unwrap();
        assert_eq!(normal, finalize_region(&region).unwrap(), "region {i}");
        assert!(normal
            .iter()
            .all(|r| r.data.get(&ORIGINAL_SOFTCLIP_START_TAG).is_none()));
    }
}

/// The SAM text of one read in the fixtures' header.
fn one_read(line: &str) -> (sam::Header, HcRead) {
    let text = fixture("flow_finalize.tsv");
    let (header, mut reads) = parse_sam(&header_lines(&text), &[line.to_string()]);
    (header, reads.remove(0))
}

#[test]
fn os_and_oe_are_int32_of_the_aligned_span() {
    let (_, read) = one_read("r\t0\t1\t100\t60\t3S5M2S\t*\t0\t0\tACGTACGTAC\t##########\tRG:Z:rg1");
    let out = revert_soft_clipped_bases_with_tags(ReadClipper { flow_tags: true }, &read).unwrap();
    assert_eq!(
        out.data.get(&ORIGINAL_SOFTCLIP_START_TAG),
        Some(&Value::Int32(100))
    );
    assert_eq!(
        out.data.get(&ORIGINAL_SOFTCLIP_END_TAG),
        Some(&Value::Int32(104))
    );
    assert_eq!((out.start, out.end), (97, 106));
    assert_eq!(ORIGINAL_SOFTCLIP_START_TAG, Tag::new(b'o', b's'));
    assert_eq!(ORIGINAL_SOFTCLIP_END_TAG, Tag::new(b'o', b'e'));
}

#[test]
fn trim_region_reads_in_slices_flow_tags_in_flow_mode_only() {
    let line = "r\t0\t1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t##########\ttp:B:c,0,1,2,3,4,5,6,7,8,9\tRG:Z:rg1";
    let (header, read) = one_read(line);
    let reads = vec![read];
    let flow = trim_region_reads_in(&reads, (103, 106), &header, &FLOW).unwrap();
    assert_eq!(
        flow[0].data.get(&Tag::new(b't', b'p')),
        Some(&Value::Array(Array::Int8(vec![3, 4, 5, 6])))
    );
    let normal = trim_region_reads_in(&reads, (103, 106), &header, &EngineMode::Normal).unwrap();
    assert_eq!(normal, trim_region_reads(&reads, (103, 106)).unwrap());
    assert_eq!(
        normal[0].data.get(&Tag::new(b't', b'p')),
        reads[0].data.get(&Tag::new(b't', b'p'))
    );
    assert_eq!(
        (flow[0].start, flow[0].bases.len()),
        (normal[0].start, normal[0].bases.len())
    );
}

#[test]
fn filter_non_passing_reads_in_takes_the_mapping_quality() {
    let mq = |q: u8| {
        let (_, mut r) =
            one_read("r\t0\t1\t100\t60\t12M\t*\t0\t0\tACGTACGTACGT\t############\tRG:Z:rg1");
        r.mapq = q;
        r
    };
    let reads = vec![mq(0), mq(1), mq(19), mq(20)];
    let mut flow = reads.clone();
    let removed = filter_non_passing_reads_in(&mut flow, 1);
    assert_eq!(removed, vec![mq(0)]);
    assert_eq!(flow.len(), 3);
    let mut normal = reads.clone();
    let mut today = reads;
    assert_eq!(
        filter_non_passing_reads_in(&mut normal, 20),
        filter_non_passing_reads(&mut today)
    );
    assert_eq!(normal, today);
    assert_eq!(normal.len(), 1);
}
