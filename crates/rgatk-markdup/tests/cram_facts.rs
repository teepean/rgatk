//! Pins noodles' column of the "CRAM decode/encode facts" table in
//! docs/superpowers/results/2026-12-markdup-cram.md: what noodles 0.121 (noodles-cram 0.104)
//! decodes from the samtools-made CRAM fixtures (tests/golden/markdup/inputs, made by
//! scripts/oracle/make-markdup-cases.sh) and from GATK-written CRAM goldens, and what its writer
//! does. These tests pass against noodles as it is; one failing after a noodles upgrade means a
//! behaviour rgatk compensates for has changed: re-check the table's row (named in each test).
use std::io::{self, Read};
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, cram, fasta, sam};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// A CRAM input made by samtools (tests/golden/markdup/inputs).
fn input(name: &str) -> PathBuf {
    root().join("tests/golden/markdup/inputs").join(name)
}

/// A CRAM written by GATK (tests/golden/markdup/cases).
fn gatk_cram(name: &str) -> PathBuf {
    root().join("tests/golden/markdup/cases").join(name)
}

fn repository() -> fasta::Repository {
    let reader = fasta::io::indexed_reader::Builder::default()
        .build_from_path(root().join("tests/fixtures/markdup/ref.fa"))
        .unwrap();
    fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(reader))
}

struct Decoded {
    header: sam::Header,
    records: Vec<RecordBuf>,
    /// Per data container: whether its reference sequence context is "many" (multi-ref).
    multi_ref: Vec<bool>,
    /// Per data container: its record count.
    container_records: Vec<usize>,
}

/// Every record of a CRAM decoded with the container/slice API (as rgatk reads CRAM), copied into
/// a `RecordBuf` through the `sam::alignment::Record` trait.
fn decode_from<R: Read>(src: R) -> Decoded {
    try_decode_from(src).unwrap()
}

fn try_decode_from<R: Read>(src: R) -> io::Result<Decoded> {
    let mut reader = cram::io::Reader::new(src);
    let header = reader.read_header()?;
    let repository = repository();
    let mut container = cram::io::reader::Container::default();
    let mut out = Decoded {
        header,
        records: Vec::new(),
        multi_ref: Vec::new(),
        container_records: Vec::new(),
    };
    while reader.read_container(&mut container)? != 0 {
        out.multi_ref
            .push(container.header().reference_sequence_context().is_many());
        out.container_records
            .push(container.header().record_count());
        let compression_header = container.compression_header()?;
        for slice in container.slices() {
            let slice = slice?;
            let (core, external) = slice.decode_blocks()?;
            let records = slice.records(
                repository.clone(),
                &out.header,
                &compression_header,
                &core,
                &external,
            )?;
            for record in records.iter() {
                out.records
                    .push(RecordBuf::try_from_alignment_record(&out.header, &record)?);
            }
        }
    }
    Ok(out)
}

fn decode(path: &Path) -> Decoded {
    decode_from(std::fs::File::open(path).unwrap())
}

fn name(r: &RecordBuf) -> String {
    String::from_utf8_lossy(r.name().map(|n| n.as_ref()).unwrap_or(b"<none>")).into_owned()
}

fn by_name<'a>(records: &'a [RecordBuf], wanted: &str) -> &'a RecordBuf {
    let mut found = records.iter().filter(|r| name(r) == wanted);
    let r = found.next().unwrap_or_else(|| panic!("no record {wanted}"));
    assert!(found.next().is_none(), "{wanted} is not unique");
    r
}

fn tag_names(r: &RecordBuf) -> Vec<String> {
    r.data()
        .iter()
        .map(|(t, _)| String::from_utf8_lossy(t.as_ref()).into_owned())
        .collect()
}

fn tag(r: &RecordBuf, t: &[u8; 2]) -> Option<Value> {
    r.data().get(&Tag::new(t[0], t[1])).cloned()
}

fn seq(r: &RecordBuf) -> String {
    String::from_utf8_lossy(r.sequence().as_ref()).into_owned()
}

fn cigar(r: &RecordBuf) -> String {
    use noodles::sam::alignment::record::cigar::op::Kind;
    r.cigar()
        .as_ref()
        .iter()
        .map(|op| {
            let c = match op.kind() {
                Kind::Match => 'M',
                Kind::SoftClip => 'S',
                k => panic!("unexpected {k:?}"),
            };
            format!("{}{c}", op.len())
        })
        .collect()
}

/// The sorted BAM the CRAM fixtures were made from.
fn bam_records(fixture: &str) -> (sam::Header, Vec<RecordBuf>) {
    let path = root().join(format!("tests/golden/markdup/{fixture}.sorted.bam"));
    let mut reader = bam::io::Reader::new(std::fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    let records = reader
        .record_bufs(&header)
        .collect::<io::Result<Vec<_>>>()
        .unwrap();
    (header, records)
}

/// Writes records with noodles' CRAM writer (default options, test reference) into memory.
fn noodles_write(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Vec<u8>> {
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository())
        .build_from_writer(Vec::new());
    writer.write_alignment_header(header)?;
    for r in records {
        writer.write_alignment_record(header, r)?;
    }
    writer.try_finish(header)?;
    Ok(writer.into_inner())
}

// ---------------------------------------------------------------------------------------------
// Decoding samtools-made CRAM

/// Row "multi-ref slices": htslib packs the 30 short contigs into multi-reference containers
/// (`multi_seq_per_slice=1`) and noodles decodes them with per-record reference lookups
/// (io/reader/container/slice.rs:125-126, :171-183).
#[test]
fn multiref_fixture_has_multi_ref_container() {
    let d = decode(&input("cram_multiref.cram"));
    assert!(d.multi_ref.iter().any(|&m| m), "{:?}", d.multi_ref);
    let (_, bam) = bam_records("cram_multiref");
    assert_eq!(d.records.len(), bam.len());
    for (c, b) in d.records.iter().zip(&bam) {
        assert_eq!(
            (
                name(c),
                c.reference_sequence_id(),
                c.alignment_start(),
                seq(c)
            ),
            (
                name(b),
                b.reference_sequence_id(),
                b.alignment_start(),
                seq(b)
            )
        );
    }
}

/// Row "MD/NM": htslib and htsjdk 5 drop MD/NM equal to what they compute when reading and keep
/// others; noodles' `data` holds only stored tags (io/reader/container/slice/reader.rs:371-390),
/// and rgatk adds the computed ones from `Record::md_and_nm` (`cram_decode.rs`).
#[test]
fn htslib_elided_md_nm() {
    let d = decode(&input("cram_edges.cram"));
    let ok = by_name(&d.records, "md_ok");
    assert_eq!(tag(ok, b"MD"), None);
    assert_eq!(tag(ok, b"NM"), None);
    let wrong = by_name(&d.records, "md_wrong");
    assert_eq!(tag(wrong, b"MD"), Some(Value::String("20A19".into())));
    assert_eq!(tag(wrong, b"NM"), Some(Value::UInt8(3)));
}

/// Row "missing read name": with `lossy_names=1` htslib stores no name for the attached mate pair;
/// noodles names both segments with the first one's 0-based record counter (slice.rs:217-219,
/// :251-253), as htsjdk does (`CRAMCompressionRecord.assignReadName`). Other names are kept.
#[test]
fn lossy_names_are_record_counters() {
    let d = decode(&input("cram_edges.lossy.cram"));
    let names: Vec<String> = d.records.iter().map(name).collect();
    assert_eq!(names[7], "7");
    assert_eq!(names[8], "7");
    assert_eq!(names[0], "md_ok");
    assert_eq!(names[9], "mate_fields");
}

/// Row "missing read name": a stored name `*` (SAM's "no name") also becomes the record counter
/// (reader.rs:270-279 maps `*` to None); htsjdk keeps the string `*`. The CRAM is written by
/// noodles, which stores a missing name as `*` (io/writer/container/slice/writer.rs:234-236).
#[test]
fn star_read_name_becomes_record_counter() {
    let (header, records) = bam_records("cram_edges");
    let named = by_name(&records, "dup_a").clone();
    let mut unnamed = by_name(&records, "tail_u").clone();
    *unnamed.name_mut() = None;
    let d = decode_from(&noodles_write(&header, &[named, unnamed]).unwrap()[..]);
    let names: Vec<String> = d.records.iter().map(name).collect();
    assert_eq!(names, ["dup_a", "1"]);
}

/// Row "decoded tag order" and "RG decode": stored tags come in stored order, then `RG` from the
/// read-group series (record/data.rs:43-51, record/data/iter.rs:39-54); htsjdk re-sorts all of
/// them by binary tag code (`SAMBinaryTagAndValue.insert`).
#[test]
fn decoded_rg_comes_last() {
    let d = decode(&input("cram_edges.cram"));
    let r = by_name(&d.records, "tags_all");
    let names = tag_names(r);
    assert_eq!(names.first().map(String::as_str), Some("XM"));
    assert_eq!(names.last().map(String::as_str), Some("RG"));
    let (_, bam) = bam_records("cram_edges");
    let mut stored = tag_names(by_name(&bam, "tags_all"));
    assert_eq!(stored.remove(0), "RG");
    stored.push("RG".into());
    assert_eq!(names, stored);
}

/// Row "RG decode (unknown id)": htslib keeps an `RG` naming no header read group as an ordinary
/// stored tag (it warns "Missing @RG header"), so both decoders return it.
#[test]
fn rg_not_in_header_is_a_stored_tag() {
    let d = decode(&input("cram_edges.cram"));
    let r = by_name(&d.records, "rg_missing");
    assert_eq!(tag(r, b"RG"), Some(Value::String("missing".into())));
    assert_eq!(
        tag_names(by_name(&d.records, "no_rg")),
        Vec::<String>::new()
    );
}

/// Row "integer tag types": noodles returns the stored BAM types (samtools' narrowing: 100 → `C`,
/// 70000 → `I`), unsigned arrays and `H` as such (io/reader/container/slice/reader/data.rs:
/// 157-200); htsjdk returns Java values, which its BAM writer narrows signed-first (100 → `c`,
/// 70000 → `i`) and writes every array signed and `H` as `B:c`.
#[test]
fn stored_integer_types_are_kept() {
    let d = decode(&input("cram_edges.cram"));
    let r = by_name(&d.records, "tags_all");
    assert_eq!(tag(r, b"XJ"), Some(Value::UInt8(100)));
    assert_eq!(tag(r, b"XK"), Some(Value::UInt32(70000)));
    assert_eq!(tag(r, b"XF"), Some(Value::UInt16(300)));
    assert_eq!(
        tag(r, b"Bb"),
        Some(Value::Array(Array::UInt8(vec![1, 255])))
    );
    assert_eq!(
        tag(r, b"Bf"),
        Some(Value::Array(Array::UInt32(vec![1, 3_000_000_000])))
    );
    assert_eq!(tag(r, b"XN"), Some(Value::Hex("1AE3".into())));
}

/// Row "unplaced MAPQ/POS": CRAM stores no MAPQ for unmapped reads; noodles reports none (255
/// when BAM-encoded, reader.rs:114-118), htsjdk 0 (`CramRecordReader.java:225`).
#[test]
fn unmapped_reads_have_no_mapq() {
    let d = decode(&input("cram_edges.cram"));
    let placed = by_name(&d.records, "unmapped_noqual");
    assert_eq!(placed.mapping_quality(), None);
    assert!(placed.alignment_start().is_some());
    let tail = by_name(&d.records, "tail_u");
    assert_eq!(tail.mapping_quality(), None);
    assert_eq!(tail.reference_sequence_id(), None);
    assert_eq!(tail.alignment_start(), None);
}

/// Row "mate fields, FLAG and TLEN (unpaired)": noodles returns a detached unpaired record's
/// stored mate reference, position and TLEN (reader.rs:289-313) and its FLAG with the pair-only
/// bits as stored, 0x8/0x20 OR'd from the mate flags (reader.rs:158-166, :289-298); htsjdk resets
/// mate reference and position for unpaired records, keeps TLEN (`CRAMCompressionRecord.java:
/// 326-331`) and drops 0x8/0x20 (`copyFlags`, :799-810, sets them only for paired reads, :319-325).
#[test]
fn unpaired_mate_fields_as_stored() {
    let d = decode(&input("cram_edges.cram"));
    let r = by_name(&d.records, "mate_fields");
    assert_eq!(r.mate_reference_sequence_id(), Some(1));
    assert_eq!(r.mate_alignment_start().map(usize::from), Some(500));
    assert_eq!(r.template_length(), 77);
    assert_eq!(u16::from(r.flags()), 0x40 | 0x20 | 0x8);
    let pair_bits = by_name(&d.records, "pair_bits");
    assert_eq!(u16::from(pair_bits.flags()), 0x2 | 0x80);
}

/// Row "mate fields and TLEN (attached)": an attached pair (mapped read, unmapped mate placed
/// beside it) gets each other's position and TLEN 0 (slice.rs:239-262, :375-377); the mapped
/// FR pair of paired_error gets the SAM-spec TLEN (slice.rs:343-424), here equal to htsjdk's
/// `computeInsertSize`.
#[test]
fn attached_mates_are_resolved() {
    let d = decode(&input("cram_edges.cram"));
    let pair: Vec<&RecordBuf> = d.records.iter().filter(|r| name(r) == "pair_mu").collect();
    for r in &pair {
        assert_eq!(r.mate_reference_sequence_id(), Some(0));
        assert_eq!(r.mate_alignment_start().map(usize::from), Some(50001));
        assert_eq!(r.template_length(), 0);
    }
    assert!(pair[0].flags().is_mate_unmapped());
    let pe = decode(&input("paired_error.cram"));
    let tlens: Vec<i32> = pe.records.iter().map(|r| r.template_length()).collect();
    assert_eq!(tlens, [140, -140]);
}

/// Row "missing/partial QUAL": an all-0xFF stored quality array decodes as no QUAL
/// (reader.rs:663-677), for unmapped and mapped reads alike.
#[test]
fn missing_qual_decodes_empty() {
    let d = decode(&input("cram_edges.cram"));
    assert!(by_name(&d.records, "unmapped_noqual")
        .quality_scores()
        .as_ref()
        .is_empty());
    let nq = decode(&input("cram_noqual.cram"));
    assert_eq!(nq.records.len(), 1);
    assert!(nq.records[0].quality_scores().as_ref().is_empty());
    assert_eq!(seq(&nq.records[0]).len(), 40);
}

/// Row "missing SEQ": a samtools-made record with SEQ `*` keeps its CIGAR (htslib stores the
/// read length) and decodes with no SEQ (record.rs:163-166).
#[test]
fn missing_seq_from_htslib() {
    let d = decode(&input("cram_edges.cram"));
    let r = by_name(&d.records, "sec_noseq");
    assert_eq!(seq(r), "");
    assert!(r.quality_scores().as_ref().is_empty());
    assert_eq!(cigar(r), "40M");
}

/// Row "lowercase/IUPAC reference and read bases": noodles copies reference bases verbatim, so a
/// read over a lowercase stretch decodes lowercase, a substitution included (record/sequence.rs:
/// 56-61, :87-91); htsjdk upper-cases the reference (`ReferenceSource.java:130-135`) and the bases
/// (`SequenceUtil.toBamReadBasesInPlace`). IUPAC read bases and N runs decode as written.
#[test]
fn reference_case_is_copied() {
    let d = decode(&input("cram_edges.cram"));
    let (_, bam) = bam_records("cram_edges");
    let lc = seq(by_name(&d.records, "lc_read"));
    let expected = seq(by_name(&bam, "lc_read"));
    assert_eq!(lc, expected.to_ascii_lowercase());
    assert_ne!(lc, expected);
    for n in ["iupac", "n_read"] {
        assert_eq!(seq(by_name(&d.records, n)), seq(by_name(&bam, n)), "{n}");
    }
}

/// CRAM 3.1 input (`cram31` rows): noodles decodes the same records as from CRAM 3.0.
#[test]
fn v31_decodes_like_v30() {
    let v30 = decode(&input("cram_edges.cram"));
    let v31 = decode(&input("cram_edges.v31.cram"));
    assert_eq!(v30.records, v31.records);
}

// ---------------------------------------------------------------------------------------------
// Decoding GATK-written CRAM

/// Row "header changes on write": htsjdk writes the header as given (no `M5` added for BAM input,
/// `CRAMContainerStreamWriter.java:109-113`); htsjdk sorts each record's stored tags by
/// tag+type (`CompressionHeaderFactory.java:175-179`, `:207`), writes integers narrowed and arrays
/// signed (`ReadTag.java:164-166`, `:203-233`, `:316-349`), and `RG` as the read-group series,
/// which noodles appends last.
#[test]
fn gatk_cram_header_and_tags() {
    let d = decode(&gatk_cram("cram_edges.cram_out.cram"));
    for (_, sq) in d.header.reference_sequences() {
        assert!(sq.other_fields().is_empty(), "{sq:?}");
    }
    let r = by_name(&d.records, "tags_all");
    let names = tag_names(r);
    let mut sorted = names[..names.len() - 1].to_vec();
    sorted.sort();
    assert_eq!(names[..names.len() - 1], sorted[..]);
    assert_eq!(names.last().map(String::as_str), Some("RG"));
    assert_eq!(tag(r, b"XJ"), Some(Value::Int8(100)));
    assert_eq!(tag(r, b"XK"), Some(Value::Int32(70000)));
    assert_eq!(tag(r, b"Bb"), Some(Value::Array(Array::Int8(vec![1, -1]))));
    assert_eq!(
        tag(r, b"XN"),
        Some(Value::Array(Array::Int8(vec![26, -29])))
    );
    // htsjdk 5 stores no MD/NM equal to what it computes when reading, as htslib.
    let ok = by_name(&d.records, "md_ok");
    assert_eq!((tag(ok, b"MD"), tag(ok, b"NM")), (None, None));
    let wrong = by_name(&d.records, "md_wrong");
    assert_eq!(tag(wrong, b"MD"), Some(Value::String("20A19".into())));
    assert_eq!(tag(wrong, b"NM"), Some(Value::Int8(3)));
    // RG naming no header read group: lost on write (CRAMCompressionRecord.java:198-210)
    assert_eq!(tag_names(by_name(&d.records, "rg_missing")), ["PG"]);
}

/// Row "missing SEQ": htsjdk writes a SEQ `*` record with read length 0 and one substitution per
/// CIGAR base (`CRAMRecordReadFeatures.java:74-79`), which htsjdk decodes back to 40M. noodles has
/// two CIGAR paths: `Cigar::try_clone_into_vec` (record/cigar.rs:28-66, used by the `RecordBuf`
/// conversion here) skips substitution features and gives no CIGAR, while `Cigar::iter`
/// (record/cigar/iter.rs:37-80) counts each substitution as a 1-base match and gives 40M.
#[test]
fn gatk_cram_seq_star_has_no_cigar_in_noodles() {
    let d = decode(&gatk_cram("cram_edges.cram_out.cram"));
    let r = by_name(&d.records, "sec_noseq");
    assert_eq!(cigar(r), "");
    assert_eq!(seq(r), "");
}

/// Row "missing SEQ", the path rgatk takes: `cram_decode` BAM-encodes the `cram::Record` itself,
/// and noodles' BAM writer reads the CIGAR through `Cigar::iter`, which keeps htsjdk's 40M (golden
/// `cram_edges.cram_in_gatk`, a GATK-written CRAM input). If this fails after a noodles upgrade,
/// rgatk would start dropping the CIGAR of such reads.
#[test]
fn gatk_cram_seq_star_keeps_cigar_through_bam_encoding() {
    use noodles::sam::alignment::Record as _;
    let mut reader =
        cram::io::Reader::new(std::fs::File::open(input("cram_edges.gatk.cram")).unwrap());
    let header = reader.read_header().unwrap();
    let mut container = cram::io::reader::Container::default();
    let mut found = Vec::new();
    while reader.read_container(&mut container).unwrap() != 0 {
        let compression_header = container.compression_header().unwrap();
        for slice in container.slices() {
            let slice = slice.unwrap();
            let (core, external) = slice.decode_blocks().unwrap();
            let records = slice
                .records(repository(), &header, &compression_header, &core, &external)
                .unwrap();
            for record in records.iter() {
                if record.name().map(|n| n.as_ref()) != Some(&b"sec_noseq"[..]) {
                    continue;
                }
                let ops: Vec<_> = record
                    .cigar()
                    .iter()
                    .map(|op| op.unwrap())
                    .map(|op| (op.kind(), op.len()))
                    .collect();
                // BAM-encoded as rgatk does, then read back.
                let mut writer = bam::io::Writer::from(Vec::new());
                writer.write_alignment_record(&header, &record).unwrap();
                let bytes = writer.into_inner();
                let mut reader = bam::io::Reader::from(&bytes[..]);
                let mut buf = bam::Record::default();
                reader.read_record(&mut buf).unwrap();
                let rec = RecordBuf::try_from_alignment_record(&header, &buf).unwrap();
                found.push((ops, cigar(&rec), seq(&rec)));
            }
        }
    }
    use noodles::sam::alignment::record::cigar::op::Kind;
    assert_eq!(
        found,
        [(vec![(Kind::Match, 40)], "40M".to_string(), String::new())]
    );
}

// ---------------------------------------------------------------------------------------------
// noodles' writer

/// Row "header changes on write": noodles adds `M5` to every `@SQ` lacking one
/// (io/writer/header.rs:49-56, :59-83), keeps other fields; CRAM 3.0 by default.
#[test]
fn writer_adds_m5_and_writes_cram_3_0() {
    let (header, records) = bam_records("basic");
    let bytes = noodles_write(&header, &records).unwrap();
    assert_eq!(&bytes[..6], b"CRAM\x03\x00");
    let d = decode_from(&bytes[..]);
    let m5: Vec<String> = d
        .header
        .reference_sequences()
        .iter()
        .map(|(_, sq)| {
            let (k, v) = sq.other_fields().iter().next().unwrap();
            format!("{}={v}", String::from_utf8_lossy(k.as_ref()))
        })
        .collect();
    let input = decode(&input("basic.cram"));
    let expected: Vec<String> = input
        .header
        .reference_sequences()
        .iter()
        .map(|(_, sq)| {
            let (k, v) = sq.other_fields().iter().next().unwrap();
            format!("{}={v}", String::from_utf8_lossy(k.as_ref()))
        })
        .collect();
    assert_eq!(m5, expected);
    assert_eq!(d.records.len(), records.len());
}

/// Row "RG not in header on write": noodles refuses the record (io/writer/record/convert.rs:
/// 81-86, :117-122); htsjdk silently drops the `RG`.
#[test]
fn writer_rejects_rg_not_in_header() {
    let (header, records) = bam_records("cram_edges");
    let r = by_name(&records, "rg_missing").clone();
    let err = noodles_write(&header, &[r]).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert!(err.to_string().contains("invalid read group"), "{err}");
}

/// Rows "integer tag types" and "decoded tag order" on write: noodles stores tags with the types
/// and in the order given, `RG` moved to the read-group series (convert.rs:345-371).
#[test]
fn writer_keeps_tag_types_and_order() {
    let (header, records) = bam_records("cram_edges");
    let r = by_name(&records, "tags_all").clone();
    let d = decode_from(&noodles_write(&header, std::slice::from_ref(&r)).unwrap()[..]);
    let mut expected: Vec<(Tag, Value)> = r
        .data()
        .iter()
        .filter(|(t, _)| *t != Tag::READ_GROUP)
        .map(|(t, v)| (t, v.clone()))
        .collect();
    expected.push((Tag::READ_GROUP, Value::String("rg1".into())));
    let got: Vec<(Tag, Value)> = d.records[0]
        .data()
        .iter()
        .map(|(t, v)| (t, v.clone()))
        .collect();
    assert_eq!(got, expected);
}

/// Row "missing/partial QUAL" on write: noodles flags every record's qualities as a stored array
/// but writes nothing for a missing QUAL (convert.rs:28, :40-50; slice/writer.rs:582-588), so the
/// reader runs out of quality bytes: the CRAM cannot be read back.
#[test]
fn writer_missing_qual_is_unreadable() {
    let (header, records) = bam_records("cram_edges");
    let noqual = by_name(&records, "unmapped_noqual").clone();
    let next = by_name(&records, "mate_fields").clone();
    let bytes = noodles_write(&header, &[noqual, next]).unwrap();
    let err = try_decode_from(&bytes[..]).err().expect("decoding fails");
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

/// Row "missing SEQ" on write: noodles cannot write a mapped record with SEQ `*` and a CIGAR
/// that consumes read bases (convert.rs:181-199 slices the empty sequence), it panics.
#[test]
fn writer_panics_on_mapped_seq_star() {
    let (header, records) = bam_records("cram_edges");
    let r = by_name(&records, "sec_noseq").clone();
    let result = std::panic::catch_unwind(|| noodles_write(&header, &[r]));
    assert!(result.is_err());
}

/// Rows "unplaced MAPQ/POS" and "mate fields" on write: noodles writes no MAPQ for unmapped reads
/// and keeps stored mate fields of unpaired reads (detached, slice/writer.rs:246-258).
#[test]
fn writer_round_trip_of_unmapped_and_unpaired() {
    let (header, records) = bam_records("cram_edges");
    let keep: Vec<RecordBuf> = ["mate_fields", "tail_u"]
        .iter()
        .map(|n| by_name(&records, n).clone())
        .collect();
    let d = decode_from(&noodles_write(&header, &keep).unwrap()[..]);
    assert_eq!(d.records[0].mate_reference_sequence_id(), Some(1));
    assert_eq!(d.records[0].template_length(), 77);
    assert_eq!(u16::from(d.records[0].flags()), 0x40 | 0x20 | 0x8);
    assert_eq!(d.records[1].mapping_quality(), None);
}

/// Row "unpaired FLAG and mate fields" on write: htsjdk keeps 0x2/0x40/0x80 and the mate flags
/// 0x8/0x20 only for paired reads (`CRAMCompressionRecord.java:135-139`, :170-178), so GATK's
/// CRAM has FLAG 0 for both unpaired fixtures reads.
#[test]
fn gatk_cram_unpaired_flags_cleared() {
    let d = decode(&gatk_cram("cram_edges.cram_out.cram"));
    for n in ["mate_fields", "pair_bits"] {
        assert_eq!(u16::from(by_name(&d.records, n).flags()), 0, "{n}");
    }
}

/// Row "missing / partial QUAL": a stored quality array with only some 0xFF entries decodes
/// unchanged (r/reader.rs:672-677: only an all-0xFF array becomes "no QUAL"). The CRAM is written
/// by noodles, which stores the array as given.
#[test]
fn partial_missing_quals_kept() {
    use noodles::sam::alignment::record_buf::QualityScores;
    let (header, records) = bam_records("cram_edges");
    let mut r = by_name(&records, "dup_a").clone();
    let mut q = vec![30u8; 40];
    q[..4].fill(0xFF);
    *r.quality_scores_mut() = QualityScores::from(q.clone());
    let d = decode_from(&noodles_write(&header, &[r]).unwrap()[..]);
    assert_eq!(d.records[0].quality_scores().as_ref(), &q[..]);
}

/// Planning fact: one slice of 10,240 records per container, and a 38-byte EOF container
/// (io/writer/context.rs:5, io/writer/builder.rs:138-139, io/writer/container.rs:199).
#[test]
fn writer_container_layout() {
    let (header, records) = bam_records("basic");
    let many: Vec<RecordBuf> = std::iter::repeat_n(records[0].clone(), 10_241).collect();
    let d = decode_from(&noodles_write(&header, &many).unwrap()[..]);
    assert_eq!(d.container_records, [10_240, 1]);
    let empty = noodles_write(&header, &[]).unwrap();
    let mut header_only = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository())
        .build_from_writer(Vec::new());
    header_only.write_alignment_header(&header).unwrap();
    assert_eq!(empty.len() - header_only.get_ref().len(), 38);
}
