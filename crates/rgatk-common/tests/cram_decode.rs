//! noodles-cram as rgatk vendors and patches it (vendor/noodles-cram/RGATK-PATCHES.md): reads
//! that run past their contig's end decode with `N` for the missing reference bases, as htsjdk
//! reads them (hts-corpus B4), and containers and slices of span 0 are read (B6). Inputs are the
//! HaplotypeCaller VCF-case inputs built by scripts/oracle/make-hc-vcf-cases.sh. CRAM 2.1 is read
//! through `rgatk_common::cram21::CramInput` (hts-corpus B3).
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::Record as _;
use noodles::{bam, cram, sam};
use rgatk_common::cram21::CramInput;
use rgatk_common::cram_record::write_as_bam;
use rgatk_common::reference;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn input(name: &str) -> PathBuf {
    root().join("tests/golden/hc/inputs").join(name)
}

fn fixture(name: &str) -> PathBuf {
    root().join("tests/fixtures/hc").join(name)
}

/// A record as BAM carries it.
#[derive(Debug, PartialEq)]
struct DecodedRead {
    name: String,
    ref_id: i64,
    flags: u16,
    pos: usize,
    end: usize,
    cigar: String,
    seq: String,
    qual: Vec<u8>,
}

/// The SAM character of a CIGAR operation kind.
fn kind_char(kind: Kind) -> char {
    match kind {
        Kind::Match => 'M',
        Kind::Insertion => 'I',
        Kind::Deletion => 'D',
        Kind::Skip => 'N',
        Kind::SoftClip => 'S',
        Kind::HardClip => 'H',
        Kind::Pad => 'P',
        Kind::SequenceMatch => '=',
        Kind::SequenceMismatch => 'X',
    }
}

/// The records of a BAM stream.
fn bam_records<R: io::Read>(inner: R) -> Vec<DecodedRead> {
    let mut reader = bam::io::Reader::new(inner);
    reader.read_header().unwrap();
    reader
        .records()
        .map(|result| {
            let record = result.unwrap();
            let cigar = record
                .cigar()
                .iter()
                .map(|op| {
                    let op = op.unwrap();
                    format!("{}{}", op.len(), kind_char(op.kind()))
                })
                .collect::<String>();
            let end = record
                .alignment_end()
                .transpose()
                .unwrap()
                .map_or(0, usize::from);
            DecodedRead {
                name: record
                    .name()
                    .map(|n| String::from_utf8_lossy(n).into_owned())
                    .unwrap_or_default(),
                ref_id: record
                    .reference_sequence_id()
                    .transpose()
                    .unwrap()
                    .map_or(-1, |id| id as i64),
                flags: u16::from(record.flags()),
                pos: record
                    .alignment_start()
                    .transpose()
                    .unwrap()
                    .map_or(0, usize::from),
                end,
                cigar: if cigar.is_empty() {
                    "*".to_string()
                } else {
                    cigar
                },
                seq: String::from_utf8(record.sequence().iter().collect()).unwrap(),
                qual: record.quality_scores().as_ref().to_vec(),
            }
        })
        .collect()
}

/// The records of the CRAM `name` (in the inputs directory), decoded with the reference
/// `reference` (in the fixtures directory) slice by slice and BAM-encoded by noodles from each
/// `cram::Record`, as HaplotypeCaller (`rgatk_hc::reads`) and MarkDuplicates
/// (`rgatk_markdup::input`) read CRAM.
fn decode_cram(name: &str, reference: &str) -> Vec<DecodedRead> {
    decode_cram_at(&input(name), &fixture(reference))
}

/// `decode_cram` of the CRAM at `cram` with the reference at `reference`.
fn decode_cram_at(cram: &Path, reference: &Path) -> Vec<DecodedRead> {
    bam_records(&decode_cram_to_bam(cram, reference)[..])
}

/// The BAM file `write_as_bam` makes of the CRAM at `cram`.
fn decode_cram_to_bam(cram: &Path, reference: &Path) -> Vec<u8> {
    decode_cram_stream_to_bam(File::open(cram).unwrap(), reference)
}

/// `decode_cram_to_bam` of the CRAM stream `inner`.
fn decode_cram_stream_to_bam(inner: impl io::Read, reference: &Path) -> Vec<u8> {
    let reference = reference::open(reference).unwrap();
    let repository = reference.new_repository().unwrap();
    let mut reader = cram::io::Reader::new(inner);
    let header: sam::Header = reader.read_header().unwrap();
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let mut container = cram::io::reader::Container::default();
    while reader.read_container(&mut container).unwrap() != 0 {
        let compression_header = container.compression_header().unwrap();
        for slice in container.slices() {
            let slice = slice.unwrap();
            let (core, external) = slice.decode_blocks().unwrap();
            let records = slice
                .records(
                    repository.clone(),
                    &header,
                    &compression_header,
                    &core,
                    &external,
                )
                .unwrap();
            for record in records.iter() {
                write_as_bam(&mut writer, &header, &record).unwrap();
            }
        }
    }
    writer.into_inner().finish().unwrap()
}

/// (name, SEQ) of the records of the CRAM at `cram`, decoded with the reference at `reference`
/// through `cram::io::Reader::records` (noodles' `RecordBuf` conversion, which takes the bases from
/// `Sequence::clone_into_vec`).
fn record_bufs_at(cram: &Path, reference: &Path) -> Vec<(String, String)> {
    let reference = reference::open(reference).unwrap();
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(reference.new_repository().unwrap())
        .build_from_path(cram)
        .unwrap();
    let header: sam::Header = reader.read_header().unwrap();
    reader
        .records(&header)
        .map(|result| {
            let record = result.unwrap();
            let name = record
                .name()
                .map(|n| String::from_utf8_lossy(n).into_owned())
                .unwrap_or_default();
            let seq = String::from_utf8(record.sequence().as_ref().to_vec()).unwrap();
            (name, seq)
        })
        .collect()
}

/// (name, SEQ) of the records of the SAM text at `path`.
fn sam_sequences(path: &Path) -> Vec<(String, String)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[9].to_string())
        })
        .collect()
}

/// The records of the BAM `name` (in the inputs directory).
fn read_bam(name: &str) -> Vec<DecodedRead> {
    bam_records(File::open(input(name)).unwrap())
}

/// The reference sequence context of every slice of the CRAM `name`: (reference sequence id,
/// alignment span) of each single-reference slice.
fn slice_contexts(name: &str) -> Vec<(usize, usize)> {
    let mut reader = cram::io::Reader::new(File::open(input(name)).unwrap());
    reader.read_header().unwrap();
    let mut container = cram::io::reader::Container::default();
    let mut contexts = Vec::new();
    while reader.read_container(&mut container).unwrap() != 0 {
        for slice in container.slices() {
            let slice = slice.unwrap();
            if let cram::container::ReferenceSequenceContext::Some(context) =
                slice.header().reference_sequence_context()
            {
                contexts.push((context.reference_sequence_id(), context.alignment_span()));
            }
        }
    }
    contexts
}

#[test]
fn reads_past_the_contig_end_decode_as_from_bam() {
    let (cram, bam) = (
        decode_cram("past_end.cram", "ref.fa"),
        read_bam("past_end.bam"),
    );
    assert_eq!(cram.len(), bam.len());
    for (c, b) in cram.iter().zip(&bam) {
        assert_eq!((&c.name, &c.cigar, &c.seq), (&b.name, &b.cigar, &b.seq));
    }
    assert!(cram.iter().any(|r| r.name == "pe12" && r.end > 1500));
}

/// A CRAM written by htsjdk (GATK MarkDuplicates' CRAM output of the markdup `past_end` fixture)
/// stores the bases past the contig's end as substitutions against the reference base, which
/// htsjdk takes to be `N` there; samtools stores them as read bases instead, so only such a file
/// shows that the missing reference bases decode as `N`. Both noodles paths (`cram::Record` →
/// BAM, and `RecordBuf`) must give the fixture's SEQ.
#[test]
fn htsjdk_substitutions_past_the_contig_end_decode_against_n() {
    let cram = root().join("tests/golden/markdup/cases/past_end.cram_both.cram");
    let reference = root().join("tests/fixtures/markdup/ref.fa");
    let mut want = sam_sequences(&root().join("tests/fixtures/markdup/past_end.sam"));
    want.sort();
    assert_eq!(want.len(), 6);

    let mut got: Vec<_> = decode_cram_at(&cram, &reference)
        .into_iter()
        .map(|r| (r.name, r.seq))
        .collect();
    got.sort();
    assert_eq!(got, want, "cram::Record -> BAM");

    let mut got = record_bufs_at(&cram, &reference);
    got.sort();
    assert_eq!(got, want, "RecordBuf");
}

#[test]
fn span_zero_slices_are_read() {
    assert!(slice_contexts("zero_span.cram30.cram")
        .iter()
        .any(|&(id, span)| id == 1 && span == 0));
    let names: Vec<_> = decode_cram("zero_span.cram30.cram", "ref.fa")
        .into_iter()
        .filter(|r| r.ref_id == 1)
        .map(|r| r.name)
        .collect();
    assert_eq!(names, ["z0H", "z0I", "z0D", "z0M", "z0P"]);
}

/// Lower-case `H` values (samtools keeps them as written) decode as htsjdk reads them: the hex
/// digits of either case (hts-corpus B5). The BAM carries them upper-cased.
#[test]
fn lower_case_hex_tags_decode() {
    use noodles::sam::alignment::record::data::field::Value;
    let bytes = decode_cram_to_bam(&input("hex_lower.cram"), &fixture("ref.fa"));
    let mut reader = bam::io::Reader::new(&bytes[..]);
    reader.read_header().unwrap();
    let mut seen = 0;
    for result in reader.records() {
        let record = result.unwrap();
        let name = String::from_utf8_lossy(record.name().unwrap().as_ref()).into_owned();
        let n: usize = match name.strip_prefix('s').map(str::parse) {
            Some(Ok(n)) => n,
            _ => continue,
        };
        let want = match n {
            1..=10 => Some(("XH", "DEAD00BEEF")),
            11..=20 => Some(("XU", "CAFE")),
            21 => Some(("XM", "AB0F")),
            _ => None,
        };
        let Some((tag, value)) = want else { continue };
        let data = record.data();
        match data
            .get(&[tag.as_bytes()[0], tag.as_bytes()[1]])
            .unwrap()
            .unwrap()
        {
            Value::Hex(h) => assert_eq!(h.as_ref() as &[u8], value.as_bytes(), "{name}"),
            other => panic!("{name}: {other:?}"),
        }
        seen += 1;
    }
    assert_eq!(seen, 21);
}

/// A CRAM 2.1 file (samtools `version=2.1`) read through `CramInput` gives the records of the BAM of
/// the same SAM (hts-corpus B3).
#[test]
fn cram21_decodes_as_cram30() {
    let path = input("synthetic.cram21.cram");
    let mut file = File::open(&path).unwrap();
    let mut magic = [0u8; 6];
    io::Read::read_exact(&mut file, &mut magic).unwrap();
    assert_eq!(&magic, b"CRAM\x02\x01");
    let stream = CramInput::open(file, 2, 1).unwrap();
    let cram = bam_records(&decode_cram_stream_to_bam(stream, &fixture("ref.fa"))[..]);
    let bam = read_bam("synthetic.bam");
    assert!(!bam.is_empty());
    let key = |r: &DecodedRead| {
        (
            r.name.clone(),
            r.flags,
            r.pos,
            r.cigar.clone(),
            r.seq.clone(),
        )
    };
    assert_eq!(
        cram.iter().map(key).collect::<Vec<_>>(),
        bam.iter().map(key).collect::<Vec<_>>()
    );
}
