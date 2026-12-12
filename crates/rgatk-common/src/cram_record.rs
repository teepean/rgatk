//! BAM-encoding a decoded CRAM record, accepting `H` tag values htsjdk accepts.
//!
//! noodles' BAM encoder takes only upper-case hex digits in an `H` (hex byte array) tag value
//! (`([0-9A-F][0-9A-F])*`, SAM spec section 1.5). htsjdk reads a CRAM `H` value with
//! `StringUtil.hexStringToBytes` (htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:384-386),
//! which takes a digit of either case (htsjdk/src/main/java/htsjdk/samtools/util/StringUtil.java:394-414)
//! and throws `NumberFormatException` (GATK exit 3) for an odd length or a non-hex character. So
//! a lower-case value is upper-cased here and anything else keeps failing.
use std::io::{self, Write};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, cram, sam};

/// Writes `record` to `writer` as a BAM record. Records noodles' encoder refuses only because an
/// `H` value has lower-case digits are written with those values upper-cased; every other error
/// is the encoder's own, for the original record.
pub fn write_as_bam<W: Write>(
    writer: &mut bam::io::Writer<W>,
    header: &sam::Header,
    record: &cram::Record<'_>,
) -> io::Result<()> {
    // The encoder writes nothing when it fails.
    let error = match writer.write_alignment_record(header, record) {
        Ok(()) => return Ok(()),
        Err(error) => error,
    };
    let Ok(mut buf) = RecordBuf::try_from_alignment_record(header, record) else {
        return Err(error);
    };
    if !upper_case_hex(buf.data_mut()) {
        return Err(error);
    }
    writer.write_alignment_record(header, &buf)
}

/// Upper-cases every `Hex` value that is of even length and made only of ASCII hex digits of
/// either case. Returns whether any value changed. Other values are left alone, so they still fail
/// to encode.
pub fn upper_case_hex(data: &mut Data) -> bool {
    let mut changed = false;
    let tags: Vec<_> = data.keys().collect();
    for tag in tags {
        if let Some(Value::Hex(hex)) = data.get_mut(&tag) {
            if hex.len() % 2 == 0
                && hex.iter().all(u8::is_ascii_hexdigit)
                && hex.iter().any(u8::is_ascii_lowercase)
            {
                hex.make_ascii_uppercase();
                changed = true;
            }
        }
    }
    changed
}

#[cfg(test)]
mod tests {
    use std::fs::File;
    use std::path::Path;

    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::Record as _;

    use super::*;

    fn data(values: &[(&str, &str)]) -> Data {
        values
            .iter()
            .map(|(tag, v)| {
                let tag = Tag::new(tag.as_bytes()[0], tag.as_bytes()[1]);
                (tag, Value::Hex((*v).into()))
            })
            .collect()
    }

    fn hex_values(d: &Data) -> Vec<(String, String)> {
        d.iter()
            .map(|(tag, v)| {
                let Value::Hex(h) = v else { panic!() };
                (
                    String::from_utf8_lossy(tag.as_ref()).into_owned(),
                    String::from_utf8_lossy(h).into_owned(),
                )
            })
            .collect()
    }

    #[test]
    fn upper_cases_only_valid_hex() {
        let mut d = data(&[
            ("XH", "dead00beef"),
            ("XU", "CAFE"),
            ("XM", "Ab0F"),
            ("XZ", "zz"),
            ("XO", "abc"),
        ]);
        assert!(upper_case_hex(&mut d));
        let want = [
            ("XH", "DEAD00BEEF"),
            ("XU", "CAFE"),
            ("XM", "AB0F"),
            ("XZ", "zz"),
            ("XO", "abc"),
        ];
        let want: Vec<(String, String)> = want
            .iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect();
        assert_eq!(hex_values(&d), want);
    }

    #[test]
    fn nothing_to_upper_case_reports_no_change() {
        let mut d = data(&[("XU", "CAFE"), ("XZ", "zz"), ("XO", "abc"), ("XE", "")]);
        assert!(!upper_case_hex(&mut d));
    }

    #[test]
    fn invalid_hex_is_still_refused() {
        let header = sam::Header::default();
        let mut record = RecordBuf::default();
        *record.data_mut() = data(&[("XZ", "zz"), ("XO", "abc")]);
        let mut writer = bam::io::Writer::from(Vec::new());
        for bad in ["zz", "abc"] {
            *record.data_mut() = data(&[("XZ", bad)]);
            assert!(!upper_case_hex(record.data_mut()));
            let e = writer.write_alignment_record(&header, &record).unwrap_err();
            assert!(e.to_string().contains("invalid hex"), "{e}");
        }
        assert!(writer.into_inner().is_empty());
    }

    /// The RecordBuf path's bytes equal the direct encoder's for every record of the CRAM.
    #[test]
    fn fallback_encoding_equals_noodles_encoding() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let mut total = 0;
        for name in [
            "synthetic_rev.cram",
            "past_end.cram",
            "zero_span.cram30.cram",
        ] {
            let reference = crate::reference::open(&root.join("tests/fixtures/hc/ref.fa")).unwrap();
            let repository = reference.new_repository().unwrap();
            let mut reader = cram::io::Reader::new(
                File::open(root.join("tests/golden/hc/inputs").join(name)).unwrap(),
            );
            let header: sam::Header = reader.read_header().unwrap();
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
                        let mut direct = bam::io::Writer::from(Vec::new());
                        direct.write_alignment_record(&header, &record).unwrap();
                        let buf = RecordBuf::try_from_alignment_record(&header, &record).unwrap();
                        let mut via = bam::io::Writer::from(Vec::new());
                        via.write_alignment_record(&header, &buf).unwrap();
                        assert_eq!(
                            direct.into_inner(),
                            via.into_inner(),
                            "{name} {:?}",
                            record.name()
                        );
                        total += 1;
                    }
                }
            }
        }
        assert!(total > 1000, "{total}");
    }
}
