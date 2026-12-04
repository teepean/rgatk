//! Pass 2: copy the input to the output, marking duplicates, clearing `DT` and chaining `PG`.
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::Path;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::record::Flags;
use noodles::sam::header::record::value::map::program::tag as pg_key;
use noodles::sam::header::record::value::map::Program;
use noodles::sam::header::record::value::Map;

use crate::error::MarkDupError;
use crate::library::LibraryIdGenerator;
use crate::pg::chain_pg_ids;
use crate::record::{self, BamRecord, HeaderInfo, RecordScratch};

/// Picard's `PROGRAM_RECORD_ID` and `PROGRAM_GROUP_NAME` defaults
/// (picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:102, :116).
pub const PROGRAM_RECORD_ID: &str = "MarkDuplicates";

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:234 (`NO_SUCH_INDEX`).
const NO_SUCH_INDEX: i64 = i64::MAX;

/// Fields of the `@PG` records this run adds.
#[derive(Debug, Clone)]
pub struct ProgramInfo<'a> {
    /// `VN`.
    pub version: &'a str,
    /// `CL`.
    pub command_line: &'a str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Pass2Summary {
    pub records_written: u64,
    pub duplicates: u64,
}

/// Previous `PG` value -> new `PG` value (bytes as stored in BAM).
struct ChainedPgIds {
    for_absent: Option<Vec<u8>>,
    by_value: HashMap<Vec<u8>, Vec<u8>>,
}

impl ChainedPgIds {
    fn get(&self, pg: Option<&[u8]>) -> Option<&[u8]> {
        match pg {
            None => self.for_absent.as_deref(),
            Some(v) => self.by_value.get(v).map(Vec::as_slice),
        }
    }
}

/// htsjdk keeps BAM strings as ISO-8859-1 Java strings (see `record::latin1`); invert it.
fn latin1_bytes(s: &str) -> Vec<u8> {
    s.chars().map(|c| c as u32 as u8).collect()
}

/// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:132
/// (`getChainedPgIds`): appends one `@PG` per `PG` value seen in pass 1 to `header` and returns
/// the record-level mapping.
fn add_chained_program_records(
    header: &mut sam::Header,
    pg_ids_seen: &[Option<String>],
    program: &ProgramInfo,
) -> Result<ChainedPgIds, MarkDupError> {
    let existing: Vec<String> = header
        .programs()
        .as_ref()
        .keys()
        .map(|id| record::latin1(id.as_ref()))
        .collect();
    // A tab or newline would end the header field / line.
    let command_line: String = program
        .command_line
        .chars()
        .map(|c| {
            if c == '\t' || c == '\n' || c == '\r' {
                ' '
            } else {
                c
            }
        })
        .collect();
    let mut chained = ChainedPgIds {
        for_absent: None,
        by_value: HashMap::new(),
    };
    for new_pg in chain_pg_ids(&existing, pg_ids_seen, PROGRAM_RECORD_ID) {
        let mut builder = Map::<Program>::builder()
            .insert(pg_key::NAME, PROGRAM_RECORD_ID)
            .insert(pg_key::VERSION, program.version)
            .insert(pg_key::COMMAND_LINE, command_line.as_str());
        if let Some(prev) = &new_pg.previous {
            builder = builder.insert(pg_key::PREVIOUS_PROGRAM_ID, latin1_bytes(prev));
        }
        let map = builder
            .build()
            .map_err(|e| MarkDupError::Bam(format!("building @PG record: {e}")))?;
        let id = latin1_bytes(&new_pg.id);
        header
            .programs_mut()
            .as_mut()
            .insert(id.clone().into(), map);
        match new_pg.previous {
            None => chained.for_absent = Some(id),
            Some(prev) => {
                chained.by_value.insert(latin1_bytes(&prev), id);
            }
        }
    }
    Ok(chained)
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:256 (`doWork`, the
/// output loop from line 338) for coordinate-sorted input with the defaults rgatk supports
/// (no barcodes, `TAGGING_POLICY=DontTag`, `CLEAR_DT=true`, `REMOVE_*=false`,
/// `TAG_DUPLICATE_SET_MEMBERS=false`, `ADD_PG_TAG_TO_READS=true`).
///
/// Reads `input` again and writes every record to `output` (a BAM) with:
/// - metrics: `add_read` for its library, `add_duplicate` when flagged;
/// - 0x400 set for record indexes in `duplicate_indexes` (ascending) and cleared otherwise;
/// - `DT` removed;
/// - `PG` set to the chained id of its current value (replaced in place, appended if absent),
///   or removed when there is no mapping.
///
/// Records are copied as raw BAM blocks: only FLAG and the auxiliary data change, every other
/// byte (including `bin` and a `CG` tag) is kept as read.
///
/// Unlike Java, placed records must be in non-decreasing (reference, position) order and none
/// may follow an unplaced one (`NotCoordinateSorted`).
pub fn write_marked<I>(
    input: &Path,
    output: &Path,
    duplicate_indexes: I,
    pg_ids_seen: &[Option<String>],
    libraries: &mut LibraryIdGenerator,
    program: &ProgramInfo,
) -> Result<Pass2Summary, MarkDupError>
where
    I: IntoIterator<Item = Result<i64, MarkDupError>>,
{
    let file = File::open(input).map_err(|source| MarkDupError::PathIo {
        action: "cannot open input",
        path: input.to_path_buf(),
        source,
    })?;
    let mut reader = bam::io::Reader::new(file);
    let header = reader.read_header()?;
    let info = HeaderInfo::new(&header);

    let mut out_header = header.clone();
    let chained = add_chained_program_records(&mut out_header, pg_ids_seen, program)?;

    let out_file = File::create(output).map_err(|source| MarkDupError::PathIo {
        action: "cannot create output",
        path: output.to_path_buf(),
        source,
    })?;
    let mut writer = bam::io::Writer::new(out_file);
    writer.write_header(&out_header)?;

    let mut duplicate_indexes = duplicate_indexes.into_iter();
    let mut next_index = || -> Result<i64, MarkDupError> {
        duplicate_indexes
            .next()
            .transpose()
            .map(|v| v.unwrap_or(NO_SUCH_INDEX))
    };

    let mut order = CoordinateOrder::default();
    let mut scratch = RecordScratch::new();
    let mut block: Vec<u8> = Vec::new();
    let mut out_block: Vec<u8> = Vec::new();
    let mut summary = Pass2Summary::default();
    let mut record_in_file_index: i64 = 0;
    let mut next_duplicate_index = next_index()?;

    while read_block(reader.get_mut(), &mut block)? {
        let data_start = data_offset(&block).ok_or_else(|| {
            MarkDupError::Bam(format!("malformed BAM record #{record_in_file_index}"))
        })?;
        let rec = bam::RecordRef::new(&block).expect("data_offset checked the length");
        order.check(&rec, &info)?;

        let flags = rec.flags();
        let unmapped = flags.is_unmapped();
        let secondary_or_supplementary = flags.is_secondary() || flags.is_supplementary();
        let paired = flags.is_segmented();
        let mate_unmapped = flags.is_mate_unmapped();

        // AbstractMarkDuplicatesCommandLineProgram.addReadToLibraryMetrics (line 207).
        let library = libraries.library_name(record::rg_tag(&rec)?);
        let known_fragment = scratch.is_single_end_read_known_fragment(&rec)?;
        let metrics = libraries.metrics_for(&library);
        metrics.add_read(
            unmapped,
            secondary_or_supplementary,
            paired,
            mate_unmapped,
            known_fragment,
        );

        // nextIndexIfNeeded (MarkDuplicates.java:935), coordinate order.
        if record_in_file_index > next_duplicate_index {
            next_duplicate_index = next_index()?;
        }
        let is_duplicate = record_in_file_index == next_duplicate_index;
        let mut new_flags = flags;
        if is_duplicate {
            new_flags.insert(Flags::DUPLICATE);
            metrics.add_duplicate(
                unmapped,
                secondary_or_supplementary,
                paired,
                mate_unmapped,
                known_fragment,
            );
            summary.duplicates += 1;
        } else {
            new_flags.remove(Flags::DUPLICATE);
        }

        // CLEAR_DT, then rec.setAttribute("PG", chainedPgIds.get(rec.getStringAttribute("PG"))).
        let new_pg = chained.get(record::pg_tag_bytes(&rec)?);
        out_block.clear();
        out_block.extend_from_slice(&block[..data_start]);
        out_block[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&new_flags.bits().to_le_bytes());
        rewrite_data(&block[data_start..], new_pg, &mut out_block)
            .ok_or_else(|| malformed_data(&rec))?;

        let block_size = u32::try_from(out_block.len())
            .map_err(|_| MarkDupError::Bam("record too large for BAM".to_string()))?;
        let w = writer.get_mut();
        w.write_all(&block_size.to_le_bytes())?;
        w.write_all(&out_block)?;

        record_in_file_index += 1;
        summary.records_written += 1;
    }
    writer.try_finish()?;
    Ok(summary)
}

/// Offset of FLAG in a BAM record block (after `block_size`).
const FLAG_OFFSET: usize = 14;

/// Reads one record block (without `block_size`) into `buf`; false at end of file.
fn read_block(r: &mut impl Read, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
    let mut len = [0u8; 4];
    let mut got = 0;
    while got < len.len() {
        match r.read(&mut len[got..]) {
            Ok(0) if got == 0 => return Ok(false),
            Ok(0) => return Err(MarkDupError::Bam("truncated BAM record".to_string())),
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    buf.resize(u32::from_le_bytes(len) as usize, 0);
    r.read_exact(buf).map_err(|e| match e.kind() {
        io::ErrorKind::UnexpectedEof => MarkDupError::Bam("truncated BAM record".to_string()),
        _ => e.into(),
    })?;
    Ok(true)
}

/// Start of the auxiliary data in a record block, if the fixed fields fit in it (which makes
/// every `bam::RecordRef` accessor in bounds).
fn data_offset(block: &[u8]) -> Option<usize> {
    if block.len() < 32 {
        return None;
    }
    let l_read_name = usize::from(block[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let l_seq = u32::from_le_bytes(block[16..20].try_into().ok()?) as usize;
    let off = 32usize
        .checked_add(l_read_name)?
        .checked_add(n_cigar_op.checked_mul(4)?)?
        .checked_add(l_seq.div_ceil(2))?
        .checked_add(l_seq)?;
    (off <= block.len()).then_some(off)
}

/// Tracks coordinate order of placed records (reference index != -1).
#[derive(Default)]
struct CoordinateOrder {
    last_placed: Option<(i32, i32)>,
    seen_unplaced: bool,
}

impl CoordinateOrder {
    fn check(&mut self, rec: &impl BamRecord, info: &HeaderInfo) -> Result<(), MarkDupError> {
        let reference = record::reference_index(rec)?;
        if reference == -1 {
            self.seen_unplaced = true;
            return Ok(());
        }
        let position = record::alignment_start(rec)?;
        let name = || String::from_utf8_lossy(record::read_name(rec)).into_owned();
        let at =
            |r: i32, p: i32| format!("{}:{p}", String::from_utf8_lossy(info.reference_name(r)));
        if self.seen_unplaced {
            return Err(MarkDupError::NotCoordinateSorted {
                detail: format!(
                    "record {} at {} follows the unplaced unmapped reads",
                    name(),
                    at(reference, position)
                ),
            });
        }
        if let Some((r, p)) = self.last_placed {
            if (reference, position) < (r, p) {
                return Err(MarkDupError::NotCoordinateSorted {
                    detail: format!(
                        "record {} at {} follows a record at {}",
                        name(),
                        at(reference, position),
                        at(r, p)
                    ),
                });
            }
        }
        self.last_placed = Some((reference, position));
        Ok(())
    }
}

fn malformed_data(rec: &impl BamRecord) -> MarkDupError {
    MarkDupError::Bam(format!(
        "record {}: malformed auxiliary data",
        String::from_utf8_lossy(record::read_name(rec))
    ))
}

/// Byte length of the BAM auxiliary field starting at `src[0]`.
fn field_len(src: &[u8]) -> Option<usize> {
    let ty = *src.get(2)?;
    let n = match ty {
        b'A' | b'c' | b'C' => 3 + 1,
        b's' | b'S' => 3 + 2,
        b'i' | b'I' | b'f' => 3 + 4,
        b'Z' | b'H' => 3 + src.get(3..)?.iter().position(|&b| b == 0)? + 1,
        b'B' => {
            let width = match *src.get(3)? {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            let count = u32::from_le_bytes(src.get(4..8)?.try_into().ok()?) as usize;
            8usize.checked_add(count.checked_mul(width)?)?
        }
        _ => return None,
    };
    (n <= src.len()).then_some(n)
}

/// Appends the auxiliary fields `src` to `dst`, in order, with `DT` dropped and `PG` replaced in
/// place by `new_pg` (dropped when None, appended when absent). None if `src` is malformed.
fn rewrite_data(src: &[u8], new_pg: Option<&[u8]>, dst: &mut Vec<u8>) -> Option<()> {
    let write_pg = |dst: &mut Vec<u8>, v: &[u8]| {
        dst.extend_from_slice(b"PGZ");
        dst.extend_from_slice(v);
        dst.push(0);
    };
    let mut pg_written = false;
    let mut pos = 0;
    while pos < src.len() {
        let n = field_len(&src[pos..])?;
        let field = &src[pos..pos + n];
        match &field[..2] {
            b"DT" => {}
            b"PG" => {
                if let (Some(v), false) = (new_pg, pg_written) {
                    write_pg(dst, v);
                    pg_written = true;
                }
            }
            _ => dst.extend_from_slice(field),
        }
        pos += n;
    }
    if let (Some(v), false) = (new_pg, pg_written) {
        write_pg(dst, v);
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_lengths() {
        assert_eq!(field_len(b"XAAc"), Some(4));
        assert_eq!(field_len(b"XAs\x01\x02"), Some(5));
        assert_eq!(field_len(b"XAi\x01\x02\x03\x04rest"), Some(7));
        assert_eq!(field_len(b"XZZabc\0next"), Some(7));
        assert_eq!(field_len(b"XZZabc"), None);
        assert_eq!(field_len(b"XBBs\x02\0\0\0\x01\0\x02\0"), Some(12));
        assert_eq!(field_len(b"XBBs\x02\0\0\0\x01\0"), None);
        assert_eq!(field_len(b"XBBq\x02\0\0\0"), None);
        assert_eq!(field_len(b"XAq\0"), None);
    }

    fn rewrite(src: &[u8], pg: Option<&[u8]>) -> Option<Vec<u8>> {
        let mut out = b"head".to_vec();
        rewrite_data(src, pg, &mut out)?;
        Some(out[4..].to_vec())
    }

    #[test]
    fn data_rewrite_drops_dt_and_chains_pg() {
        let src = b"DTZLB\0XAc\x01PGZold\0RGZrg\0";
        assert_eq!(
            rewrite(src, Some(b"MD.1")).unwrap(),
            b"XAc\x01PGZMD.1\0RGZrg\0"
        );
        assert_eq!(rewrite(src, None).unwrap(), b"XAc\x01RGZrg\0");
        assert_eq!(rewrite(b"XAc\x01", Some(b"MD")).unwrap(), b"XAc\x01PGZMD\0");
        assert_eq!(rewrite(b"", None).unwrap(), b"");
        assert!(rewrite(b"XAc", None).is_none());
    }

    #[test]
    fn data_offset_bounds() {
        let mut b = vec![0u8; 34];
        b[8] = 2; // name "*\0"
        assert_eq!(data_offset(&b), Some(34));
        b[16] = 3; // l_seq 3 needs 2 + 3 more bytes
        assert_eq!(data_offset(&b), None);
        b.extend_from_slice(&[0; 5]);
        assert_eq!(data_offset(&b), Some(39));
        assert_eq!(data_offset(&[0; 31]), None);
    }
}
