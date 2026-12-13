//! Rewriting the record counters of CRAM 3.x containers, so containers encoded apart (each by a
//! writer of its own, whose counter starts at 0) can be put one after the other in a file.
//!
//! The record counter is the index in the file of the first record of a container or slice
//! (CRAM spec 3.1, section 7 "Container header structure" and 8.5 "Slice header block"). noodles'
//! writer numbers records from 0 and keeps its container writer private, so `output::CramSink`
//! encodes each batch of `output::RECORDS_PER_CONTAINER` records with a fresh writer and moves
//! the counters here. A counter is an `ltf8`, so a new value may change the length of the
//! container header and of each slice header block; the block's sizes and CRC32, the container's
//! length, landmarks and CRC32 follow.
use std::io;

use rgatk_common::cram_bytes::{
    crc32, invalid, take, take_i32, take_itf8, take_ltf8, take_u32, take_u8, write_itf8, write_ltf8,
};

/// Block content type of a slice header (CRAM spec 3.1, section 8.1, `MAPPED_SLICE`).
const SLICE_HEADER: u8 = 2;
/// Block compression method `raw` (CRAM spec 3.1, section 8.1): noodles writes slice headers
/// uncompressed.
const RAW: u8 = 0;

/// Sets the record counters of every container in `buf` (complete containers, one after the
/// other, no EOF container), and of their slices: the first container's first record gets
/// `first`, and each later record the next number. Returns the counter after the last record.
pub fn set_record_counters(buf: &mut Vec<u8>, first: u64) -> io::Result<u64> {
    let mut out = Vec::with_capacity(buf.len() + 64);
    let mut src: &[u8] = buf;
    let mut counter = first;
    while !src.is_empty() {
        counter = rewrite_container(&mut src, counter, &mut out)?;
    }
    *buf = out;
    Ok(counter)
}

/// Copies the container at the start of `src` to `out` with its records numbered from
/// `counter`; advances `src` past it and returns the counter after its records.
fn rewrite_container(src: &mut &[u8], counter: u64, out: &mut Vec<u8>) -> io::Result<u64> {
    let start = *src;
    let length = take_i32(src)?;
    let length = usize::try_from(length).map_err(|_| invalid("negative length"))?;
    // Reference sequence id, alignment start, alignment span, number of records.
    let context_at = start.len() - src.len();
    for _ in 0..3 {
        take_itf8(src)?;
    }
    let record_count = take_itf8(src)?;
    let record_count = u64::try_from(record_count).map_err(|_| invalid("negative record count"))?;
    let context = &start[context_at..start.len() - src.len()];
    take_ltf8(src)?; // record counter
                     // Number of bases, number of blocks.
    let counts_at = start.len() - src.len();
    take_ltf8(src)?;
    let block_count = take_itf8(src)?;
    let counts = &start[counts_at..start.len() - src.len()];
    let landmark_count = take_itf8(src)?;
    let landmark_count =
        usize::try_from(landmark_count).map_err(|_| invalid("negative landmark count"))?;
    for _ in 0..landmark_count {
        take_itf8(src)?;
    }
    let header_len = start.len() - src.len();
    let expected_crc = take_u32(src)?;
    if crc32(&start[..header_len]) != expected_crc {
        return Err(invalid("header checksum mismatch"));
    }
    let blocks = take(src, length)?;

    // The blocks, with each slice header's counter rewritten; a slice's first record follows
    // the records of the slices before it.
    let mut new_blocks = Vec::with_capacity(blocks.len() + 16);
    let mut landmarks = Vec::with_capacity(landmark_count);
    let mut slice_counter = counter;
    let mut rest = blocks;
    for _ in 0..block_count {
        let block_start = rest;
        let method = take_u8(&mut rest)?;
        let content_type = take_u8(&mut rest)?;
        let content_id_at = block_start.len() - rest.len();
        take_itf8(&mut rest)?;
        let content_id = &block_start[content_id_at..block_start.len() - rest.len()];
        let compressed =
            usize::try_from(take_itf8(&mut rest)?).map_err(|_| invalid("negative block size"))?;
        let uncompressed = take_itf8(&mut rest)?;
        let data = take(&mut rest, compressed)?;
        let block_len = block_start.len() - rest.len();
        let block_crc = take_u32(&mut rest)?;
        if crc32(&block_start[..block_len]) != block_crc {
            return Err(invalid("block checksum mismatch"));
        }
        if content_type != SLICE_HEADER {
            new_blocks.extend_from_slice(&block_start[..block_len + 4]);
            continue;
        }
        if method != RAW || usize::try_from(uncompressed).ok() != Some(compressed) {
            return Err(invalid("compressed slice header"));
        }
        landmarks.push(new_blocks.len());
        let slice_records = rewrite_slice_header(data, slice_counter)?;
        slice_counter += slice_records.1;
        let header = slice_records.0;
        let at = new_blocks.len();
        new_blocks.push(method);
        new_blocks.push(content_type);
        new_blocks.extend_from_slice(content_id);
        write_itf8(&mut new_blocks, len_i32(header.len())?);
        write_itf8(&mut new_blocks, len_i32(header.len())?);
        new_blocks.extend_from_slice(&header);
        let crc = crc32(&new_blocks[at..]);
        new_blocks.extend_from_slice(&crc.to_le_bytes());
    }
    if !rest.is_empty() {
        return Err(invalid("bytes after the last block"));
    }
    if landmarks.len() != landmark_count {
        return Err(invalid("landmarks do not match the slices"));
    }
    if record_count > 0 && slice_counter != counter + record_count {
        return Err(invalid("slice record counts do not add up"));
    }

    let at = out.len();
    out.extend_from_slice(&len_i32(new_blocks.len())?.to_le_bytes());
    out.extend_from_slice(context);
    write_ltf8(out, counter);
    out.extend_from_slice(counts);
    write_itf8(out, len_i32(landmarks.len())?);
    for l in landmarks {
        write_itf8(out, len_i32(l)?);
    }
    let crc = crc32(&out[at..]);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&new_blocks);
    Ok(counter + record_count)
}

/// The slice header `src` with its record counter set to `counter`, and its number of records.
fn rewrite_slice_header(src: &[u8], counter: u64) -> io::Result<(Vec<u8>, u64)> {
    let mut rest = src;
    // Reference sequence id, alignment start, alignment span, number of records.
    for _ in 0..3 {
        take_itf8(&mut rest)?;
    }
    let records = take_itf8(&mut rest)?;
    let records = u64::try_from(records).map_err(|_| invalid("negative slice record count"))?;
    let before = src.len() - rest.len();
    take_ltf8(&mut rest)?;
    let mut header = Vec::with_capacity(src.len() + 8);
    header.extend_from_slice(&src[..before]);
    write_ltf8(&mut header, counter);
    header.extend_from_slice(rest);
    Ok((header, records))
}

fn len_i32(n: usize) -> io::Result<i32> {
    i32::try_from(n).map_err(|_| invalid("too large"))
}
