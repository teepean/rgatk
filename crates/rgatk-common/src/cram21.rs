// CRAM 2.1 reading follows htsjdk 4.2.0 (MIT) ContainerHeader.java, Block.java, Slice.java,
// CramIO.java and Container.java (src/main/java/htsjdk/samtools/cram/...), as cited per item.
//! CRAM 2.1 input. noodles reads CRAM 3.x only; htsjdk (GATK) also reads 2.1. A 2.1 file is laid
//! out as a 3.0 file without the CRC32s (CRAM spec 3.1, section 7 and 8; htsjdk reads both with one
//! code path, the version deciding only on the CRC32s and the slice tags), so [`Cram21As30`] turns
//! the 2.1 byte stream into the 3.0 one as it is read: version 3.0 in the file definition, a CRC32
//! after each container header and block, the container lengths and landmarks moved accordingly,
//! and the 3.0 EOF container. Slice headers are copied: a 2.1 slice header ends at the reference
//! MD5, so noodles finds no slice tags in it, as htsjdk reads none (`Slice.java:146-149`).
use std::io::{self, BufReader, Read, Seek, SeekFrom};

use crate::cram_bytes::{crc32, invalid, itf8, take_ltf8, write_itf8};

/// htsjdk `CramIO.readCramHeader` (`CramIO.java:131-132`, `CramVersions.isSupportedVersion`):
/// CRAM 2.1 and 3.0. 3.1 is rgatk's extra (noodles reads it; htsjdk 4.2.0 does not).
pub fn check_cram_version(major: u8, minor: u8) -> Result<(), String> {
    match (major, minor) {
        (2, 1) | (3, 0) | (3, 1) => Ok(()),
        _ => Err(format!("CRAM version {major}.{minor} is not supported")),
    }
}

/// The length of a CRAM file definition: `CRAM`, major and minor version, 20-byte file id.
const FILE_DEFINITION_LEN: u64 = 26;

/// htsjdk `CramIO.EOF_ALIGNMENT_START`: the alignment start of an EOF container.
const EOF_ALIGNMENT_START: i32 = 4_542_278;
/// htsjdk `CramIO.EOF_BLOCK_SIZE_V2`: the length of a CRAM 2.1 EOF container.
const EOF_LENGTH_V2: i32 = 11;
/// The CRAM 3.0 EOF container (CRAM spec 3.1, section 9; htsjdk `CramIO.ZERO_F_EOF_MARKER`,
/// `CramIO.java:47-58`).
const EOF_V3: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// A CRAM 2.1 stream read as its CRAM 3.0 form.
///
/// Reading yields the 3.0 file definition (version 3.0, the same file id), then each container
/// with a CRC32 after its header and after each of its blocks, its length and landmarks
/// recomputed, and the 2.1 EOF container as the 3.0 one. Seeking takes a container offset of the
/// 2.1 file (a `.crai` offset): the 3.0 form of that container is read next.
pub struct Cram21As30<R> {
    inner: BufReader<R>,
    /// The 3.0 bytes not yet read: `out[at..]`.
    out: Vec<u8>,
    at: usize,
    /// The 3.0 file definition.
    file_definition: [u8; FILE_DEFINITION_LEN as usize],
    /// The 2.1 stream is at its end.
    done: bool,
}

impl<R: Read> Cram21As30<R> {
    /// A reader of `inner`, at offset 0 of a CRAM 2.1 file (`CRAM\x02\x01`).
    pub fn new(inner: R) -> io::Result<Self> {
        let mut inner = BufReader::with_capacity(1 << 16, inner);
        let mut definition = [0u8; FILE_DEFINITION_LEN as usize];
        inner.read_exact(&mut definition)?;
        if &definition[..6] != b"CRAM\x02\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "not a CRAM 2.1 file",
            ));
        }
        definition[4..6].copy_from_slice(&[3, 0]);
        Ok(Self {
            inner,
            out: definition.to_vec(),
            at: 0,
            file_definition: definition,
            done: false,
        })
    }

    /// The 3.0 form of the next 2.1 container into `self.out`; false at the end of the stream.
    fn next_container(&mut self) -> io::Result<bool> {
        self.out.clear();
        self.at = 0;
        let mut length = [0u8; 4];
        match read_up_to(&mut self.inner, &mut length)? {
            0 => return Ok(false),
            4 => {}
            _ => return Err(io::ErrorKind::UnexpectedEof.into()),
        }
        let length = i32::from_le_bytes(length);
        // htsjdk `ContainerHeader(CRAMVersion, InputStream)` (ContainerHeader.java:133-145): the
        // same fields in 2.1 and 3.0 but the trailing CRC32. Reference sequence id, alignment
        // start, alignment span, number of records, record counter, number of bases, number of
        // blocks: copied as they are.
        let mut context = Vec::with_capacity(32);
        let reference_id = read_itf8(&mut self.inner, &mut context)?;
        let alignment_start = read_itf8(&mut self.inner, &mut context)?;
        read_itf8(&mut self.inner, &mut context)?;
        let record_count = read_itf8(&mut self.inner, &mut context)?;
        read_ltf8(&mut self.inner, &mut context)?;
        read_ltf8(&mut self.inner, &mut context)?;
        let block_count = read_itf8(&mut self.inner, &mut context)?;
        let block_count =
            usize::try_from(block_count).map_err(|_| invalid("negative block count"))?;
        let mut scratch = Vec::new();
        let landmark_count = read_itf8(&mut self.inner, &mut scratch)?;
        let landmark_count =
            usize::try_from(landmark_count).map_err(|_| invalid("negative landmark count"))?;
        let mut landmarks = Vec::with_capacity(landmark_count.min(1024));
        for _ in 0..landmark_count {
            landmarks.push(read_itf8(&mut self.inner, &mut scratch)?);
        }

        // The blocks, each read by its own sizes and followed by its CRC32 (`Block.java:269-292`).
        // The 2.1 header container's length may be shorter than its block (htsjdk issue 1452,
        // `Container.java:236-245`, which reads the 2.1 header block by its sizes): the blocks
        // win. `block_starts` holds each block's offset in the 2.1 container.
        let mut blocks = Vec::new();
        let mut block_starts = Vec::with_capacity(block_count.min(1024));
        let mut read_21: u64 = 0;
        for _ in 0..block_count {
            block_starts.push(read_21);
            let at = blocks.len();
            let mut kinds = [0u8; 2];
            self.inner.read_exact(&mut kinds)?;
            blocks.extend_from_slice(&kinds);
            read_itf8(&mut self.inner, &mut blocks)?; // content id
            let size = read_itf8(&mut self.inner, &mut blocks)?;
            let size = u64::try_from(size).map_err(|_| invalid("negative block size"))?;
            read_itf8(&mut self.inner, &mut blocks)?; // uncompressed size
            read_n(&mut self.inner, size, &mut blocks)?;
            read_21 += (blocks.len() - at) as u64;
            let crc = crc32(&blocks[at..]);
            blocks.extend_from_slice(&crc.to_le_bytes());
        }
        // Bytes after the last block, inside the length (e.g. samtools' header padding).
        let length = u64::try_from(length).map_err(|_| invalid("negative length"))?;
        if length > read_21 {
            read_n(&mut self.inner, length - read_21, &mut blocks)?;
        }

        // `ContainerHeader.isEOF` (ContainerHeader.java:240-248), the v2 rule.
        if length == EOF_LENGTH_V2 as u64
            && reference_id == -1
            && alignment_start == EOF_ALIGNMENT_START
            && block_count == 1
            && record_count == 0
        {
            self.out.extend_from_slice(&EOF_V3);
            return Ok(true);
        }

        let length = i32::try_from(blocks.len()).map_err(|_| invalid("too large"))?;
        self.out.extend_from_slice(&length.to_le_bytes());
        self.out.extend_from_slice(&context);
        write_itf8(&mut self.out, landmark_count as i32);
        for landmark in landmarks {
            // Each block before the landmark's gains 4 bytes.
            let k = u64::try_from(landmark)
                .ok()
                .and_then(|l| block_starts.binary_search(&l).ok())
                .ok_or_else(|| invalid("landmark not at a block start"))?;
            let moved = i32::try_from(i64::from(landmark) + 4 * k as i64)
                .map_err(|_| invalid("too large"))?;
            write_itf8(&mut self.out, moved);
        }
        let crc = crc32(&self.out);
        self.out.extend_from_slice(&crc.to_le_bytes());
        self.out.extend_from_slice(&blocks);
        Ok(true)
    }
}

impl<R: Read> Read for Cram21As30<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.at == self.out.len() {
            if self.done {
                return Ok(0);
            }
            if !self.next_container()? {
                self.done = true;
            }
        }
        let n = buf.len().min(self.out.len() - self.at);
        buf[..n].copy_from_slice(&self.out[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

impl<R: Read + Seek> Seek for Cram21As30<R> {
    /// `SeekFrom::Start(0)` restarts at the file definition; `SeekFrom::Start(n)` for `n >= 26`
    /// goes to the container at offset `n` of the 2.1 file. Anything else is `Unsupported`.
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        match pos {
            SeekFrom::Start(0) => {
                self.inner.seek(SeekFrom::Start(FILE_DEFINITION_LEN))?;
                self.out.clear();
                self.out.extend_from_slice(&self.file_definition);
                self.at = 0;
                self.done = false;
                Ok(0)
            }
            SeekFrom::Start(n) if n >= FILE_DEFINITION_LEN => {
                self.inner.seek(SeekFrom::Start(n))?;
                self.out.clear();
                self.at = 0;
                self.done = false;
                Ok(n)
            }
            _ => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "a CRAM 2.1 input seeks to container offsets only",
            )),
        }
    }
}

/// A CRAM input: 3.x as it is, 2.1 through [`Cram21As30`].
pub enum CramInput<R> {
    V3(R),
    V21(Cram21As30<R>),
}

impl<R: Read + Seek> CramInput<R> {
    /// `inner` read from its start as the CRAM `major.minor` file it is (the version from its
    /// file definition; [`check_cram_version`] must accept it).
    pub fn open(mut inner: R, major: u8, minor: u8) -> io::Result<Self> {
        check_cram_version(major, minor)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        inner.seek(SeekFrom::Start(0))?;
        Ok(if (major, minor) == (2, 1) {
            CramInput::V21(Cram21As30::new(inner)?)
        } else {
            CramInput::V3(inner)
        })
    }
}

impl<R: Read> Read for CramInput<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            CramInput::V3(r) => r.read(buf),
            CramInput::V21(r) => r.read(buf),
        }
    }
}

impl<R: Read + Seek> Seek for CramInput<R> {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        match self {
            CramInput::V3(r) => r.seek(pos),
            CramInput::V21(r) => r.seek(pos),
        }
    }
}

/// Reads into `buf` until it is full or the stream ends; the number of bytes read.
fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// Appends exactly `n` bytes of `r` to `dst` (growing it as the bytes arrive, so a corrupt size
/// does not allocate up front).
fn read_n(r: &mut impl Read, n: u64, dst: &mut Vec<u8>) -> io::Result<()> {
    if r.take(n).read_to_end(dst)? as u64 != n {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(())
}

/// An `itf8` of `r`, its bytes appended to `raw`.
fn read_itf8(r: &mut impl Read, raw: &mut Vec<u8>) -> io::Result<i32> {
    let mut b = [0u8; 5];
    r.read_exact(&mut b[..1])?;
    let len = (b[0].leading_ones() as usize + 1).min(5);
    r.read_exact(&mut b[1..len])?;
    raw.extend_from_slice(&b[..len]);
    itf8(&b[..len])
        .map(|(v, _)| v)
        .ok_or_else(|| invalid("truncated itf8"))
}

/// An `ltf8` of `r`, its bytes appended to `raw`.
fn read_ltf8(r: &mut impl Read, raw: &mut Vec<u8>) -> io::Result<i64> {
    let mut b = [0u8; 9];
    r.read_exact(&mut b[..1])?;
    let len = b[0].leading_ones() as usize + 1;
    r.read_exact(&mut b[1..len])?;
    raw.extend_from_slice(&b[..len]);
    take_ltf8(&mut &b[..len])
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;
    use std::ops::Range;

    use noodles::sam::alignment::io::Write as _;
    use noodles::{cram, fasta, sam};

    use super::*;
    use crate::cram_bytes::{take, take_i32, take_itf8, take_ltf8, take_u8, write_itf8};

    /// The CRAM 3.0 EOF container (CRAM spec 3.1, section 9; htsjdk `CramIO.ZERO_F_EOF_MARKER`).
    const EOF30: [u8; 38] = [
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
        0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
    ];
    /// The CRAM 2.1 EOF container (htsjdk `CramIO.ZERO_B_EOF_MARKER`).
    const EOF21: [u8; 30] = [
        0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0xff, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
    ];

    /// A deterministic sequence of `n` bases.
    fn bases(n: usize, seed: u32) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                b"ACGT"[(x >> 16) as usize % 4]
            })
            .collect()
    }

    /// CRAM 3.0 bytes written by noodles: the header container, then one data container of
    /// reads on chr1 and one of reads on chr2 (each written by a writer of its own, so each is a
    /// container of its own), then the EOF container.
    fn cram30() -> Vec<u8> {
        use md5::{Digest, Md5};
        let contigs = [("chr1", bases(400, 1)), ("chr2", bases(300, 2))];
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for (name, seq) in &contigs {
            let md5: String = Md5::digest(seq)
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect();
            text += &format!("@SQ\tSN:{name}\tLN:{}\tM5:{md5}\n", seq.len());
        }
        text += "@RG\tID:rg\tSM:s\n";
        let mut bodies = Vec::new();
        for (c, (name, seq)) in contigs.iter().enumerate() {
            let mut body = String::new();
            for i in 0..12 {
                let pos = 10 + i * 20;
                let mut read = seq[pos - 1..pos - 1 + 30].to_vec();
                read[5] = if read[5] == b'A' { b'C' } else { b'A' };
                body += &format!(
                    "r{c}_{i}\t0\t{name}\t{pos}\t60\t30M\t*\t0\t0\t{}\t{}\tRG:Z:rg\n",
                    String::from_utf8(read).unwrap(),
                    "I".repeat(30)
                );
            }
            bodies.push(body);
        }
        let records: Vec<fasta::Record> = contigs
            .iter()
            .map(|(name, seq)| {
                fasta::Record::new(
                    fasta::record::Definition::new(*name, None),
                    fasta::record::Sequence::from(seq.clone()),
                )
            })
            .collect();
        let write = |body: &str| {
            let sam_text = format!("{text}{body}");
            let mut reader = sam::io::Reader::new(sam_text.as_bytes());
            let header = reader.read_header().unwrap();
            let mut writer = cram::io::writer::Builder::default()
                .set_reference_sequence_repository(fasta::Repository::new(records.clone()))
                .build_from_writer(Vec::new());
            writer.write_alignment_header(&header).unwrap();
            for r in reader.record_bufs(&header) {
                writer.write_alignment_record(&header, &r.unwrap()).unwrap();
            }
            writer.try_finish(&header).unwrap();
            writer.into_inner()
        };
        let first = write(&bodies[0]);
        let second = write(&bodies[1]);
        // The second file's data container (after its file definition and header container).
        let second_data = containers(&second, true)[1].start;
        let mut out = first[..first.len() - EOF30.len()].to_vec();
        out.extend_from_slice(&second[second_data..]);
        out
    }

    /// A parsed container: its header fields and its blocks.
    struct Parsed<'a> {
        /// Reference id, start, span, record count, record counter, base count, block count:
        /// the header's bytes between the length and the landmarks.
        context: &'a [u8],
        landmarks: Vec<i32>,
        /// Each block without its CRC32 (when `crc`).
        blocks: Vec<&'a [u8]>,
        /// The bytes after the last block, inside the container's length.
        trailing: &'a [u8],
    }

    /// Parses the container at the start of `src` (with CRC32s when `crc`: CRAM 3.0); advances
    /// `src` past it.
    fn parse<'a>(src: &mut &'a [u8], crc: bool) -> Parsed<'a> {
        let length = take_i32(src).unwrap() as usize;
        let start = *src;
        for _ in 0..4 {
            take_itf8(src).unwrap();
        }
        take_ltf8(src).unwrap();
        take_ltf8(src).unwrap();
        let block_count = take_itf8(src).unwrap();
        let context = &start[..start.len() - src.len()];
        let n = take_itf8(src).unwrap();
        let landmarks = (0..n).map(|_| take_itf8(src).unwrap()).collect();
        if crc {
            take(src, 4).unwrap();
        }
        let mut data = take(src, length).unwrap();
        let mut blocks = Vec::new();
        for _ in 0..block_count {
            let block = data;
            take_u8(&mut data).unwrap();
            take_u8(&mut data).unwrap();
            take_itf8(&mut data).unwrap();
            let size = take_itf8(&mut data).unwrap() as usize;
            take_itf8(&mut data).unwrap();
            take(&mut data, size).unwrap();
            blocks.push(&block[..block.len() - data.len()]);
            if crc {
                take(&mut data, 4).unwrap();
            }
        }
        Parsed {
            context,
            landmarks,
            blocks,
            trailing: data,
        }
    }

    /// The byte range of each container of the CRAM `file` (after the 26-byte file definition).
    fn containers(file: &[u8], crc: bool) -> Vec<Range<usize>> {
        let mut src = &file[26..];
        let mut out = Vec::new();
        while !src.is_empty() {
            let at = file.len() - src.len();
            parse(&mut src, crc);
            out.push(at..file.len() - src.len());
        }
        out
    }

    /// The CRAM 2.1 form of the CRAM 3.0 file `v30`: version 2.1, no CRC32s, lengths and
    /// landmarks without them, the 2.1 EOF container. `edit` may change each container's
    /// landmarks (by container index, 0 the header container).
    fn to_cram21_with(v30: &[u8], edit: impl Fn(usize, &mut Vec<i32>)) -> Vec<u8> {
        let mut out = b"CRAM\x02\x01".to_vec();
        out.extend_from_slice(&v30[6..26]);
        for (i, range) in containers(v30, true).into_iter().enumerate() {
            if v30[range.clone()] == EOF30 {
                out.extend_from_slice(&EOF21);
                continue;
            }
            let p = parse(&mut &v30[range], true);
            let mut landmarks: Vec<i32> = p
                .landmarks
                .iter()
                .map(|&l| {
                    let k = (0..p.blocks.len())
                        .find(|&k| {
                            p.blocks[..k].iter().map(|b| b.len() + 4).sum::<usize>() == l as usize
                        })
                        .expect("landmark at a block start");
                    l - 4 * k as i32
                })
                .collect();
            edit(i, &mut landmarks);
            let length: usize = p.blocks.iter().map(|b| b.len()).sum::<usize>() + p.trailing.len();
            out.extend_from_slice(&(length as i32).to_le_bytes());
            out.extend_from_slice(p.context);
            write_itf8(&mut out, landmarks.len() as i32);
            for l in landmarks {
                write_itf8(&mut out, l);
            }
            for b in &p.blocks {
                out.extend_from_slice(b);
            }
            out.extend_from_slice(p.trailing);
        }
        out
    }

    fn to_cram21(v30: &[u8]) -> Vec<u8> {
        to_cram21_with(v30, |_, _| {})
    }

    fn adapt(v21: Vec<u8>) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        Cram21As30::new(Cursor::new(v21))?.read_to_end(&mut out)?;
        Ok(out)
    }

    #[test]
    fn version_check_matches_htsjdk() {
        assert!(
            check_cram_version(2, 1).is_ok()
                && check_cram_version(3, 0).is_ok()
                && check_cram_version(3, 1).is_ok()
        );
        assert_eq!(
            check_cram_version(2, 0).unwrap_err(),
            "CRAM version 2.0 is not supported"
        );
        assert_eq!(
            check_cram_version(1, 0).unwrap_err(),
            "CRAM version 1.0 is not supported"
        );
        assert_eq!(
            check_cram_version(4, 0).unwrap_err(),
            "CRAM version 4.0 is not supported"
        );
    }

    #[test]
    fn round_trip_restores_the_cram30_bytes() {
        let v30 = cram30();
        // The header container, two data containers, the EOF container.
        assert_eq!(containers(&v30, true).len(), 4);
        let v21 = to_cram21(&v30);
        assert_eq!(&v21[..6], b"CRAM\x02\x01");
        assert_eq!(adapt(v21).unwrap(), v30);
        // And noodles reads the records.
        let mut reader =
            cram::io::Reader::new(Cram21As30::new(Cursor::new(to_cram21(&v30))).unwrap());
        reader.read_header().unwrap();
        let mut container = cram::io::reader::Container::default();
        let mut n = 0;
        while reader.read_container(&mut container).unwrap() != 0 {
            n += 1;
        }
        assert_eq!(n, 2);
    }

    #[test]
    fn eof_container_becomes_the_cram30_eof() {
        let v21 = to_cram21(&cram30());
        assert_eq!(v21[v21.len() - EOF21.len()..], EOF21);
        let out = adapt(v21).unwrap();
        assert_eq!(out[out.len() - EOF30.len()..], EOF30);
    }

    /// htsjdk issue 1452 (`Container.java:236-245`): CRAM 2.1 header containers whose length is
    /// 2-4 bytes shorter than their block; the block's own sizes win.
    #[test]
    fn header_container_shorter_than_its_block() {
        let v30 = cram30();
        let mut v21 = to_cram21(&v30);
        let header = parse(&mut &v21[26..], false);
        assert!(header.trailing.is_empty());
        let length = i32::from_le_bytes(v21[26..30].try_into().unwrap());
        assert_eq!(length as usize, header.blocks.iter().map(|b| b.len()).sum());
        for short in [2, 4] {
            v21[26..30].copy_from_slice(&(length - short).to_le_bytes());
            assert_eq!(adapt(v21.clone()).unwrap(), v30, "{short} bytes short");
        }
    }

    /// The `.crai` gives container offsets in the 2.1 file: seeking to any of them, in any order,
    /// reads the 3.0 form of that container.
    #[test]
    fn seek_to_any_container_offset() {
        let v30 = cram30();
        let v21 = to_cram21(&v30);
        let (c21, c30) = (containers(&v21, false), containers(&v30, true));
        assert_eq!(c21.len(), c30.len());
        let mut a = Cram21As30::new(Cursor::new(v21.clone())).unwrap();
        // Part way into the stream first, so a buffer is dropped.
        let mut some = [0u8; 40];
        a.read_exact(&mut some).unwrap();
        let order: Vec<usize> = (0..c21.len()).rev().chain(0..c21.len()).collect();
        for i in order {
            let at = c21[i].start as u64;
            assert_eq!(a.seek(SeekFrom::Start(at)).unwrap(), at);
            let mut got = vec![0u8; c30[i].len()];
            a.read_exact(&mut got).unwrap();
            assert_eq!(got, v30[c30[i].clone()], "container {i}");
        }
        assert_eq!(a.seek(SeekFrom::Start(0)).unwrap(), 0);
        let mut all = Vec::new();
        a.read_to_end(&mut all).unwrap();
        assert_eq!(all, v30);
        for pos in [SeekFrom::Start(10), SeekFrom::Current(0), SeekFrom::End(0)] {
            assert_eq!(
                a.seek(pos).unwrap_err().kind(),
                io::ErrorKind::Unsupported,
                "{pos:?}"
            );
        }
    }

    #[test]
    fn landmark_not_at_a_block_start_is_invalid_data() {
        let v30 = cram30();
        let v21 = to_cram21_with(&v30, |i, landmarks| {
            if i == 1 {
                landmarks[0] += 1;
            }
        });
        assert_eq!(adapt(v21).unwrap_err().kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn cram_input_reads_both_versions() {
        let v30 = cram30();
        let mut out = Vec::new();
        CramInput::open(Cursor::new(to_cram21(&v30)), 2, 1)
            .unwrap()
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(out, v30);
        out.clear();
        CramInput::open(Cursor::new(v30.clone()), 3, 0)
            .unwrap()
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(out, v30);
    }
}
