//! Byte-level CRAM helpers: reading from and writing to byte slices the integer encodings of the
//! CRAM container and block structures (`int32`, `itf8`, `ltf8`; CRAM spec 3.1, section 2.3),
//! and the CRC-32 that CRAM 3.x puts after container headers and blocks. Used by rgatk-markdup's
//! container rewriting (`cram_container`) and by the CRAM 2.1 adapter (`crate::cram21`).
use std::io;

/// An `InvalidData` error with the message `CRAM container: <msg>`.
pub fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("CRAM container: {msg}"))
}

/// The first `n` bytes of `src`; advances `src` past them.
pub fn take<'a>(src: &mut &'a [u8], n: usize) -> io::Result<&'a [u8]> {
    let (head, tail) = src
        .split_at_checked(n)
        .ok_or_else(|| invalid("truncated"))?;
    *src = tail;
    Ok(head)
}

pub fn take_u8(src: &mut &[u8]) -> io::Result<u8> {
    Ok(take(src, 1)?[0])
}

pub fn take_u32(src: &mut &[u8]) -> io::Result<u32> {
    Ok(u32::from_le_bytes(take(src, 4)?.try_into().unwrap()))
}

pub fn take_i32(src: &mut &[u8]) -> io::Result<i32> {
    Ok(i32::from_le_bytes(take(src, 4)?.try_into().unwrap()))
}

/// An `itf8` integer (CRAM spec 3.1, section 2.3) from the start of `src`, and its length in
/// bytes.
pub fn itf8(src: &[u8]) -> Option<(i32, usize)> {
    let first = *src.first()?;
    let b0 = u32::from(first);
    let byte = |i: usize| src.get(i).map(|&b| u32::from(b));
    let len = (first.leading_ones() as usize + 1).min(5);
    let v = match first.leading_ones() {
        0 => b0,
        1 => (b0 & 0x3f) << 8 | byte(1)?,
        2 => (b0 & 0x1f) << 16 | byte(1)? << 8 | byte(2)?,
        3 => (b0 & 0x0f) << 24 | byte(1)? << 16 | byte(2)? << 8 | byte(3)?,
        _ => {
            (b0 & 0x0f) << 28 | byte(1)? << 20 | byte(2)? << 12 | byte(3)? << 4 | (byte(4)? & 0x0f)
        }
    };
    Some((v as i32, len))
}

pub fn take_itf8(src: &mut &[u8]) -> io::Result<i32> {
    let (v, n) = itf8(src).ok_or_else(|| invalid("truncated itf8"))?;
    *src = &src[n..];
    Ok(v)
}

/// An `ltf8` (CRAM spec 3.1, section 2.3): the number of leading 1 bits of the first byte is the
/// number of bytes that follow.
pub fn take_ltf8(src: &mut &[u8]) -> io::Result<i64> {
    let b0 = take_u8(src)?;
    let extra = b0.leading_ones() as usize;
    let tail = take(src, extra)?;
    let mut v: u64 = if extra >= 7 {
        0
    } else {
        u64::from(b0) & (0x7f >> extra)
    };
    for &b in tail {
        v = v << 8 | u64::from(b);
    }
    Ok(v as i64)
}

/// Port of noodles-cram 0.104 `io::writer::num::write_itf8` (src/io/writer/num/itf8.rs).
pub fn write_itf8(dst: &mut Vec<u8>, n: i32) {
    if n >> 7 == 0 {
        dst.push(n as u8);
    } else if n >> 14 == 0 {
        dst.extend_from_slice(&((n as u16) | 0x80 << 8).to_be_bytes());
    } else if n >> 21 == 0 {
        dst.extend_from_slice(&((n as u32) | 0xc0 << 16).to_be_bytes()[1..]);
    } else if n >> 28 == 0 {
        dst.extend_from_slice(&((n as u32) | 0xe0 << 24).to_be_bytes());
    } else {
        let m = u64::from(n as u32);
        let m = (0xf0 << 32) | ((m & 0xffff_fff0) << 4) | (m & 0x0f);
        dst.extend_from_slice(&m.to_be_bytes()[3..]);
    }
}

/// Port of noodles-cram 0.104 `io::writer::num::write_ltf8` (src/io/writer/num/ltf8.rs), for
/// counters (below 2^63).
pub fn write_ltf8(dst: &mut Vec<u8>, n: u64) {
    // Bytes after the first, by the number of significant bits.
    let extra = (1..=8).find(|&k| n >> (7 * k + 7) == 0).unwrap_or(8);
    let extra = if n >> 7 == 0 { 0 } else { extra };
    match extra {
        0 => dst.push(n as u8),
        8 => {
            dst.push(0xff);
            dst.extend_from_slice(&n.to_be_bytes());
        }
        k => {
            let marker: u64 = (0xff00u64 >> k) & 0xff;
            let m = n | marker << (8 * k);
            dst.extend_from_slice(&m.to_be_bytes()[7 - k..]);
        }
    }
}

/// CRC-32 (IEEE 802.3, reflected, as zlib's `crc32`), which CRAM 3.x uses for container headers
/// and blocks.
pub fn crc32(data: &[u8]) -> u32 {
    const TABLE: [u32; 256] = {
        let mut table = [0u32; 256];
        let mut i = 0;
        while i < 256 {
            let mut c = i as u32;
            let mut k = 0;
            while k < 8 {
                c = if c & 1 != 0 {
                    0xedb8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
                k += 1;
            }
            table[i] = c;
            i += 1;
        }
        table
    };
    let mut c = !0u32;
    for &b in data {
        c = TABLE[((c ^ u32::from(b)) & 0xff) as usize] ^ (c >> 8);
    }
    !c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc32_check_value() {
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
        assert_eq!(crc32(b""), 0);
    }

    /// The same bytes as noodles' writer for the values its tests use, and back.
    #[test]
    fn ltf8_and_itf8_round_trip() {
        let cases: &[(u64, &[u8])] = &[
            (0, &[0x00]),
            (85, &[0x55]),
            (10240, &[0xa8, 0x00]),
            (16383, &[0xbf, 0xff]),
            (16384, &[0xc0, 0x40, 0x00]),
            (2097151, &[0xdf, 0xff, 0xff]),
            (2097152, &[0xe0, 0x20, 0x00, 0x00]),
            (268435456, &[0xf0, 0x10, 0x00, 0x00, 0x00]),
            (1 << 35, &[0xf8, 0x08, 0x00, 0x00, 0x00, 0x00]),
            (1 << 42, &[0xfc, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00]),
            (1 << 49, &[0xfe, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00]),
            (
                1 << 56,
                &[0xff, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00],
            ),
        ];
        for &(v, bytes) in cases {
            let mut buf = Vec::new();
            write_ltf8(&mut buf, v);
            assert_eq!(buf, bytes, "{v}");
            let mut src = &buf[..];
            assert_eq!(take_ltf8(&mut src).unwrap(), v as i64, "{v}");
            assert!(src.is_empty());
        }
        for v in [
            0,
            1,
            127,
            128,
            16383,
            16384,
            1 << 21,
            1 << 28,
            i32::MAX,
            -1,
            -2,
        ] {
            let mut buf = Vec::new();
            write_itf8(&mut buf, v);
            let mut src = &buf[..];
            assert_eq!(take_itf8(&mut src).unwrap(), v, "{v}");
            assert!(src.is_empty());
        }
    }
}
