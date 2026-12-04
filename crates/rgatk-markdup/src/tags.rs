//! BAM auxiliary fields as htsjdk holds and writes them.
//!
//! htsjdk decodes a record's tags into a list kept sorted by the binary tag code, a Java `short`
//! `(tag[1] << 8) | tag[0]` (`SAMTag.makeBinaryTag`); a repeated tag replaces the earlier one
//! (last value wins). On write every value is re-encoded by `BinaryTagCodec`: integers use the
//! narrowest type that holds them, `H` strings become signed byte arrays (`B:c`), arrays keep their
//! element width and signedness (an unsigned float array is an error).
use std::borrow::Cow;

/// A decoded tag value.
#[derive(Debug, Clone, PartialEq)]
pub enum TagValue<'a> {
    /// `A`.
    Char(u8),
    /// `c C s S i I` (Java Integer / Long).
    Int(i64),
    /// `f`, as raw little-endian bytes.
    Float([u8; 4]),
    /// `Z`, bytes without the NUL.
    Str(&'a [u8]),
    /// `B` (and `H`, decoded to bytes). `width` is 1, 2 or 4 bytes (4 with `float` for `f`);
    /// `payload` is the little-endian element bytes.
    Array {
        width: u8,
        float: bool,
        unsigned: bool,
        count: u32,
        payload: Cow<'a, [u8]>,
    },
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMTag.java:123 (`makeBinaryTag`).
pub fn tag_code(tag: [u8; 2]) -> i16 {
    i16::from_le_bytes(tag)
}

/// htsjdk's attribute list (`SAMBinaryTagAndValue`): unique tags in ascending binary tag code.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Attributes<'a> {
    items: Vec<([u8; 2], TagValue<'a>)>,
}

impl<'a> Attributes<'a> {
    fn position(&self, tag: [u8; 2]) -> Result<usize, usize> {
        let code = tag_code(tag);
        self.items
            .binary_search_by(|(t, _)| tag_code(*t).cmp(&code))
    }

    /// Port of htsjdk/src/main/java/htsjdk/samtools/SAMBinaryTagAndValue.java:206 (`insert`):
    /// replaces an existing value for the tag, else inserts in tag-code order.
    pub fn insert(&mut self, tag: [u8; 2], value: TagValue<'a>) {
        match self.position(tag) {
            Ok(i) => self.items[i].1 = value,
            Err(i) => self.items.insert(i, (tag, value)),
        }
    }

    /// Port of htsjdk/src/main/java/htsjdk/samtools/SAMBinaryTagAndValue.java:233 (`remove`).
    pub fn remove(&mut self, tag: [u8; 2]) -> Option<TagValue<'a>> {
        self.position(tag).ok().map(|i| self.items.remove(i).1)
    }

    pub fn get(&self, tag: [u8; 2]) -> Option<&TagValue<'a>> {
        self.position(tag).ok().map(|i| &self.items[i].1)
    }

    pub fn iter(&self) -> impl Iterator<Item = &([u8; 2], TagValue<'a>)> {
        self.items.iter()
    }

    /// Port of htsjdk/src/main/java/htsjdk/samtools/BinaryTagCodec.java:269 (`readTags`) with
    /// `readSingleValue` (:314), `readArray` (:363) and the unsigned-array check of
    /// SAMBinaryTagAndUnsignedArrayValue.java:35. Err is a description of the problem
    /// (Java throws).
    pub fn parse(src: &'a [u8]) -> Result<Self, String> {
        let mut attrs = Attributes::default();
        let mut p = 0usize;
        let take = |p: &mut usize, n: usize| -> Result<&'a [u8], String> {
            let s = src
                .get(*p..p.checked_add(n).ok_or("tag data overflows")?)
                .ok_or_else(|| "truncated tag data".to_string())?;
            *p += n;
            Ok(s)
        };
        while p < src.len() {
            let t = take(&mut p, 2)?;
            let tag = [t[0], t[1]];
            let ty = take(&mut p, 1)?[0];
            let value = match ty {
                b'Z' | b'H' => {
                    let len = src[p..]
                        .iter()
                        .position(|&b| b == 0)
                        .ok_or("unterminated string tag")?;
                    let s = take(&mut p, len)?;
                    p += 1;
                    if ty == b'Z' {
                        TagValue::Str(s)
                    } else {
                        hex_to_bytes(s)?
                    }
                }
                b'A' => TagValue::Char(take(&mut p, 1)?[0]),
                b'c' => TagValue::Int(i64::from(take(&mut p, 1)?[0] as i8)),
                b'C' => TagValue::Int(i64::from(take(&mut p, 1)?[0])),
                b's' => TagValue::Int(i64::from(i16::from_le_bytes(take2(take(&mut p, 2)?)))),
                b'S' => TagValue::Int(i64::from(u16::from_le_bytes(take2(take(&mut p, 2)?)))),
                b'i' => TagValue::Int(i64::from(i32::from_le_bytes(take4(take(&mut p, 4)?)))),
                b'I' => TagValue::Int(i64::from(u32::from_le_bytes(take4(take(&mut p, 4)?)))),
                b'f' => TagValue::Float(take4(take(&mut p, 4)?)),
                b'B' => {
                    let sub = take(&mut p, 1)?[0];
                    let unsigned = sub.is_ascii_uppercase();
                    let (width, float) = match sub.to_ascii_lowercase() {
                        b'c' => (1u8, false),
                        b's' => (2, false),
                        b'i' => (4, false),
                        // SAMBinaryTagAndUnsignedArrayValue rejects float[] (an uppercase F).
                        b'f' if !unsigned => (4, true),
                        b'f' => return Err("a float array cannot be unsigned (B:F)".to_string()),
                        _ => return Err(format!("unrecognized tag array type {:?}", sub as char)),
                    };
                    let count = u32::from_le_bytes(take4(take(&mut p, 4)?));
                    let n = (count as usize)
                        .checked_mul(usize::from(width))
                        .ok_or("tag array overflows")?;
                    TagValue::Array {
                        width,
                        float,
                        unsigned,
                        count,
                        payload: Cow::Borrowed(take(&mut p, n)?),
                    }
                }
                _ => return Err(format!("unrecognized tag type {:?}", ty as char)),
            };
            attrs.insert(tag, value);
        }
        Ok(attrs)
    }

    /// Port of htsjdk/src/main/java/htsjdk/samtools/BinaryTagCodec.java:186 (`writeTag`) over the
    /// list, as BAMRecordCodec.encode writes it.
    pub fn write(&self, dst: &mut Vec<u8>) {
        for (tag, value) in &self.items {
            write_tag(*tag, value, dst);
        }
    }

    /// Writes the tags as `write` does, ordered by name (first character, then second) instead
    /// of by tag code. htsjdk's CRAM writer sorts each record's tags by `keyType3BytesAsInt`,
    /// `(name[0] << 16) | (name[1] << 8) | type`
    /// (htsjdk/src/main/java/htsjdk/samtools/cram/build/CompressionHeaderFactory.java:175-179,
    /// :207; htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:81, :97-104); the
    /// names are unique here, so the type never decides.
    pub fn write_in_name_order(&self, dst: &mut Vec<u8>) {
        let mut items: Vec<&([u8; 2], TagValue<'a>)> = self.items.iter().collect();
        items.sort_by_key(|(tag, _)| *tag);
        for (tag, value) in items {
            write_tag(*tag, value, dst);
        }
    }

    /// Clears every array's unsigned flag (same bytes, written `B:c`/`B:s`/`B:i`): what htsjdk's
    /// CRAM code does with arrays, which it holds as Java arrays without the flag
    /// (htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:164-166, :316-349 on
    /// write; :404-449 on read).
    pub fn make_arrays_signed(&mut self) {
        for (_, value) in &mut self.items {
            if let TagValue::Array { unsigned, .. } = value {
                *unsigned = false;
            }
        }
    }
}

/// One tag as `BinaryTagCodec.writeTag` writes it (see `Attributes::write`).
fn write_tag(tag: [u8; 2], value: &TagValue, dst: &mut Vec<u8>) {
    dst.extend_from_slice(&tag);
    match value {
        TagValue::Str(s) => {
            dst.push(b'Z');
            dst.extend_from_slice(s);
            dst.push(0);
        }
        TagValue::Char(c) => {
            dst.push(b'A');
            dst.push(*c);
        }
        TagValue::Float(b) => {
            dst.push(b'f');
            dst.extend_from_slice(b);
        }
        TagValue::Int(v) => {
            let ty = integer_type(*v);
            dst.push(ty);
            match ty {
                b'c' | b'C' => dst.push(*v as u8),
                b's' | b'S' => dst.extend_from_slice(&(*v as u16).to_le_bytes()),
                _ => dst.extend_from_slice(&(*v as u32).to_le_bytes()),
            }
        }
        TagValue::Array {
            width,
            float,
            unsigned,
            count,
            payload,
        } => {
            // writeArray: float[] is always 'f'; others by width and signedness.
            let sub = match (width, float) {
                (_, true) => b'f',
                (1, _) => b'c',
                (2, _) => b's',
                _ => b'i',
            };
            dst.push(b'B');
            dst.push(if *unsigned && !*float {
                sub.to_ascii_uppercase()
            } else {
                sub
            });
            dst.extend_from_slice(&count.to_le_bytes());
            dst.extend_from_slice(payload);
        }
    }
}

fn take2(s: &[u8]) -> [u8; 2] {
    [s[0], s[1]]
}

fn take4(s: &[u8]) -> [u8; 4] {
    [s[0], s[1], s[2], s[3]]
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/BinaryTagCodec.java:152 (`getIntegerType`).
/// Values come from BAM integer fields, so they are within [i32::MIN, u32::MAX].
fn integer_type(v: i64) -> u8 {
    const MAX_INT: i64 = i32::MAX as i64;
    const MAX_USHORT: i64 = u16::MAX as i64;
    const MAX_SHORT: i64 = i16::MAX as i64;
    const MAX_UBYTE: i64 = u8::MAX as i64;
    const MAX_BYTE: i64 = i8::MAX as i64;
    if v > MAX_INT {
        b'I'
    } else if v > MAX_USHORT {
        b'i'
    } else if v > MAX_SHORT {
        b'S'
    } else if v > MAX_UBYTE {
        b's'
    } else if v > MAX_BYTE {
        b'C'
    } else if v >= i64::from(i8::MIN) {
        b'c'
    } else if v >= i64::from(i16::MIN) {
        b's'
    } else {
        b'i'
    }
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/util/StringUtil.java:394 (`hexStringToBytes`):
/// an `H` value becomes a signed byte array.
fn hex_to_bytes<'a>(s: &[u8]) -> Result<TagValue<'a>, String> {
    if !s.len().is_multiple_of(2) {
        return Err("hex tag value has an odd number of digits".to_string());
    }
    let digit = |c: u8| -> Result<u8, String> {
        (c as char)
            .to_digit(16)
            .map(|d| d as u8)
            .ok_or_else(|| format!("not a valid hex digit: {:?}", c as char))
    };
    let mut out = Vec::with_capacity(s.len() / 2);
    for pair in s.chunks(2) {
        out.push((digit(pair[0])? << 4) | digit(pair[1])?);
    }
    Ok(TagValue::Array {
        width: 1,
        float: false,
        unsigned: false,
        count: out.len() as u32,
        payload: Cow::Owned(out),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(src: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        Attributes::parse(src).unwrap().write(&mut out);
        out
    }

    #[test]
    fn sorted_by_binary_tag_code() {
        // RG = 0x4752, PG = 0x4750, XA = 0x4158: order by (second char, first char).
        let out = round_trip(b"RGZrg1\0XAAxPGZpg\0");
        assert_eq!(out, b"XAAxPGZpg\0RGZrg1\0");
    }

    #[test]
    fn negative_tag_codes_sort_first() {
        // A second byte >= 0x80 makes the Java short negative.
        let out = round_trip(b"XAAa\x41\xC3Ab");
        assert_eq!(out, b"\x41\xC3AbXAAa");
    }

    #[test]
    fn last_duplicate_wins() {
        let a = Attributes::parse(b"PGZone\0XAc\x01PGZtwo\0").unwrap();
        assert_eq!(a.get(*b"PG"), Some(&TagValue::Str(b"two")));
        let mut out = Vec::new();
        a.write(&mut out);
        assert_eq!(out, b"XAc\x01PGZtwo\0");
    }

    #[test]
    fn integers_use_narrowest_type() {
        let cases: [(i64, &[u8]); 11] = [
            (5, b"c\x05"),
            (-128, b"c\x80"),
            (127, b"c\x7f"),
            (128, b"C\x80"),
            (255, b"C\xff"),
            (256, b"s\x00\x01"),
            (-129, b"s\x7f\xff"),
            (32768, b"S\x00\x80"),
            (65536, b"i\x00\x00\x01\x00"),
            (-32769, b"i\xff\x7f\xff\xff"),
            (2147483648, b"I\x00\x00\x00\x80"),
        ];
        for (v, want) in cases {
            let mut a = Attributes::default();
            a.insert(*b"XN", TagValue::Int(v));
            let mut out = Vec::new();
            a.write(&mut out);
            assert_eq!(&out[2..], want, "{v}");
        }
        // Reading: i 5 -> c 5; I 200 -> C 200; s -1 -> c -1.
        assert_eq!(round_trip(b"XAi\x05\0\0\0"), b"XAc\x05");
        assert_eq!(round_trip(b"XAI\xc8\0\0\0"), b"XAC\xc8");
        assert_eq!(round_trip(b"XAs\xff\xff"), b"XAc\xff");
    }

    #[test]
    fn arrays_floats_chars_and_hex() {
        assert_eq!(
            round_trip(b"XBBS\x02\0\0\0\x01\0\x02\0"),
            b"XBBS\x02\0\0\0\x01\0\x02\0"
        );
        assert_eq!(round_trip(b"XBBc\x01\0\0\0\xff"), b"XBBc\x01\0\0\0\xff");
        assert_eq!(
            round_trip(b"XBBf\x01\0\0\0\0\0\x80\x3f"),
            b"XBBf\x01\0\0\0\0\0\x80\x3f"
        );
        // htsjdk/src/main/java/htsjdk/samtools/SAMBinaryTagAndUnsignedArrayValue.java:35 throws.
        assert!(Attributes::parse(b"XBBF\x01\0\0\0\0\0\x80\x3f").is_err());
        assert_eq!(round_trip(b"XFf\0\0\xc0\x3f"), b"XFf\0\0\xc0\x3f");
        assert_eq!(round_trip(b"XAA\xe9"), b"XAA\xe9");
        // H is written as a signed byte array.
        assert_eq!(round_trip(b"XHHCAfe\0"), b"XHBc\x02\0\0\0\xca\xfe");
        assert!(Attributes::parse(b"XHHCAF\0").is_err());
        assert!(Attributes::parse(b"XHHZZ\0").is_err());
    }

    #[test]
    fn malformed_input_is_an_error() {
        assert!(Attributes::parse(b"XAc").is_err());
        assert!(Attributes::parse(b"XAq\0").is_err());
        assert!(Attributes::parse(b"XZZabc").is_err());
        assert!(Attributes::parse(b"XBBq\x01\0\0\0\0").is_err());
        assert!(Attributes::parse(b"XBBi\x02\0\0\0\0\0\0\0").is_err());
        assert!(Attributes::parse(b"X").is_err());
    }

    #[test]
    fn insert_and_remove() {
        let mut a = Attributes::parse(b"DTZLB\0RGZr\0").unwrap();
        assert_eq!(a.remove(*b"DT"), Some(TagValue::Str(b"LB")));
        assert_eq!(a.remove(*b"DT"), None);
        a.insert(*b"PG", TagValue::Str(b"MD"));
        let mut out = Vec::new();
        a.write(&mut out);
        assert_eq!(out, b"PGZMD\0RGZr\0");
    }
}
