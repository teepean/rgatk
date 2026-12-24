//! Read-name parser (default READ_NAME_REGEX optimized path).
use crate::read_ends::ReadEnds;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NumberFormatError(pub String);

/// Port of picard/src/main/java/picard/sam/util/ReadNameParser.java (default-regex path
/// with last-name cache).
#[derive(Debug, Default)]
pub struct ReadNameParser {
    read_name_stored: Option<Vec<u8>>,
    tile_stored: i16,
    x_stored: i32,
    y_stored: i32,
}

impl ReadNameParser {
    pub fn new() -> Self {
        ReadNameParser {
            read_name_stored: None,
            tile_stored: -1,
            x_stored: -1,
            y_stored: -1,
        }
    }

    /// Port of picard/src/main/java/picard/sam/util/ReadNameParser.java:83,135 (readLocationInformation,
    /// optimized default branch) and addLocationInformation.
    pub fn add_location_information(&mut self, name: &[u8], ends: &mut ReadEnds) -> bool {
        if self.read_name_stored.as_deref() != Some(name) {
            let mut t = [0i32; 3];
            match Self::get_last_three_fields(name, &mut t) {
                Ok(f) if f == 5 || f == 7 => {
                    // PhysicalLocationInt (Picard 3.5.0; its 3.4.0 cast x and y to short): tile is a
                    // short, x and y are ints.
                    ends.tile = t[0] as i16;
                    ends.x = t[1];
                    ends.y = t[2];
                    self.read_name_stored = Some(name.to_vec());
                    self.tile_stored = ends.tile;
                    self.x_stored = ends.x;
                    self.y_stored = ends.y;
                    true
                }
                _ => false,
            }
        } else {
            ends.tile = self.tile_stored;
            ends.x = self.x_stored;
            ends.y = self.y_stored;
            true
        }
    }

    /// Port of picard/src/main/java/picard/sam/util/ReadNameParser.java:160 (getLastThreeFields), delim ':'.
    pub fn get_last_three_fields(
        name: &[u8],
        tokens: &mut [i32; 3],
    ) -> Result<i32, NumberFormatError> {
        let delim = b':';
        let mut tokens_idx: i32 = 2;
        let mut num_fields: i32 = 0;
        let mut end_idx = name.len();
        let mut i: i64 = name.len() as i64 - 1;
        while 0 <= i && 0 <= tokens_idx {
            let iu = i as usize;
            if name[iu] == delim || iu == 0 {
                num_fields += 1;
                let start = if iu == 0 { 0 } else { iu + 1 };
                tokens[tokens_idx as usize] = Self::rapid_parse_int(&name[start..end_idx])?;
                tokens_idx -= 1;
                end_idx = iu;
            }
            i -= 1;
        }
        while 0 <= i {
            let iu = i as usize;
            if name[iu] == delim || iu == 0 {
                num_fields += 1;
            }
            i -= 1;
        }
        if num_fields < 3 {
            *tokens = [-1, -1, -1];
            Ok(-1)
        } else {
            Ok(num_fields)
        }
    }

    /// Port of picard/src/main/java/picard/sam/util/ReadNameParser.java:194 (rapidParseInt).
    pub fn rapid_parse_int(s: &[u8]) -> Result<i32, NumberFormatError> {
        let mut val: i32 = 0;
        let mut i = 0;
        let mut neg = false;
        if !s.is_empty() && s[0] == b'-' {
            i = 1;
            neg = true;
        }
        let mut has_digits = false;
        while i < s.len() {
            let ch = s[i];
            if ch.is_ascii_digit() {
                val = val.wrapping_mul(10).wrapping_add((ch - b'0') as i32);
                has_digits = true;
            } else {
                break;
            }
            i += 1;
        }
        if !has_digits {
            return Err(NumberFormatError(format!(
                "String '{}' did not start with a parsable number.",
                String::from_utf8_lossy(s)
            )));
        }
        Ok(if neg { val.wrapping_neg() } else { val })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(name: &str) -> (bool, ReadEnds) {
        let mut e = ReadEnds::default();
        let ok = ReadNameParser::new().add_location_information(name.as_bytes(), &mut e);
        (ok, e)
    }

    #[test]
    fn seven_field_name_sets_tile_x_y() {
        let (ok, e) = parse("A:1:FC:1:1101:200:300");
        assert!(ok);
        assert_eq!((e.tile, e.x, e.y), (1101, 200, 300));
    }

    #[test]
    fn five_field_name() {
        let (ok, e) = parse("FC:1:1101:200:300");
        assert!(ok);
        assert_eq!((e.tile, e.x, e.y), (1101, 200, 300));
    }

    #[test]
    fn three_field_name_is_not_location() {
        let (ok, e) = parse("a:5:7");
        assert!(!ok);
        assert_eq!(e, ReadEnds::default());
    }

    #[test]
    fn non_numeric_field_is_not_location() {
        let (ok, e) = parse("A:1:FC:1:1101:200:y");
        assert!(!ok);
        assert_eq!(e, ReadEnds::default());
    }

    #[test]
    fn x_and_y_above_short_are_kept() {
        let (ok, e) = parse("A:1:FC:1:1101:70000:100005");
        assert!(ok);
        assert_eq!((e.x, e.y), (70000, 100005));
    }

    #[test]
    fn repeat_name_uses_cache() {
        let mut p = ReadNameParser::new();
        let mut e = ReadEnds::default();
        assert!(p.add_location_information(b"A:1:FC:1:1101:200:300", &mut e));
        let mut e2 = ReadEnds::default();
        assert!(p.add_location_information(b"A:1:FC:1:1101:200:300", &mut e2));
        assert_eq!((e2.tile, e2.x, e2.y), (1101, 200, 300));
        // failure does not disturb cache
        let mut e3 = ReadEnds::default();
        assert!(!p.add_location_information(b"bad", &mut e3));
        assert!(p.add_location_information(b"A:1:FC:1:1101:200:300", &mut e3));
        assert_eq!((e3.tile, e3.x, e3.y), (1101, 200, 300));
    }

    #[test]
    fn rapid_parse_int_semantics() {
        assert_eq!(ReadNameParser::rapid_parse_int(b"12ab"), Ok(12));
        assert_eq!(ReadNameParser::rapid_parse_int(b"-7"), Ok(-7));
        assert!(ReadNameParser::rapid_parse_int(b"-").is_err());
        assert!(ReadNameParser::rapid_parse_int(b"").is_err());
        assert_eq!(ReadNameParser::rapid_parse_int(b"4294967297"), Ok(1));
    }
}
