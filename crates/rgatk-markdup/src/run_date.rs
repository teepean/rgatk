//! The `@RG DT` (run date) rewrite htsjdk performs when it parses a SAM header.
//!
//! htsjdk/src/main/java/htsjdk/samtools/SAMTextHeaderCodec.java:186 parses every read group's
//! `DT` with `TextTagCodec.decodeDate` and stores `date.toString()` back, so GATK's output header
//! carries the date re-formatted as `yyyy-MM-dd'T'HH:mm:ssZ` in the JVM's default time zone
//! (`TZ`, else the system zone) with milliseconds truncated (`Iso8601Date`).
//!
//! `decodeDate` tries htsjdk's `DateParser` (ported here), then `DateFormat.getDateTimeInstance()`
//! and `new Date(String)`; when all fail the value is kept verbatim. The two `java.text` /
//! `java.util` fallbacks are not ported: a value `DateParser` rejects is kept verbatim when it has
//! no numeric character (both fallbacks need a number, so it is unparseable to Java too) and is
//! otherwise an `UnsupportedRunDate` error rather than a silently different header.
//!
//! `get_calendar` is derived from W3C Jigsaw's DateParser.java via htsjdk:
//! Copyright World Wide Web Consortium, (Massachusetts Institute of Technology, Institut National
//! de Recherche en Informatique et en Automatique, Keio University). All Rights Reserved.
//! http://www.w3.org/Consortium/Legal/ (full notice and list of changes in NOTICE).

use std::fmt::Write as _;

use bstr::BString;
use noodles::sam;
use noodles::sam::header::record::value::map::read_group::tag::PRODUCED_AT;

use crate::error::MarkDupError;

const MS_PER_SECOND: i64 = 1000;
const MS_PER_MINUTE: i64 = 60 * MS_PER_SECOND;
const MS_PER_HOUR: i64 = 60 * MS_PER_MINUTE;
const MS_PER_DAY: i64 = 24 * MS_PER_HOUR;

/// Years accepted after normalisation (UTC and local). Outside it Java's Julian/Gregorian cutover,
/// local mean time offsets and `yyyy` padding/era rules would need porting.
const SUPPORTED_YEARS: std::ops::RangeInclusive<i64> = 1900..=9999;

/// Why `DateParser.parse` failed.
#[derive(Debug, PartialEq, Eq)]
enum ParseFailure {
    /// `InvalidDateException` (or `NumberFormatException` wrapped in it): Java tries its fallbacks.
    Invalid,
    /// `NoSuchElementException` escapes `decodeDate` (a `.` with nothing after it): GATK fails.
    Crash,
}

/// Java `StringTokenizer(s, "-T:.+Z", true)`: delimiters are returned as one-char tokens.
struct Tokens<'a> {
    s: &'a str,
}

impl<'a> Tokens<'a> {
    fn has_more(&self) -> bool {
        !self.s.is_empty()
    }

    fn next(&mut self) -> Option<&'a str> {
        let is_delim = |c: char| "-T:.+Z".contains(c);
        let first = self.s.chars().next()?;
        let end = if is_delim(first) {
            first.len_utf8()
        } else {
            self.s.find(is_delim).unwrap_or(self.s.len())
        };
        let (tok, rest) = self.s.split_at(end);
        self.s = rest;
        Some(tok)
    }
}

/// Java `Integer.parseInt` for a token without sign characters (they are delimiters); overflow
/// is a `NumberFormatException`, i.e. `Invalid`. Non-ASCII digits, which Java also accepts, give
/// `Invalid` here and then an error in [`rewrite_run_date_with`] (the value has a numeric char).
fn parse_int(tok: &str) -> Result<i64, ParseFailure> {
    if tok.is_empty() || !tok.bytes().all(|b| b.is_ascii_digit()) {
        return Err(ParseFailure::Invalid);
    }
    let digits = tok.trim_start_matches('0');
    if digits.len() > 10 {
        return Err(ParseFailure::Invalid);
    }
    let v: i64 = if digits.is_empty() {
        0
    } else {
        digits.parse().map_err(|_| ParseFailure::Invalid)?
    };
    if v > i64::from(i32::MAX) {
        return Err(ParseFailure::Invalid);
    }
    Ok(v)
}

/// `check(st, token)`: false at end of input, true if the next token is `token`, else invalid.
fn check(st: &mut Tokens, token: &str) -> Result<bool, ParseFailure> {
    match st.next() {
        None => Ok(false),
        Some(t) if t == token => Ok(true),
        Some(_) => Err(ParseFailure::Invalid),
    }
}

/// The fields `DateParser.getCalendar` sets on a cleared, lenient UTC `GregorianCalendar`
/// (unset fields keep the epoch defaults), plus the zone adjustment it `add`s.
struct Fields {
    year: i64,
    month0: i64,
    day: i64,
    hour: i64,
    minute: i64,
    second: i64,
    millis: i64,
    adjust_ms: i64,
}

impl Default for Fields {
    fn default() -> Self {
        Fields {
            year: 1970,
            month0: 0,
            day: 1,
            hour: 0,
            minute: 0,
            second: 0,
            millis: 0,
            adjust_ms: 0,
        }
    }
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/util/DateParser.java:96 (`getCalendar`).
fn get_calendar(isodate: &str) -> Result<Fields, ParseFailure> {
    let mut st = Tokens { s: isodate };
    let mut f = Fields::default();
    // Year
    match st.next() {
        Some(t) => f.year = parse_int(t)?,
        None => return Ok(f),
    }
    // Month
    if check(&mut st, "-")? && st.has_more() {
        f.month0 = parse_int(st.next().unwrap())? - 1;
    } else {
        return Ok(f);
    }
    // Day
    if check(&mut st, "-")? && st.has_more() {
        f.day = parse_int(st.next().unwrap())?;
    } else {
        return Ok(f);
    }
    // Hour (when absent: hour, minute, second, millisecond = 0, the defaults)
    if check(&mut st, "T")? && st.has_more() {
        f.hour = parse_int(st.next().unwrap())?;
    } else {
        return Ok(f);
    }
    // Minutes
    if check(&mut st, ":")? && st.has_more() {
        f.minute = parse_int(st.next().unwrap())?;
    } else {
        return Ok(f);
    }
    // Seconds (optional from here on)
    let Some(mut tok) = st.next() else {
        return Ok(f);
    };
    if tok == ":" {
        let Some(sec) = st.next() else {
            return Err(ParseFailure::Invalid); // "No secondes specified"
        };
        f.second = parse_int(sec)?;
        let Some(t) = st.next() else {
            return Ok(f);
        };
        tok = t;
        if tok == "." {
            // st.nextToken() with nothing left throws NoSuchElementException.
            let nt = st.next().ok_or(ParseFailure::Crash)?;
            let mut nt = nt.to_string();
            while nt.chars().count() < 3 {
                nt.push('0');
            }
            let nt: String = nt.chars().take(3).collect();
            f.millis = parse_int(&nt)?;
            let Some(t) = st.next() else {
                return Ok(f);
            };
            tok = t;
        }
    }
    // Timezone
    if tok != "Z" {
        if tok != "+" && tok != "-" {
            return Err(ParseFailure::Invalid); // "only Z, + or - allowed"
        }
        let plus = tok == "+";
        let Some(h) = st.next() else {
            return Err(ParseFailure::Invalid); // "Missing hour field"
        };
        let mut tzhour = parse_int(h)?;
        let mut tzmin = 0;
        if check(&mut st, ":")? && st.has_more() {
            tzmin = parse_int(st.next().unwrap())?;
        } else if tzhour >= 100 {
            tzmin = tzhour % 100;
            tzhour /= 100;
        }
        let delta = tzhour * MS_PER_HOUR + tzmin * MS_PER_MINUTE;
        f.adjust_ms = if plus { -delta } else { delta };
    }
    Ok(f)
}

/// Days from 1970-01-01 to the proleptic Gregorian civil date (H. Hinnant's algorithm).
fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (m + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// (year, month, day) of a day count from 1970-01-01.
fn civil_from_days(z: i64) -> (i64, i64, i64) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

/// Milliseconds since the epoch of the lenient calendar (`getTime()` after the zone `add`s), or
/// None when the normalised year is outside [`SUPPORTED_YEARS`].
fn epoch_millis(f: &Fields) -> Option<i64> {
    let year = f.year + f.month0.div_euclid(12);
    let month = f.month0.rem_euclid(12) + 1;
    if !SUPPORTED_YEARS.contains(&year) {
        return None;
    }
    let days = days_from_civil(year, month, 1) + (f.day - 1);
    let ms = days * MS_PER_DAY
        + f.hour * MS_PER_HOUR
        + f.minute * MS_PER_MINUTE
        + f.second * MS_PER_SECOND
        + f.millis
        + f.adjust_ms;
    let (y, _, _) = civil_from_days(ms.div_euclid(MS_PER_DAY));
    SUPPORTED_YEARS.contains(&y).then_some(ms)
}

/// `SimpleDateFormat("yyyy-MM-dd'T'HH:mm:ssZ").format(date)` in a zone whose offset at that
/// instant is `offset_seconds`.
fn format_iso8601(ms: i64, offset_seconds: i32) -> Option<String> {
    let local = ms + i64::from(offset_seconds) * MS_PER_SECOND;
    let (y, mo, d) = civil_from_days(local.div_euclid(MS_PER_DAY));
    if !SUPPORTED_YEARS.contains(&y) {
        return None;
    }
    let tod = local.rem_euclid(MS_PER_DAY);
    let (h, mi, s) = (
        tod / MS_PER_HOUR,
        tod % MS_PER_HOUR / MS_PER_MINUTE,
        tod % MS_PER_MINUTE / MS_PER_SECOND,
    );
    // 'Z': (ZONE_OFFSET + DST_OFFSET) / 60000 in Java int division, then sign and HHMM.
    let mut minutes = offset_seconds / 60;
    let sign = if minutes < 0 {
        minutes = -minutes;
        '-'
    } else {
        '+'
    };
    let mut out = String::with_capacity(24);
    write!(
        out,
        "{y:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{s:02}{sign}{:04}",
        (minutes / 60) * 100 + minutes % 60
    )
    .unwrap();
    Some(out)
}

/// The `DT` value GATK writes for an input `DT` value, given the JVM default zone's UTC offset at
/// an instant (`offset_at(epoch_millis)` in seconds).
///
/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMTextHeaderCodec.java:186 with
/// htsjdk/src/main/java/htsjdk/samtools/TextTagCodec.java:322 (`decodeDate`, first branch) and
/// htsjdk/src/main/java/htsjdk/samtools/util/Iso8601Date.java (millisecond truncation, format).
pub fn rewrite_run_date_with(
    value: &str,
    offset_at: impl Fn(i64) -> i32,
) -> Result<String, MarkDupError> {
    let unsupported = |why: &str| MarkDupError::UnsupportedRunDate {
        value: value.to_string(),
        reason: why.to_string(),
    };
    match get_calendar(value) {
        Ok(f) => {
            let ms = epoch_millis(&f).ok_or_else(|| unsupported("year outside 1900-9999"))?;
            // Iso8601Date.truncateMilliseconds: time - time % 1000 (Java remainder).
            let ms = ms - ms % MS_PER_SECOND;
            format_iso8601(ms, offset_at(ms)).ok_or_else(|| unsupported("year outside 1900-9999"))
        }
        Err(ParseFailure::Crash) => Err(unsupported(
            "htsjdk fails on it (NoSuchElementException after '.')",
        )),
        Err(ParseFailure::Invalid) if !value.chars().any(char::is_numeric) => {
            // Not a date to DateFormat or Date.parse either: htsjdk keeps the string.
            Ok(value.to_string())
        }
        Err(ParseFailure::Invalid) => Err(unsupported(
            "not ISO 8601; GATK would try java.text.DateFormat and java.util.Date parsing, which rgatk does not port",
        )),
    }
}

/// [`rewrite_run_date_with`] in the process's default time zone (`TZ`, else the system zone; UTC
/// if neither can be loaded), as the JVM picks its default zone.
pub fn rewrite_run_date(value: &str) -> Result<String, MarkDupError> {
    let tz = jiff::tz::TimeZone::system();
    rewrite_run_date_with(value, |ms| {
        jiff::Timestamp::from_millisecond(ms)
            .map(|t| tz.to_offset(t).seconds())
            .unwrap_or(0)
    })
}

/// Every `@RG DT` value of an input header as htsjdk writes it back after parsing the header
/// (htsjdk/src/main/java/htsjdk/samtools/SAMTextHeaderCodec.java:186), by read group ID.
///
/// GATK parses the header when it opens the input, so an unsupported value fails the run before
/// any record is read; `run` computes this before pass 1 for the same reason and pass 2 applies it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ReadGroupRunDates {
    /// (read group ID, rewritten `DT`) for each read group whose `DT` changes.
    changed: Vec<(BString, BString)>,
}

impl ReadGroupRunDates {
    /// Rewrites every read group's `DT` in the process's default time zone (`rewrite_run_date`).
    pub fn from_header(header: &sam::Header) -> Result<Self, MarkDupError> {
        let mut changed = Vec::new();
        for (id, rg) in header.read_groups() {
            if let Some(value) = rg.other_fields().get(&PRODUCED_AT) {
                let text = crate::record::latin1(value.as_ref());
                let rewritten = rewrite_run_date(&text)?;
                if rewritten != text {
                    changed.push((id.clone(), BString::from(rewritten.into_bytes())));
                }
            }
        }
        Ok(ReadGroupRunDates { changed })
    }

    /// Puts the rewritten values into `header` (the input header pass 2 copies).
    pub fn apply(&self, header: &mut sam::Header) {
        for (id, value) in &self.changed {
            if let Some(rg) = header.read_groups_mut().get_mut(id) {
                rg.other_fields_mut().insert(PRODUCED_AT, value.clone());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn utc(v: &str) -> String {
        rewrite_run_date_with(v, |_| 0).unwrap()
    }

    #[test]
    fn iso_forms_in_utc() {
        assert_eq!(utc("2024-01-11T14:03:56-0800"), "2024-01-11T22:03:56+0000");
        assert_eq!(utc("2019-03-14"), "2019-03-14T00:00:00+0000");
        assert_eq!(utc("2024"), "2024-01-01T00:00:00+0000");
        assert_eq!(utc(""), "1970-01-01T00:00:00+0000");
        assert_eq!(
            utc("2024-01-11T14:03:56.789+05:30"),
            "2024-01-11T08:33:56+0000"
        );
        assert_eq!(utc("2024-01-11T14:03:56.5-1"), "2024-01-11T15:03:56+0000");
        assert_eq!(utc("2024-13-40T25:61:61Z"), "2025-02-10T02:02:01+0000");
        assert_eq!(utc("1969-12-31T23:59:59.999Z"), "1970-01-01T00:00:00+0000");
        assert_eq!(utc("2024-03-10T05:30:00Zjunk"), "2024-03-10T05:30:00+0000");
    }

    #[test]
    fn offsets_are_formatted_as_java_does() {
        let f = |off| rewrite_run_date_with("2024-01-11T14:03:56Z", |_| off).unwrap();
        assert_eq!(f(-12_600), "2024-01-11T10:33:56-0330");
        assert_eq!(f(7_200), "2024-01-11T16:03:56+0200");
        // Seconds in an offset are dropped from 'Z' (int division by 60000) but shift the time.
        assert_eq!(f(-2_670), "2024-01-11T13:19:26-0044");
    }

    #[test]
    fn unparseable_values() {
        assert_eq!(utc("Unknown run date"), "Unknown run date");
        for bad in [
            "11/01/2024",
            "2024-01-11T14:03:56.",
            "Jan 11, 2024",
            "1850-01-01",
        ] {
            assert!(
                matches!(
                    rewrite_run_date_with(bad, |_| 0),
                    Err(MarkDupError::UnsupportedRunDate { .. })
                ),
                "{bad}"
            );
        }
    }
}
