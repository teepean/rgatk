//! Checks a BAM index (`.bai`) or CRAM index (`.crai`) against the file it indexes: every query
//! must return what a full scan finds. Meant for test-sized files (one query per placed record).

use std::path::Path;

use anyhow::{Context, Result};
use noodles::core::Region;
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, cram, sam};

use crate::alignment::{detect_format, repository, AlignmentFormat};

/// The records of one file, by reference sequence (`None`: unplaced).
struct Scan {
    header: sam::Header,
    by_reference: Vec<Vec<RecordBuf>>,
    unplaced: usize,
}

fn scan(records: Vec<std::io::Result<RecordBuf>>, header: sam::Header) -> Result<Scan> {
    let mut by_reference = vec![Vec::new(); header.reference_sequences().len()];
    let mut unplaced = 0;
    for r in records {
        let r = r?;
        match r.reference_sequence_id() {
            Some(id) => by_reference
                .get_mut(id)
                .context("record on a reference sequence missing from the header")?
                .push(r),
            None => unplaced += 1,
        }
    }
    Ok(Scan {
        header,
        by_reference,
        unplaced,
    })
}

/// Queries the index answers: a whole reference sequence, one record's own interval, and the
/// unplaced unmapped records.
trait Queries {
    fn query(&mut self, header: &sam::Header, region: &Region) -> Result<Vec<RecordBuf>>;
    /// Records the unmapped query returns that have no reference sequence.
    fn unplaced(&mut self, header: &sam::Header) -> Result<usize>;
}

struct BamQueries(bam::io::IndexedReader<noodles::bgzf::io::Reader<std::fs::File>>);

impl Queries for BamQueries {
    fn query(&mut self, header: &sam::Header, region: &Region) -> Result<Vec<RecordBuf>> {
        let mut out = Vec::new();
        for r in self.0.query(header, region)?.records() {
            out.push(RecordBuf::try_from_alignment_record(header, &r?)?);
        }
        Ok(out)
    }

    fn unplaced(&mut self, header: &sam::Header) -> Result<usize> {
        let mut n = 0;
        for r in self.0.query_unmapped()? {
            let r = RecordBuf::try_from_alignment_record(header, &r?)?;
            n += usize::from(r.reference_sequence_id().is_none());
        }
        Ok(n)
    }
}

struct CramQueries(cram::io::IndexedReader<std::fs::File>);

impl Queries for CramQueries {
    fn query(&mut self, header: &sam::Header, region: &Region) -> Result<Vec<RecordBuf>> {
        let mut out = Vec::new();
        for r in self.0.query(header, region)?.records() {
            out.push(r?);
        }
        Ok(out)
    }

    fn unplaced(&mut self, header: &sam::Header) -> Result<usize> {
        // Without an unplaced entry noodles seeks to the end of the file and fails reading a
        // container there.
        if self
            .0
            .index()
            .iter()
            .all(|r| r.reference_sequence_id().is_some())
        {
            return Ok(0);
        }
        let mut n = 0;
        for r in self.0.query_unmapped(header)? {
            n += usize::from(r?.reference_sequence_id().is_none());
        }
        Ok(n)
    }
}

/// Checks that `index` (BAI for a BAM, CRAI for a CRAM, which needs `reference`) answers queries
/// on `alignment` as a full scan does: per `@SQ`, querying the whole sequence returns exactly the
/// scan's records on it, in order; querying each placed record's own interval returns that
/// record; the unmapped query returns as many unplaced records as the scan has. Returns the
/// problems found (empty: the index is good).
pub fn check_index(
    alignment: &Path,
    index: &Path,
    reference: Option<&Path>,
) -> Result<Vec<String>> {
    let (scan, mut queries): (Scan, Box<dyn Queries>) = match detect_format(alignment)? {
        AlignmentFormat::Bam => {
            let mut reader = bam::io::reader::Builder.build_from_path(alignment)?;
            let header = reader.read_header()?;
            let scan = scan(reader.record_bufs(&header).collect::<Vec<_>>(), header)?;
            let bai = bam::bai::fs::read(index)
                .with_context(|| format!("reading {}", index.display()))?;
            let indexed = bam::io::indexed_reader::Builder::default()
                .set_index(bai)
                .build_from_path(alignment)?;
            (scan, Box::new(BamQueries(indexed)))
        }
        AlignmentFormat::Cram => {
            let reference = reference.context("a CRAM index check needs the reference")?;
            let mut reader = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repository(reference)?)
                .build_from_path(alignment)?;
            let header = reader.read_header()?;
            let scan = scan(reader.records(&header).collect::<Vec<_>>(), header)?;
            let crai = cram::crai::fs::read(index)
                .with_context(|| format!("reading {}", index.display()))?;
            let indexed = cram::io::indexed_reader::Builder::default()
                .set_reference_sequence_repository(repository(reference)?)
                .set_index(crai)
                .build_from_path(alignment)?;
            (scan, Box::new(CramQueries(indexed)))
        }
    };
    let header = &scan.header;
    let mut problems = Vec::new();
    for ((name, _), expected) in header.reference_sequences().iter().zip(&scan.by_reference) {
        let name = String::from_utf8_lossy(name).into_owned();
        let got = queries.query(header, &Region::new(name.as_str(), ..))?;
        if &got != expected {
            problems.push(format!(
                "{name}: the query returned {} records, the scan has {}",
                got.len(),
                expected.len()
            ));
        }
        for r in expected {
            let (Some(start), Some(end)) = (r.alignment_start(), r.alignment_end()) else {
                continue;
            };
            let end = end.max(start);
            let region = Region::new(name.as_str(), start..=end);
            if !queries.query(header, &region)?.contains(r) {
                problems.push(format!(
                    "{name}:{start}-{end}: the query misses read {}",
                    r.name().map(|n| n.to_string()).unwrap_or_default()
                ));
            }
        }
    }
    let unplaced = queries.unplaced(header)?;
    if unplaced != scan.unplaced {
        problems.push(format!(
            "the unmapped query returned {unplaced} unplaced records, the scan has {}",
            scan.unplaced
        ));
    }
    Ok(problems)
}
