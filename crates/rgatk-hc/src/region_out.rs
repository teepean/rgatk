// Ported from GATK 4.6.2.0 AssemblyRegionWalker.java and IGVUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Region outputs: `--assembly-region-out` (`AssemblyRegionWalker.writeAssemblyRegion` through
//! `IGVUtils`, AssemblyRegionWalker.java:110-121, 209-216; IGVUtils.java) and the fields of GATK's
//! DEBUG line `Processing assembly region at <span> isActive: <bool> numReads: <n>`
//! (AssemblyRegionWalker.java:197).

use std::io::{self, Write};

use rgatk_java::jformat::format_fixed;

use crate::AssemblyRegion;

/// `IGVUtils.printIGVFormatRow`: `contig \t start-1 \t end \t feature`, then `\t%.5f` per value.
fn igv_row<W: Write + ?Sized>(
    w: &mut W,
    contig: &str,
    start: i32,
    end: i32,
    feature: &str,
    value: f64,
) -> io::Result<()> {
    writeln!(
        w,
        "{contig}\t{}\t{end}\t{feature}\t{}",
        start - 1,
        format_fixed(value, 5)
    )
}

/// `IGVUtils.printIGVFormatHeader(out, "line", "AssemblyRegions")`.
pub fn write_igv_header<W: Write + ?Sized>(w: &mut W) -> io::Result<()> {
    writeln!(w, "#track graphType=line")?;
    writeln!(w, "Chromosome\tStart\tEnd\tFeature\tAssemblyRegions")
}

/// `writeAssemblyRegion`: an `end-marker` row at the region's first base (0.0), then the
/// region's row `size=<span length>` with 1.0 (active) or -1.0 (inactive). `contig_name` is the
/// name of `region.span.contig`.
pub fn write_igv_rows<W: Write + ?Sized>(
    w: &mut W,
    region: &AssemblyRegion,
    contig_name: &str,
) -> io::Result<()> {
    let s = &region.span;
    igv_row(w, contig_name, s.start, s.start, "end-marker", 0.0)?;
    let size = format!("size={}", s.end - s.start + 1);
    let value = if s.active { 1.0 } else { -1.0 };
    igv_row(w, contig_name, s.start, s.end, &size, value)
}

/// `contig:start-end \t isActive \t numReads`: the fields of GATK's DEBUG line for the region
/// (`SimpleInterval.toString`, Java `boolean`, `getReads().size()`).
pub fn write_reads_row<W: Write + ?Sized>(
    w: &mut W,
    region: &AssemblyRegion,
    contig_name: &str,
) -> io::Result<()> {
    let s = &region.span;
    writeln!(
        w,
        "{contig_name}:{}-{}\t{}\t{}",
        s.start,
        s.end,
        s.active,
        region.reads.len()
    )
}
