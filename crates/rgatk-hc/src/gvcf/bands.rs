// Ported from GATK 4.6.2.0 GVCFBlockCombiner.java (parsePartitions, rangeToVCFHeaderLine),
// HaplotypeCallerArgumentCollection.java (the GVCFGQBands default) and HaplotypeCallerEngine.java
// (makeVCFWriter: the GQBands error) (Copyright Broad Institute, Inc.; Apache License 2.0, see
// LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The GVCF GQ bands: `-GQB`/`--gvcf-gq-bands` and the `[lo, hi)` partitions GATK builds from
//! them.

use crate::error::HcError;

/// `VCFConstants.MAX_GENOTYPE_QUAL`.
pub const MAX_GENOTYPE_QUAL: i32 = 99;

/// `HaplotypeCallerArgumentCollection.GVCFGQBands`' default: `1..=60, 70, 80, 90, 99`.
pub const DEFAULT_GQ_BANDS: [i32; 64] = {
    let mut b = [0; 64];
    let mut i = 0;
    while i < 60 {
        b[i] = i as i32 + 1;
        i += 1;
    }
    b[60] = 70;
    b[61] = 80;
    b[62] = 90;
    b[63] = 99;
    b
};

/// The GVCF writer's options: the GQ band bounds (`-GQB`) and `--floor-blocks`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GvcfOptions {
    pub bands: Vec<i32>,
    pub floor_blocks: bool,
}

impl Default for GvcfOptions {
    /// GATK's defaults: [`DEFAULT_GQ_BANDS`], no `--floor-blocks`.
    fn default() -> Self {
        GvcfOptions {
            bands: DEFAULT_GQ_BANDS.to_vec(),
            floor_blocks: false,
        }
    }
}

fn malformed(message: String) -> HcError {
    HcError::BadArgument {
        name: "GQBands".to_owned(),
        message: format!("are malformed: {message}"),
    }
}

/// `GVCFBlockCombiner.parsePartitions`: the `[lo, hi)` partitions `[0, b1), [b1, b2), …`, plus
/// `[last, 100)` when the last bound is at most 99. An empty list, a negative bound, a bound
/// above 100, a bound below the previous one, or one equal to it (the previous bound starts at
/// 0, so a first bound of 0 is a duplicate) is an error, rendered as
/// `HaplotypeCallerEngine.makeVCFWriter` renders it:
/// `Argument GQBands has a bad value: are malformed: <GATK's message>`.
pub fn parse_partitions(bands: &[i32]) -> Result<Vec<(i32, i32)>, HcError> {
    if bands.is_empty() {
        // Utils.nonEmpty(collection)
        return Err(malformed(
            "The collection is empty: collection must not be null or empty.".to_owned(),
        ));
    }
    let mut out = Vec::with_capacity(bands.len() + 1);
    let mut last = 0;
    for &value in bands {
        if value < 0 {
            return Err(malformed(
                "The list of GQ partitions contains a non-positive integer.".to_owned(),
            ));
        } else if value > MAX_GENOTYPE_QUAL + 1 {
            return Err(malformed(format!(
                "The value {value} in the list of GQ partitions is greater than \
                 VCFConstants.MAX_GENOTYPE_QUAL + 1 = {}.",
                MAX_GENOTYPE_QUAL + 1
            )));
        } else if value < last {
            return Err(malformed(format!(
                "The list of GQ partitions is out of order. Previous value is {last} but the next \
                 is {value}."
            )));
        } else if value == last {
            return Err(malformed(format!(
                "The value {value} appears more than once in the list of GQ partitions."
            )));
        }
        out.push((last, value));
        last = value;
    }
    if last <= MAX_GENOTYPE_QUAL {
        out.push((last, MAX_GENOTYPE_QUAL + 1));
    }
    Ok(out)
}

/// `GVCFBlockCombiner.rangeToVCFHeaderLine` as written:
/// `##GVCFBlock<lo>-<hi>=minGQ=<lo>(inclusive),maxGQ=<hi>(exclusive)`.
pub fn gvcf_block_header_line(lo: i32, hi: i32) -> String {
    format!("##GVCFBlock{lo}-{hi}=minGQ={lo}(inclusive),maxGQ={hi}(exclusive)")
}
