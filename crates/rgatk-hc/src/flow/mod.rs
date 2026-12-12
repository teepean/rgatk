// Ported from GATK 4.6.2.0 HaplotypeCallerArgumentCollection.java (FlowMode),
// HaplotypeCallerEngine.java (minTailQuality), AssemblyBasedCallerArgumentCollection.java,
// AssemblyBasedCallerUtils.java and LikelihoodEngineArgumentCollection.java (Copyright Broad
// Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to
// Rust by rgatk contributors, 2026.

//! HaplotypeCaller's `--flow-mode ADVANCED` (Ultima reads): the values the mode resolves to.
//!
//! GATK's mode is a macro (`HaplotypeCallerArgumentCollection.FlowMode`, applied by
//! `ModeArgumentUtils.setArgValues` in `HaplotypeCaller.customCommandLineValidation`): it sets 15
//! options to its own values, except those given on the command line. rgatk's command line
//! accepts, under the mode, each visible mode option at its default or at the mode's value, and
//! each hidden one at the mode's value only (`rgatk::hc_options::HC_MODES`). So the visible ones
//! that can differ are the fields of [`FlowConfig`]; the others are the constants below.

pub mod allele_filter;
pub mod collapse;
pub mod haplotype;
pub mod key;
pub mod likelihood;
pub mod read;
pub mod read_group;

/// `--dynamic-read-disqualification-threshold` under the mode (GATK's default is 1.0).
pub const DYNAMIC_DISQUALIFICATION_THRESHOLD: f64 = 10.0;

/// `--flow-filter-alleles-sor-threshold`: the mode's value and GATK's default alike.
pub const FILTER_ALLELES_SOR_THRESHOLD: f64 = 3.0;

/// `--flow-filter-alleles-qual-threshold`: GATK's default (the mode does not set it).
pub const FILTER_ALLELES_QUAL_THRESHOLD: f64 = 30.0;

/// `--flow-assembly-collapse-hmer-size` under the mode: `DETERMINE_COLLAPSE_THRESHOLD`, the
/// largest `mc` of the header's read groups (AssemblyBasedCallerUtils.java:57).
pub const COLLAPSE_HMER_SIZE_FROM_RG: i32 = -1;

/// The flow-mode values a command line can still choose: each visible mode option, resolved as
/// GATK does (the value given, else the mode's).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FlowConfig {
    /// `--minimum-mapping-quality` (`MappingQualityReadFilter`): 1, or 20 given.
    pub min_mapping_quality: u8,
    /// `--mapping-quality-threshold-for-genotyping`: 1, or 20 given.
    pub genotyping_mapping_quality: u8,
    /// `--min-base-quality-score` (`-mbq`): 0, or 10 given.
    pub min_base_quality: u8,
    /// `--adaptive-pruning`.
    pub adaptive_pruning: bool,
    /// `--pruning-lod-threshold`: 3.0, or 2.302585092994046 given.
    pub pruning_lod_threshold: f64,
    /// `--enable-dynamic-read-disqualification-for-genotyping`.
    pub dynamic_disqualification: bool,
    /// `--apply-frd`.
    pub apply_frd: bool,
    /// `--flow-filter-alleles`.
    pub filter_alleles: bool,
}

impl FlowConfig {
    /// `--flow-mode ADVANCED` with none of its options given (FlowMode.ADVANCED and its parent
    /// STANDARD, HaplotypeCallerArgumentCollection.java:341-360).
    pub const ADVANCED: FlowConfig = FlowConfig {
        min_mapping_quality: 1,
        genotyping_mapping_quality: 1,
        min_base_quality: 0,
        adaptive_pruning: true,
        pruning_lod_threshold: 3.0,
        dynamic_disqualification: true,
        apply_frd: true,
        filter_alleles: true,
    };
}

/// How a run calls: GATK's normal mode or flow mode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EngineMode {
    Normal,
    Flow(FlowConfig),
}

/// GATK's defaults of the options the mode sets (normal mode).
const NORMAL_MIN_MAPPING_QUALITY: u8 = 20;
const NORMAL_GENOTYPING_MAPPING_QUALITY: u8 = 20;
const NORMAL_MIN_BASE_QUALITY: u8 = 10;

impl EngineMode {
    /// The mode of a run whose flow configuration is `flow` (`HcRunConfig::flow`).
    pub fn of(flow: Option<FlowConfig>) -> Self {
        flow.map_or(EngineMode::Normal, EngineMode::Flow)
    }

    /// `MappingQualityReadFilter`'s minimum.
    pub fn read_filter_min_mq(&self) -> u8 {
        match self {
            EngineMode::Normal => NORMAL_MIN_MAPPING_QUALITY,
            EngineMode::Flow(c) => c.min_mapping_quality,
        }
    }

    /// `--mapping-quality-threshold-for-genotyping`.
    pub fn genotyping_min_mq(&self) -> u8 {
        match self {
            EngineMode::Normal => NORMAL_GENOTYPING_MAPPING_QUALITY,
            EngineMode::Flow(c) => c.genotyping_mapping_quality,
        }
    }

    /// `--min-base-quality-score`.
    pub fn min_base_quality(&self) -> u8 {
        match self {
            EngineMode::Normal => NORMAL_MIN_BASE_QUALITY,
            EngineMode::Flow(c) => c.min_base_quality,
        }
    }

    /// `minTailQuality = (byte)(minBaseQualityScore - 1)` (HaplotypeCallerEngine.java:295): 9 in
    /// normal mode; under the mode's `-mbq 0` the byte −1, here 255.
    pub fn min_tail_quality(&self) -> u8 {
        (self.min_base_quality() as i8).wrapping_sub(1) as u8
    }

    /// The flow configuration, in flow mode.
    pub fn flow(&self) -> Option<&FlowConfig> {
        match self {
            EngineMode::Normal => None,
            EngineMode::Flow(c) => Some(c),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn engine_mode_values() {
        let n = EngineMode::Normal;
        assert_eq!(
            (
                n.read_filter_min_mq(),
                n.genotyping_min_mq(),
                n.min_base_quality(),
                n.min_tail_quality()
            ),
            (20, 20, 10, 9)
        );
        assert_eq!(n.flow(), None);
        let f = EngineMode::Flow(FlowConfig::ADVANCED);
        assert_eq!(
            (
                f.read_filter_min_mq(),
                f.genotyping_min_mq(),
                f.min_base_quality(),
                f.min_tail_quality()
            ),
            (1, 1, 0, 255)
        );
        assert_eq!(f.flow(), Some(&FlowConfig::ADVANCED));
        let mbq10 = EngineMode::Flow(FlowConfig {
            min_base_quality: 10,
            ..FlowConfig::ADVANCED
        });
        assert_eq!(mbq10.min_tail_quality(), 9);
        assert_eq!(EngineMode::of(None), EngineMode::Normal);
        assert_eq!(EngineMode::of(Some(FlowConfig::ADVANCED)), f);
    }
}
