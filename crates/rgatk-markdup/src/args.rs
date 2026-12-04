//! Flow-mode arguments (Picard MarkDuplicatesForFlowArgumentCollection).
use crate::error::MarkDupError;

/// Port of picard/.../MarkDuplicatesForFlowArgumentCollection.java:7
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FlowDupStrategy {
    FlowQualitySum,
    FlowEndQuality,
}

/// Port of picard/.../MarkDuplicatesForFlowArgumentCollection.java:11-50 (defaults)
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FlowArgs {
    pub dup_strategy: FlowDupStrategy,
    pub use_end_in_unpaired_reads: bool,
    pub use_unpaired_clipped_end: bool,
    pub unpaired_end_uncertainty: i32,
    pub unpaired_start_uncertainty: i32,
    pub skip_first_n_flows: i32,
    pub q_is_known_end: bool,
    pub effective_quality_threshold: i32,
}

impl Default for FlowArgs {
    fn default() -> Self {
        FlowArgs {
            dup_strategy: FlowDupStrategy::FlowQualitySum,
            use_end_in_unpaired_reads: false,
            use_unpaired_clipped_end: false,
            unpaired_end_uncertainty: 0,
            unpaired_start_uncertainty: 0,
            skip_first_n_flows: 0,
            q_is_known_end: false,
            effective_quality_threshold: 15,
        }
    }
}

impl FlowArgs {
    // Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:74
    pub fn validate(&self) -> Result<(), MarkDupError> {
        if self.unpaired_end_uncertainty != 0 && !self.use_end_in_unpaired_reads {
            return Err(MarkDupError::InvalidFlowArgs(
                "Invalid parameter combination. UNPAIRED_END_UNCERTAINTY can not be specified when USE_END_IN_UNPAIRED_READS not specified".to_string(),
            ));
        }
        Ok(())
    }
}
