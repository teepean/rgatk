//! Flow-mode arguments (Picard MarkDuplicatesForFlowArgumentCollection) and the `@PG` record
//! arguments.
use crate::error::MarkDupError;

/// The `@PG` records MarkDuplicates adds. Port of
/// picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:97-116
/// (`PROGRAM_RECORD_ID`, `PROGRAM_GROUP_VERSION`, `PROGRAM_GROUP_COMMAND_LINE`,
/// `PROGRAM_GROUP_NAME`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ProgramRecordArgs {
    /// `ID` of the new records (made unique against the header's); None (`PROGRAM_RECORD_ID
    /// null`): no `@PG` is added and every record's `PG` is left as it is.
    pub record_id: Option<String>,
    /// `PN`.
    pub group_name: String,
    /// `VN`; None: rgatk's version.
    pub group_version: Option<String>,
    /// `CL`; None: the run's command line.
    pub group_command_line: Option<String>,
}

impl Default for ProgramRecordArgs {
    fn default() -> Self {
        ProgramRecordArgs {
            record_id: Some("MarkDuplicates".to_string()),
            group_name: "MarkDuplicates".to_string(),
            group_version: None,
            group_command_line: None,
        }
    }
}

/// `TAGGING_POLICY`. Port of
/// picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:116
/// (`DuplicateTaggingPolicy`; default `DontTag`, :202).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TaggingPolicy {
    #[default]
    DontTag,
    /// Tags optical duplicates `DT:Z:SQ`. Flow mode finds none (optical duplicate indexes come
    /// only from pairs, MarkDuplicates.java:905), so it tags nothing. Java's null behaves the
    /// same (`!= DontTag` and `!= All`, MarkDuplicates.java:369-373).
    OpticalOnly,
    /// Also tags every other duplicate `DT:Z:LB`.
    All,
}

/// What pass 2 does to each record. Port of the options read in the output loop of
/// picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:365-425.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordEdits {
    /// `CLEAR_DT` (MarkDuplicates.java:205): remove every record's `DT` before tagging.
    pub clear_dt: bool,
    /// `ADD_PG_TAG_TO_READS` (picard/src/main/java/picard/sam/util/PGTagArgumentCollection.java:11):
    /// with a `PROGRAM_RECORD_ID`, set each record's `PG` to the new `@PG` it chains to; false
    /// leaves `PG` as it is (the `@PG` header records are still added).
    pub add_pg_tag_to_reads: bool,
    pub tagging_policy: TaggingPolicy,
    /// `REMOVE_DUPLICATES` (AbstractMarkDuplicatesCommandLineProgram.java:81): duplicates are
    /// counted in the metrics but not written.
    pub remove_duplicates: bool,
}

impl Default for RecordEdits {
    fn default() -> Self {
        RecordEdits {
            clear_dt: true,
            add_pg_tag_to_reads: true,
            tagging_policy: TaggingPolicy::DontTag,
            remove_duplicates: false,
        }
    }
}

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
