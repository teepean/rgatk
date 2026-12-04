//! Metrics file layout (placeholder; implemented in a later task).
//!
//! Column order observed in the GATK 4.6.2.0 golden files (`tests/golden/markdup/*.metrics.txt`),
//! class `picard.sam.FlowBasedDuplicationMetrics`. The golden files win over any other source:
//!
//! UNPAIRED_WITH_TLEN, UNPAIRED_DUPS_WITHOUT_TLEN, UNPAIRED_DUPS_WITH_TLEN,
//! UNPAIRED_DUP_RATE_WITHOUT_TLEN, UNPAIRED_DUP_RATE_WITH_TLEN, LIBRARY,
//! UNPAIRED_READS_EXAMINED, READ_PAIRS_EXAMINED, SECONDARY_OR_SUPPLEMENTARY_RDS, UNMAPPED_READS,
//! UNPAIRED_READ_DUPLICATES, READ_PAIR_DUPLICATES, READ_PAIR_OPTICAL_DUPLICATES,
//! PERCENT_DUPLICATION, ESTIMATED_LIBRARY_SIZE
//!
//! The five flow fields come first, then LIBRARY and the standard `DuplicationMetrics` columns
//! (the library column is the sixth, between the flow fields and the standard ones).
