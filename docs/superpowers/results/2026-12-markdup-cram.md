# CRAM I/O and GATK/Picard command-line compatibility: results

GATK 4.6.2.0 (Picard 3.4.0, htsjdk 4.2.0). Paths below are relative to `reference/picard/src/main/java/picard/sam/markduplicates/`
unless they name another repository.

## Options with no effect in flow mode

rgatk accepts these options at any value GATK parses and ignores them (`NoEffect` in
`crates/rgatk/src/markdup_options.rs`, which carries the same citations). The evidence is the
Java source: flow mode rejects pairs and the fixtures are single-end, so no golden can show an
optical or scoring effect. The golden cases `scoring_total`, `scoring_random` and
`remove_seq_dups` (every fixture), `optical` (`read_names`) and `tag_optical` (`basic`) in
`tests/fixtures/markdup/cases.tsv` only guard against regressions: GATK's output and metrics for
them equal its `wgse` run on the same input record for record (checked when the goldens were made;
45 runs).

Why optical duplicates never exist in flow mode: `MarkDuplicatesForFlowHelper.generateDuplicateIndexes`
(`MarkDuplicatesForFlowHelper.java:84`) replaces `MarkDuplicates.generateDuplicateIndexes`
(`MarkDuplicates.java:739`, whose `handleChunk` calls `markDuplicatePairs`, `:751-757`, `:801`).
It throws if any pair was collected (`MarkDuplicatesForFlowHelper.java:87-88`; `buildReadEnds`
already throws on a paired read with a mapped mate, `:172-173`) and marks only fragments
(`markDuplicateFragments`, `:134`, `:150`; `MarkDuplicates.java:954`, which has no optical code).
Optical detection (`AbstractMarkDuplicatesCommandLineProgram.trackOpticalDuplicates`, called only
at `MarkDuplicates.java:892`) and the optical duplicate indexes (filled only at
`MarkDuplicates.java:905-912`) both live in `markDuplicatePairs`.

| Option | Java lines | Why no effect in flow mode |
|---|---|---|
| `DUPLICATE_SCORING_STRATEGY` (`-DS`) | `MarkDuplicates.java:247`, `:665`, `:615`, `:647`; `MarkDuplicatesForFlowHelper.java:183`, `:346-366`; htsjdk `DuplicateScoringStrategy.java:73-116` | `MarkDuplicates.buildReadEnds` stores the strategy's score (`:665`), then `MarkDuplicatesForFlowHelper.buildReadEnds` overwrites `ends.score` with the flow score (`:183`), cached under its own transient attribute (`:55`, `:351`), so the two never mix. The other use, the second end of a pair (`:615` via `getReadDuplicateScore`, `:647`), is unreachable without pairs. Computing the strategy's score has no side effect besides its own cache. Exception: `null` makes GATK fail with a NullPointerException at the first read end (`switch` on null, `DuplicateScoringStrategy.java:78`), so rgatk refuses null (exit 2). |
| `OPTICAL_DUPLICATE_PIXEL_DISTANCE` | `util/AbstractOpticalDuplicateFinderCommandLineProgram.java:61`, `:74`; `util/OpticalDuplicateFinder.java:169`, `:191`, `:240` | Read only by `OpticalDuplicateFinder.findOpticalDuplicates`, called only from `trackOpticalDuplicates` (`util/AbstractMarkDuplicatesCommandLineProgram.java:346`), reached only from `markDuplicatePairs` (`MarkDuplicates.java:892`), which flow mode never calls (above). `READ_PAIR_OPTICAL_DUPLICATES` therefore stays 0 (`util/AbstractMarkDuplicatesCommandLineProgram.java:172-188`). Building the finder (`:74`) only stores the value. |
| `MAX_OPTICAL_DUPLICATE_SET_SIZE` | `util/AbstractOpticalDuplicateFinderCommandLineProgram.java:67`, `:74`; `util/OpticalDuplicateFinder.java:102-105`, `:128` | Read only by `findOpticalDuplicates` (`:128`), unreachable as above. |
| `REMOVE_SEQUENCING_DUPLICATES` | `MarkDuplicates.java:272`, `:314`, `:358-363`, `:420`, `:724-727`, `:905-912` | Skips records whose `isOpticalDuplicate` is true (`:420`), i.e. whose index is in `opticalDuplicateIndexes` (`:314`, `:358-363`), which only `markDuplicatePairs` fills (`:905-912`): always empty in flow mode. Its other effect, creating that collection (`indexOpticalDuplicates`, `:272`, `:724-727`), halves how many duplicate indexes GATK keeps in memory; a spilled `SortingLongCollection` still yields the same ascending indexes, so the output is unchanged. |
| `TAGGING_POLICY OpticalOnly` (and `null`) | `MarkDuplicates.java:116`, `:272`, `:369-375` | Not a no-effect option (`All` is implemented: `DT:Z:LB` on duplicates), but its `OpticalOnly` value tags only `isOpticalDuplicate` records (`:370-371`), never true in flow mode (row above). Java's `null` takes the same branches (`!= DontTag`, `!= All`), and GATK accepts it, so rgatk treats null as `OpticalOnly`. Its `indexOpticalDuplicates` argument (`:272`) only sizes memory, as for `REMOVE_SEQUENCING_DUPLICATES`. |
