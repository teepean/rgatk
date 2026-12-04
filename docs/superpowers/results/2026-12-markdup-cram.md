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

## CRAM decode/encode facts

What htsjdk 4.2.0 (GATK's reader and writer) and noodles 0.121 (noodles-cram 0.104, rgatk's) do
with each CRAM field, and what rgatk does about the difference. Tasks 6 (CRAM input) and 7 (CRAM
output) implement the "rgatk action" column, each action with its `// Port of` citation.
`crates/rgatk-markdup/tests/cram_facts.rs` pins the noodles column (a noodles upgrade that changes
a row fails a test named after the row); the GATK column is checked by the goldens in
`tests/golden/markdup/cases/` (`cram_in*`, `cram_out*`, `cram_both`), made from the fixtures
`cram_edges`, `cram_multiref`, `cram_noqual` (and every other fixture) with the test reference
`tests/fixtures/markdup/ref.fa`. The CRAM inputs are samtools 1.23.1 (htslib) output.

Paths: htsjdk under `reference/htsjdk/src/main/java/htsjdk/samtools/`; noodles under
`noodles-cram-0.104.0/src/`, abbreviated `r/slice.rs` = `io/reader/container/slice.rs`,
`r/reader.rs` = `io/reader/container/slice/reader.rs`, `w/convert.rs` =
`io/writer/record/convert.rs`, `w/slice.rs` = `io/writer/container/slice.rs`, `w/writer.rs` =
`io/writer/container/slice/writer.rs`. `CCR` = `cram/structure/CRAMCompressionRecord.java`,
`CRR` = `cram/encoding/reader/CramRecordReader.java`.

### Decoding (CRAM input)

| Field | htsjdk 4.2.0 | noodles 0.121 | rgatk action |
|---|---|---|---|
| Missing read name | Name not stored (`RN` false, attached mate): `Long.toString(sequentialIndex)` (slice record counter + index, `cram/structure/Slice.java:420-422`), copied to the linked mates (`CCR:351-361`, called after mate linking, `Slice.java:486-490`). A stored name is used verbatim, `*` included (`CRR:175-178`, `:199-201`). | Not stored: the record counter (`r/slice.rs:213-219`), copied to mates (`:251-253`, `:275-277`) — same as htsjdk (`lossy_names_are_record_counters`). A stored `*` also becomes the counter (`r/reader.rs:270-279`), where htsjdk keeps `*` (`star_read_name_becomes_record_counter`, on a noodles-written CRAM). | None: known difference. A read named `*` comes out named with its record number, where GATK keeps `*`. Telling a stored `*` from an unstored name needs `RN` and the per-record CRAM flags, both crate-private in noodles (`container/compression_header.rs:37`, `record.rs:47`), and a heuristic could misfire on lossy-name CRAMs and on real read names. Aligners always name reads, so no fixture carries a `*` name. |
| Unplaced MAPQ/POS | Reference −1 → POS 0, MAPQ 0 (`CCR:303-311`). CRAM has no MAPQ for unmapped reads: `mappingQuality` stays 0 (`CRR:225`, `:230-312`), placed or not. | Unmapped → no MAPQ (`r/reader.rs:114-118`), which BAM-encodes as 255; unplaced → no position (POS 0) (`unmapped_reads_have_no_mapq`). | Unmapped (FLAG 0x4) → MAPQ 0 (port `CRR:225`). Golden: `unmapped_noqual` MAPQ 7 in BAM, 0 after CRAM. |
| Mate fields, TLEN (unpaired) | Not paired → mate reference −1, mate POS 0, TLEN as stored (`CCR:319-331`). | Detached record: stored mate reference, position and TLEN (`r/reader.rs:289-313`) (`unpaired_mate_fields_as_stored`). | Not paired (no 0x1) → mate reference −1, mate POS 0; keep TLEN (port `CCR:326-331`). Golden: `mate_fields` RNEXT `chr2`/500 → `*`/0, TLEN 77 kept. |
| Mate fields, TLEN (attached mates) | Mate linked by `NF` (`Slice.java:466-484`); mate fields from the next segment, mate POS 0 when its reference is −1 (`CCR:508-516`); TLEN = htsjdk's 5'-to-5' `computeInsertSize` (0 if either segment unmapped or on another reference) on the first and last segment only (`CCR:443-455`, `:483-500`). Mate-strand/unmapped flags also OR'd from detached `MF` (`CRR:187-196`). | Mate fields from the mate (`r/slice.rs:302-331`, flags only OR'd); TLEN = SAM-spec leftmost-start to rightmost-end span on every segment, 0 if any segment unmapped (`:239-262`, `:264-300`, `:343-424`) (`attached_mates_are_resolved`). | None. The formulas can differ only when both segments are mapped, and flow-mode MarkDuplicates fails on any read whose mate is mapped (`MarkDuplicatesForFlowHelper.java:172-173`; `paired_error` exits 3), so every pair that reaches the output has an unmapped segment: TLEN 0 in both. Golden: `pair_mu` (`cram_edges`), `m_pair_mu` (`mixed`). |
| Missing / partial QUAL | Stored array (`CRR:299-301`, `:308-310`): 0xFF entries → 30, all 0xFF → `*` (`CCR:418-430`). No array: 30 everywhere except bases with a quality feature; no quality feature at all → `*` (`CCR:386-417`). | Stored array: all 0xFF → no QUAL; partial 0xFF kept as 0xFF (`r/reader.rs:663-677`). No array: features over a zero-filled array (`record/quality_scores.rs:10`, `:25-54`), all zero when there is no feature (`missing_qual_decodes_empty`). | Stored array with some 0xFF → those bases 30 (port `CCR:419-426`). htslib always stores the array (the fixtures' QUAL `*` reads decode as all-0xFF), so the no-array case (htsjdk-written CRAM: a mapped read with QUAL `*` that matches the reference exactly) cannot be told from Q0 qualities through noodles' public API (CRAM flags are crate-private): known difference, documented, not ported. |
| Missing SEQ | CRAM 3 "unknown bases" flag → SEQ `*` (`CCR:464-466`); unmapped: bases not read (`CRR:303-311`). CIGAR from `readLength` and the features (`cram/structure/CRAMRecordReadFeatures.java:251-357`). | `sequence_is_missing` → no SEQ (`record.rs:163-166`). CIGAR from the read length and non-substitution features only (`record/cigar.rs:28-66`). htslib stores the query length, so its SEQ `*` records decode with their CIGAR (`missing_seq_from_htslib`, `sec_noseq` 40M). htsjdk writes SEQ `*` with read length 0 and one `N` substitution per CIGAR base (`CRAMRecordReadFeatures.java:74-79`): noodles decodes no CIGAR where htsjdk decodes 40M (`gatk_cram_seq_star_has_no_cigar_in_noodles`). | None for htslib-written input (fixtures, the user's file). htsjdk-written input with a mapped SEQ `*` record: noodles loses the CIGAR and the features that would restore it are crate-private: known difference, documented. |
| `RG` decode (order, unknown id) | Stored tags first, then `RG` = `header.getReadGroups().get(id)` (header order) (`CCR:335-344`). htslib keeps an `RG` naming no header read group as an ordinary stored tag (samtools warns "Missing @RG header"), so it decodes as written. | `RG` from the id indexes the header's read groups in header order, appended after the stored tags (`record/data.rs:43-51`, `:101-107`; `record/data/iter.rs:39-54`); an id past the end is an error (`:106`). Stored `RG` decodes as a tag (`rg_not_in_header_is_a_stored_tag`). | Tag order: next row. An out-of-range id is a decode error in both (htsjdk: `IndexOutOfBoundsException`). |
| Decoded tag order | `setAttribute` keeps attributes sorted by binary tag code (`SAMRecord.java:1582-1602`, `SAMBinaryTagAndValue.java:206-230`, `SAMTag.java:123-128`), `RG` included. | Stored order, `RG` last (`decoded_rg_comes_last`). | Re-encode the decoded tags with `tags.rs` (`Tags::insert`, port of `SAMBinaryTagAndValue.insert`), as Phase 1 does for GATK's BAM output. |
| Integer / array / `H` tag types | `ReadTag.readSingleValue` returns Java values (`cram/structure/ReadTag.java:351-395`); arrays lose their unsigned flag (`readArray`, `:404-449`, value only; `CCR:337` `setAttribute`); `H` → `byte[]`. GATK's BAM writer then narrows integers signed-first (`BinaryTagCodec.java:152`) and writes every array signed and `H` as `B:c` (`BinaryTagCodec.java:186-261`). | Stored BAM types kept (`r/reader.rs:371-390`; `io/reader/container/slice/reader/data.rs:157-200`): `C`/`S`/`I`, unsigned arrays, `H` (`stored_integer_types_are_kept`). | `tags.rs` narrowing (as for BAM), plus: `B:C/S/I` → `B:c/s/i` (same bytes, signed), `H` → `B:c` of the hex string's bytes. Golden `tags_all`: `Bb:B:C,1,255` → `B:c,1,-1`, `XN:H:1AE3` → `B:c,26,-29`, `XJ:C:100` → `c`. |
| MD/NM | Never regenerated or dropped (no MD/NM code under `cram/`). htslib elides an `MD`/`NM` equal to what it would generate and regenerates them only in its own reader. | Only stored tags (`r/reader.rs:371-390`) (`htslib_elided_md_nm`). | None: both lack `md_ok`'s elided MD/NM and keep `md_wrong`'s. |
| Lowercase / IUPAC bases | Reference upper-cased on load (`cram/ref/ReferenceSource.java:128-138`); decoded bases through `SequenceUtil.toBamReadBasesInPlace` (`util/SequenceUtil.java:62`, `:69-76`, `:220-224`: upper-case, anything outside `=ABCDGHKMNRSTVWY` → `N`; `CRAMRecordReadFeatures.java:412`, `:494`). IUPAC read bases are `ReadBase` features, decoded as written. | Reference bases copied verbatim: a lowercase stretch (and a substitution in it) decodes lowercase (`record/sequence.rs:56-61`, `:87-91`) (`reference_case_is_copied`). IUPAC and `N` decode as written. | Upper-case the reference sequences handed to noodles (port `ReferenceSource.java:130-135`) and map decoded bases through `toBamReadBasesInPlace`'s table. Golden: `lc_read` uppercase. |
| Multi-ref slices | Reference id per record (`CRR:156-161`), reference fetched per record (`Slice.java:493-511`). | Per-record reference lookup (`r/slice.rs:125-126`, `:171-183`) (`multiref_fixture_has_multi_ref_container`). | None. `fasta::Repository` caches every contig until `clear()`: Task 6 clears it when the container's reference changes. |
| CRAM version | Reads and writes 2.1 and 3.0 only (`cram/common/CramVersions.java:7-27`). | Reads 3.0 and 3.1 (`v31_decodes_like_v30`). | 3.1 input accepted (`cram_in_v31` = `cram_in`). |

### Encoding (CRAM output)

| Field | htsjdk 4.2.0 | noodles 0.121 | rgatk action |
|---|---|---|---|
| `RG` not in header | `getReadGroup()` null → no read-group id, and `RG` is never a stored tag: the `RG` is lost (`CCR:198-210`; `SAMRecord.java:871-878`). | `get_read_group_id` fails: the write errors, "invalid read group name" (`w/convert.rs:81-86`, `:117-122`) (`writer_rejects_rg_not_in_header`). | Drop an `RG` naming no header read group before noodles (port `CCR:198-210`). Golden `cram_edges.cram_out`: `rg_missing` has no `RG`. |
| Tag order | Stored tags sorted by name+type (`keyType3BytesAsInt`, `cram/build/CompressionHeaderFactory.java:175-179`, `:207`); `RG` as the read-group series (noodles decodes it last). | Order given, `RG` moved to the read-group series (`w/convert.rs:345-371`) (`writer_keeps_tag_types_and_order`; `gatk_cram_header_and_tags`). | Sort tags by (name byte 0, byte 1, type) before noodles (port `CompressionHeaderFactory.java:175-179`). |
| Integer / array / `H` types | Type from the Java value: integers narrowed signed-first (`ReadTag.java:175-233`), arrays signed (`:164-166`, `:316-349`), `H` (a `byte[]`) → `B:c` (`:192-194`). | Types as given (`w/convert.rs:366`). | Same conversions as on decode (narrow, arrays signed, `H` → `B:c`). |
| Missing QUAL | QUAL present → stored array (`CCR:184-186`); `*` with read features → all-0xFF array (`:187-196`); `*` without features → nothing stored (decoders give `*`). | Always flags "stored array" but writes nothing for a missing QUAL (`w/convert.rs:28`, `:40-50`; `w/writer.rs:369-371`, `:582-588`): the CRAM cannot be read back (`writer_missing_qual_is_unreadable`). | Hand noodles 0xFF × read length for a missing QUAL (both readers decode `*`). |
| Missing SEQ | Read length 0 (`SAMRecord.getReadLength`), `N` × CIGAR length compared with the reference (`CRAMRecordReadFeatures.java:74-79`), unknown-bases flag (`CCR:180-182`); htsjdk decodes the CIGAR back, noodles does not (above). | Mapped record with SEQ `*` and a read-consuming CIGAR: panics slicing the empty sequence (`w/convert.rs:181-199`) (`writer_panics_on_mapped_seq_star`). Unmapped SEQ `*` is fine. | rgatk stops with a runtime error that names the read and suggests BAM output (no patched noodles, no N-padding): no public noodles API writes htsjdk's encoding. Fixture: `cram_edges.sec_noseq`. |
| Unplaced MAPQ, unpaired mate fields | MAPQ not stored for unmapped; unpaired → mate reference −1, mate POS 0 stored, TLEN as is (`CCR:167-178`). All records detached (`CCR:126-127`). | Unmapped: no MAPQ (`w/writer.rs:356-374` only for mapped). Mate fields as given (`w/convert.rs:105-108`); mates attached when consistent with the SAM-spec TLEN (`w/slice.rs:105-190`) (`writer_round_trip_of_unmapped_and_unpaired`). | Unpaired → clear mate reference/POS before noodles (port `CCR:175-178`). Attachment: none (only unmapped-mate pairs reach the output, TLEN 0 either way). |
| MD/NM | Written as present (`CCR:203-210` copies every attribute but `RG`). | Written as present. | None. |
| Header (`M5`, `UR`, `@HD`) | Header written as given (`CRAMContainerStreamWriter.java:109-113`, `cram/structure/Container.java:280-298`): no `M5` added, `UR` and `@HD` untouched; CRAM 3.0 (`CramVersions.java:18`). Golden `*.cram_out`: no `M5`; `*.cram_both`: the input's `M5` kept. | Adds `M5` to every `@SQ` lacking it, keeps the rest (`io/writer/header.rs:49-56`, `:59-83`); CRAM 3.0 (`file_definition/version.rs:50-53`) (`writer_adds_m5_and_writes_cram_3_0`). | CRAM→CRAM: none (input `M5` kept by both). BAM→CRAM: accepted, documented difference (Known differences below): rgatk's `@SQ` lines carry the `M5` noodles adds, GATK's none. Header metadata with correct checksums, not a DNA result; Task 5's `bamdiff` compares `@SQ M5` only when both sides have it. |
| Container layout | — | One slice of 10,240 records per container, 38-byte EOF container (`io/writer/context.rs:5`, `io/writer/builder.rs:138-139`, `io/writer/container.rs:198-208`) (`writer_container_layout`). | Task 9's parallel encoder relies on it. |

Reading a CRAM back with GATK (Task 7's readback): `gatk PrintReads -R ref.fa` refuses without a
`ref.dict` (MarkDuplicates does not need one); Task 7 creates it with `samtools dict` in a temporary
copy of the reference, not committed.

### Known differences (CRAM)

- BAM→CRAM output: every `@SQ` carries `M5` (noodles adds it, `io/writer/header.rs:59-83`); GATK
  writes the input header without it. Header metadata with correct checksums, not a DNA result.
- CRAM input with a read named `*`: rgatk names it with its record number (noodles,
  `r/reader.rs:270-279`), GATK keeps `*`.
- CRAM input written by htsjdk (not samtools): a mapped read with SEQ `*` loses its CIGAR, and a
  mapped read stored without a quality array gets Q0 where GATK gives 30 or `*` (noodles keeps the
  state needed to match crate-private).
- CRAM output of a mapped read with SEQ `*`: rgatk stops with an error naming the read and suggests
  BAM output (GATK writes it).
