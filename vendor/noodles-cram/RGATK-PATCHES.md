# rgatk patches to noodles-cram

This directory is noodles-cram 0.104.0 from crates.io (noodles commit
20e88c4a436a201d99c7ce22513fd9570992b7b6, `noodles-cram/`), Copyright (c) 2018 Michael Macias,
licensed under the MIT License (`LICENSE`, the noodles repository's `LICENSE.txt` at that commit;
the crates.io package ships none). The package's `.cargo-ok` marker was dropped and its `Cargo.lock`
is not tracked (git-ignored with `vendor/*/target/`, which building or testing this crate on its
own writes; the rgatk workspace uses its own lockfile); every other file is as published, except
for the changes below.

MIT, modified by rgatk contributors 2026. rgatk uses it through `[patch.crates-io]` in the
workspace `Cargo.toml`; the directory is excluded from the workspace (`exclude = ["vendor"]`), so
rgatk's clippy and tests do not run its unit tests; `crates/rgatk-common/tests/cram_decode.rs`
covers the patched behaviour in CI. Upstream's own tests (and the new unit tests) still pass:
`cargo test --manifest-path vendor/noodles-cram/Cargo.toml` (needs the crate's dev-dependencies,
so not `--offline` on a machine that has not fetched them).

Every change is marked `// rgatk:` in the source. They make noodles read what htsjdk (GATK 4.6.2.0,
htsjdk 4.2.0) reads; file:line references are to htsjdk 4.2.0
(`src/main/java/htsjdk/samtools/...`).

## Reads past the end of their contig (hts-corpus B4)

A read whose alignment runs past the end of its reference sequence made noodles panic (slice
index out of range). htsjdk reads the missing reference bases as `N`
(`cram/structure/CRAMRecordReadFeatures.java:397-403` without read features, `:419` and `:424`
via `getByteOrDefault`, `:466-471` leaving the unset bytes that
`util/SequenceUtil.toBamReadBasesInPlace` maps to `N`).

- `src/record/sequence/iter.rs`: `ReferenceSequence::at` returns `N` past the end;
  `ReferenceSequence::slice` returns `RefBases` (new), the in-range bases followed by one `N` per
  missing position. `State::Prepare` and `State::Finish` hold `RefBases`. New unit test
  `test_next_past_the_end_of_the_reference_sequence`.
- `src/record/sequence.rs`: `Sequence::clone_into_vec` applies the same rule at its three
  reference reads (the match bases before a feature, the substitution base, the trailing match
  bases) through `extend_reference_bases` (new), so it gives the bytes `iter()` gives. New unit
  test `test_clone_into_vec_past_the_end_of_the_reference_sequence`.
- `src/io/reader/container/slice.rs`, `get_slice_reference_sequence` (external reference): the
  slice's reference MD5 covers the slice's span clipped to the end of the reference sequence
  (`cram/structure/Slice.java:694-703`; it was `sequence[start..=end]`, which panics past the
  end). A slice whose start is past the end of its reference sequence fails with htsjdk's
  `Requested start <0-based start> is beyond the sequence length <name>`
  (`cram/build/CRAMReferenceRegion.java:166-170`), before and independent of the MD5.

## Containers and slices of span 0 (hts-corpus B6)

A single-reference container or slice whose records all have a zero-length alignment (e.g.
CIGAR `0M`, SEQ `*`; samtools' test `xx#minimal.sam`) has alignment span 0. noodles rejected it
("number would be zero for non-zero type"); htsjdk checks only the start of a single-reference
context (`cram/structure/AlignmentContext.java:125-127`).

- `src/container/reference_sequence_context.rs`: `Context` stores `alignment_span`.
  `TryFrom<(i32, i32, i32)>` accepts span 0 (end = start, span 0); `alignment_span()` returns the
  stored span. `Context::new` (and so `ReferenceSequenceContext::some` and `update`, used by the
  writer) sets span = end - start + 1, so the writer is unchanged. The upstream test that span 0 is
  invalid now checks that it is read.
- `src/io/reader/container/slice.rs`: with the clipped MD5 above, a span-0 slice hashes no bases
  (`d41d8cd98f00b204e9800998ecf8427e`, as samtools writes).
- `src/io/reader/container/slice/reader/codec/byte.rs`, `Byte::decode_take`: taking 0 bytes from
  an external block the slice lacks succeeds (empty), where noodles failed with "missing external
  block". samtools writes no `QS` block for such a slice, whose reads all have length 0, and the
  record reader still takes `read_length` (0) quality scores. htsjdk's
  `InputStreamUtils.readFully(stream, 0)` (`cram/io/InputStreamUtils.java:54-58`, `:70-73`) never
  touches the missing (`null`) stream (`cram/structure/SliceBlocksReadStreams.java:84`). Taking
  more than 0 bytes still fails. The upstream test `test_decode` gains both checks.

## MD and NM (htsjdk 5.0.0)

htsjdk 5 (GATK 4.7.0.0) gives a mapped read the `MD` and `NM` its CRAM does not store
(`cram/structure/CRAMCompressionRecord.java`, `restoreBasesAndTags`, and
`cram/structure/CRAMRecordReadFeatures.java`, `restoreBasesAndTags`; line references in these two
files are to htsjdk 5.0.0). noodles gives only the stored tags, and still does in `data()`.

- `src/record/md_nm.rs` (new): `Record::md_and_nm()` computes both from the record's features and its
  reference sequence. Unit tests in the file.
- `src/record.rs`, `src/io/reader/container/slice.rs`, `slice/records.rs`, `slice/records/iter.rs`,
  `slice/records/record.rs`: a record knows where the reference bases htsjdk decodes it against end
  (`reference_region_end`: the slice's end, or the record's own in a multi-reference slice), because
  htsjdk stops counting there.

## Template length of attached mates (htsjdk 5.0.0)

- `src/io/reader/container/slice.rs`, `resolve_mate_pair`: the template length is positive for the
  segment with the leftmost start and, at equal starts, for the first segment, as in htsjdk 5's
  `computeInsertSize`; noodles compared the ends too. New unit test
  `test_resolve_mate_pair_with_equal_starts`. Templates of three or more segments are left as noodles
  computes them. The length itself (leftmost to rightmost base) is noodles' and equals htsjdk 5's;
  htsjdk 4.2.0 took the distance between the 5' ends (`computeInsertSize`, `:443-455`).

## Test access

- `src/container.rs`: `ReferenceSequenceContext` is re-exported `pub` (was `pub(crate)`).
- `src/io/reader/container/slice.rs`: `Slice::header` is `pub` (was `pub(crate)`).

Both only let rgatk's tests (`crates/rgatk-common/tests/cram_decode.rs`) read a slice's reference
sequence context; rgatk's code does not use them.

## Known differences from htsjdk

Both are recorded as K9 and K10 in `docs/superpowers/results/2026-12-hts-corpus.md`.

- **Multi-reference slice, read past its contig's end (K9):** htsjdk fetches the reference per
  record (`Slice.java:493-505` → `CRAMReferenceRegion.java:166-170`) and fails with `Requested
  start … is beyond the sequence length`. This crate checks only the slice start, so it decodes
  such a read with `N` bases. No corpus file and no known writer produces it.
- **All-zero slice MD5 (K10, pre-existing in noodles):** the MD5 check is skipped when the stored
  MD5 is all zeros (`src/io/reader/container/slice.rs:521-530`); htsjdk always checks it
  (`Slice.java:678-692`). With a wrong reference GATK fails and rgatk does not.
