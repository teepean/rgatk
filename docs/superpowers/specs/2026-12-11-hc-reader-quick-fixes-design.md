# HaplotypeCaller reader, step 1: quick fixes — short design

Date: 2026-12-11. This is step 1 of the reader work. The user chose option 2: these quick fixes
first, as their own small change, then pileups and the activity check on the worker threads, which
get their own design. Main is at 6b4393d. Approved 2026-12-11, with the user's ruling: "use the dict
functionality same as GATK", meaning exactly GATK (no checksum comparison).

## Why

Front-end profiles were taken on both machines (`rgatk-hc-regions`, front end only; Mac `sample`,
Linux `perf`). They show two costs that change no output:

- **Startup hashing.** Every HaplotypeCaller run spends 5.5 s (Mac M5) to 6.5 s (Linux 9950X)
  hashing the reference, on one thread, whatever `-L` says. That is about a third of the reader's
  time on ug10mb and on the myh.chr20 CRAM.
  - `ReadSource::open` (`reads.rs:212`) calls `Reference::verify_header_md5s`, which streams every
    contig with an `M5` in the BAM/CRAM header (about 3.2 GB) through MD5.
  - GATK never hashes the reference. It reads the `.dict` and compares names and lengths only.
- **Repeated exact logs.** `jmath::log`/`log10` take 9–16% of the reader. Most of that comes from
  `calc_genotype_likelihoods_of_ref_vs_any` (`activity.rs:133`):
  - at ploidy 2 it calls `jmath::log10(1.0)` twice for every pileup element;
  - it calls `log10(ploidy)` and `-log10(3)` for every position;
  - `biallelic_non_ref_posterior` (`gatk_math.rs:215`) recomputes per-ploidy constants (binomial and
    log-gamma terms, pseudocounts, `log10(e)`).

  The gVCF reference model calls the same function on the workers.

## Goals

1. **Reference files and dictionaries exactly as GATK handles them, in HaplotypeCaller.**
   - **Required files.** `-R` needs its `.fai` and its `.dict`. A missing one is refused with GATK's
     `MissingReferenceFaiFile` / `MissingReferenceDictFile` message
     (`CachingIndexedFastaSequenceFile.java:183-192`, `UserException.java:262-285`).
   - **Where the `.dict` is.** Its path follows htsjdk: the FASTA file name with its FASTA extension
     (`FileExtensions.FASTA`, `FileExtensions.java:38`) replaced by `.dict`
     (`ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence`,
     `ReferenceSequenceFileFactory.java:221-225`). The `.dict` must agree with the `.fai` as
     htsjdk requires (its dictionary-against-index sanity check).
   - **The reference's dictionary.** The reference's names and lengths come from the `.dict`, as in
     GATK.
   - **The check.** The reads' dictionary is checked against the reference's with
     `SequenceDictionaryUtils.validateDictionaries` (`GATKTool.java` `validateSequenceDictionaries`):
     - BAM: `requireSuperset = false`, `checkContigOrdering = false`;
     - CRAM: `validateCRAMDictionaryAgainstReference`, with `requireSuperset = true`.

     Same outcomes and messages as GATK.
   - **No checksums.** No `M5` is compared and nothing is hashed.
   - **CRAM.** A CRAM decoded against the wrong reference is still caught: noodles checks each
     slice's reference MD5 while decoding (`noodles-cram` `slice.rs:515-585`), as htsjdk does
     (`Slice.java:447, 687`).
   - **Shared validator.** It lives in `rgatk-common`, because GenotypeGVCFs (plan 7) needs the same
     `.dict` rule and validator.
2. **Exact values computed once.** Every distinct `jmath` result in the two activity functions is
   computed once per ploidy (or once per run), not once per element or per position. Every sum
   keeps Java's operand order, so each result is bit-identical.
3. **No output change.** Records, header, and BGZF/`.tbi` bytes are identical to main at every
   thread count, so they still equal GATK's.

## Non-goals and anti-goals

- **Non-goals:**
  - threading (step 2);
  - MarkDuplicates. Picard requires no `.dict`, so its `verify_header_md5s` stays as it is.
- **Anti-goals:**
  - any output change;
  - accepting or refusing a reads/reference pair differently from GATK.

## Verification

- **Existing tests** stay green on all three OSes. That includes `tests/gatk_math.rs` against the
  JVM and the region and activity goldens. Test references without a `.dict` get one, written as
  `CreateSequenceDictionary` would write it.
- **New tests, checked against GATK oracle runs:**
  - a missing `.dict`, and a missing `.fai`: exit code and message;
  - a `.dict` that disagrees with the `.fai`;
  - BAM: no common contig; a common contig with a different length; a contig only in the reads;
  - CRAM: a contig only in the reads (refused, superset rule);
  - a header `M5` that disagrees with the reference, but with equal names and lengths: accepted for
    BAM, as GATK does;
  - no hashing at startup.
- **Gates on the Mac:** HaplotypeCaller VCF and GVCF on ug10mb and myh.chr20 at t1 and t10. Records
  must be identical to GATK's.
- **Timing:** the front end before and after, on ug10mb and myh.chr20 (Mac). The Linux session can
  add ug.chr20.

## Calls I made

- **Both `.fai` and `.dict` are required, as GATK does.** The user's ruling named the `.dict`; GATK
  checks the two together, and today rgatk builds a missing `.fai` in memory.
- **MarkDuplicates is unchanged,** since Picard needs no `.dict`.
- **GenotypeGVCFs follows the same rule.** Its design's earlier call, "a missing `.dict` is
  accepted", is replaced by "required, as GATK does".
