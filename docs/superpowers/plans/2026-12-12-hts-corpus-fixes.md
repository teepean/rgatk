# HTS corpus fixes (B1–B8) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix the eight rgatk bugs that the htslib/samtools/bcftools differential corpus found
(B1–B8), so that every corpus row they caused becomes SAME, or fails exactly where GATK fails.

**Architecture:** Two fixes are header fixes: MarkDuplicates' `@HD VN` (B1) and HaplotypeCaller's
`##contig ... assembly=` (B2). B7 and B8 change HaplotypeCaller's record decode: it reads raw BAM
blocks, takes PNEXT raw, and decodes CIGAR op codes itself, skipping the CIGAR of unmapped reads
as htsjdk does. MarkDuplicates refuses every record it writes whose CIGAR has an op code above 8
(B8). Two CRAM decode faults sit in noodles itself: reference bases past the contig end (B4) and
containers or slices with alignment span 0 (B6). Those two are fixed in a vendored, patched
`noodles-cram` 0.104.0 under `vendor/`. Lower-case `H` tags from CRAM (B5) are handled by a
shared rgatk-common helper: when noodles' BAM encoder refuses the record, it upper-cases the hex
and encodes again. CRAM 2.1 (B3) gets real support. An rgatk-common adapter rewrites a 2.1 byte
stream as 3.0: it adds the CRC32s, fixes container lengths and landmarks, and maps the EOF
container. noodles then reads it unchanged. HaplotypeCaller uses the adapter, and so can
MarkDuplicates (Task 8).

**Tech Stack:** Rust (workspace crates `rgatk-common`, `rgatk-hc`, `rgatk-markdup`, `rgatk`),
noodles 0.121.0 (noodles-cram 0.104.0 vendored), samtools 1.25 for fixtures, and the GATK
4.6.2.0 oracle (`scripts/oracle/gatk`, one JVM at a time) for goldens.

**Spec:** `docs/superpowers/results/2026-12-hts-corpus.md`, section "Real rgatk bugs (8)", rows
B1–B8. Read it with this plan.

## Root causes (verified before writing this plan)

| Bug | Root cause | Fix (task) |
|---|---|---|
| B1 | Picard `MarkDuplicates.java:287` `header.clone()` re-encodes the header through `SAMTextHeaderCodec.encode` → `writeHDLine(false)` (`SAMTextHeaderCodec.java:492-511`). That writes `VN:` `CURRENT_VERSION` 1.6 first, then the other `@HD` attributes in order. Every header has an `@HD`, because the `SAMFileHeader()` constructor sets VN. `pass2::output_header` clones the input's VN instead. | Always write `@HD VN:1.6` (Task 1) |
| B2 | `VCFHeader.setSequenceDictionary` → `VCFContigHeaderLine(record, record.getAssembly())` writes `ID`, `length`, and `assembly` when `@SQ AS` is set, quoting a value that holds `,` or a space (`VCFHeaderLine.toStringEncoding`). rgatk already takes names and lengths from the **reads** dictionary (`vcf_out.rs` `RecordOutput::create`) but never writes `assembly`. Lengths cannot differ from GATK's. | Add `assembly=` (Task 2) |
| B3 | `reads.rs` hands every CRAM to noodles, which parses only the 3.x layout. CRAM 2.1 has no CRC32 on container headers or blocks (`ContainerHeader.java:144`, `Block.java:270-286`), no slice-header tags (`Slice.java:146`), and its own EOF container (`CramIO.java:47-50`). Record decoding is otherwise identical: htsjdk's `CramRecordReader` does not branch on version. GATK refuses all versions except 2.1 and 3.0 (`CramIO.java:131-132`: `CRAM version X.Y is not supported`). | 2.1→3.0 stream adapter (Task 7) |
| B4 | `noodles-cram record/sequence/iter.rs:24-31` (and `sequence.rs` `clone_into_vec`) index the reference slice directly, so a read aligned past the contig end panics. htsjdk `CRAMRecordReadFeatures.restoreReadBases` (`:376-494`) reads a missing reference base as `N`: `getByteOrDefault(..., 'N')` for matches and substitutions, and zero-filled tail bases that `toBamReadBasesInPlace` turns into `N`. | Vendored patch (Task 5) |
| B5 | Not the CRAM decoder. The CRAM record carries `Value::Hex("dead00beef")`, and noodles-bam's encoder (`record/codec/encoder/data/field/value/hex.rs`) accepts only `[0-9A-F]`. htsjdk decodes `H` with `Character.digit(c, 16)` (`StringUtil.java:394-414`), so either case works. | rgatk-common fallback (Task 6) |
| B6 | **Not zero-length CIGAR ops; the results doc is wrong here.** samtools writes the `yy` container and slice of `xx#minimal` with alignment start 4 and **span 0** (its reads consume no reference; slice MD5 `d41d8cd9…`, MD5 of nothing). noodles `ReferenceSequenceContext::try_from` (`container/reference_sequence_context.rs:111-113`) requires `NonZero` span, which gives `TryFromIntError(Zero)` = "number would be zero for non-zero type". htsjdk accepts span 0 and validates the MD5 over `min(span, refLen)` bases (`Slice.java:694-703`). | Vendored patch (Task 5) |
| B7 | noodles-bam `RecordRef::mate_alignment_start` refuses raw PNEXT < -1. htsjdk keeps `mateAlignmentStart = PNEXT + 1` (here -155264056). With RNEXT `*`, `SAMRecordToGATKReadAdapter.mateIsUnmapped` (`:456-462`) is true. | Raw PNEXT in HC (Task 3) |
| B8 | htsjdk decodes a BAM CIGAR lazily. The HC query filter computes `getAlignmentEnd` only for reads without the unmapped flag (`BAMQueryMultipleIntervalsIteratorFilter.java:42-49`, `SAMRecord.java:610-619`), and `MappedReadFilter` rejects unmapped reads before any CIGAR filter (`filters.rs` order = GATK's). So GATK HC never decodes an unmapped read's CIGAR, but fails (`Unrecognized CigarOperator: 9`, `CigarOperator.java:143`, exit 3) on a mapped one. Picard MarkDuplicates decodes the CIGAR of every record it **writes** (`BAMRecordCodec.encode` → `getCigar()`, `BAMRecordCodec.java:110-121`). rgatk HC decodes every CIGAR with noodles (`invalid kind`); rgatk MarkDuplicates copies unmapped records raw and never checks. | HC: Task 3; MarkDuplicates: Task 4 |

A throw-away prototype of the Task 7 transcoder (scratch Python, not committed) transcoded all 41
samtools-written CRAM 2.1 corpus inputs; `samtools view` of each result was byte-identical to the
original. rgatk HaplotypeCaller on the transcoded files matched GATK on every input except those
also hit by B2, B4, B5, B6 or K6.

## Global Constraints

- **Byte-identical to GATK 4.6.2.0 / Picard 3.4.0** (records, headers, metrics) at any thread
  count. Every golden test runs at 1 and 4 threads (existing harnesses already do).
- **Fail where GATK fails, succeed where it succeeds.** Messages contain GATK's text (e.g.
  `Unrecognized CigarOperator: 9`, `CRAM version 2.0 is not supported`).
- **Exit codes:** usage errors 2, runtime errors 1. Where GATK exits 3, rgatk exits 1.
- **Goldens come from the oracle** (`scripts/oracle/gatk`, one JVM at a time), never from
  intuition. If a golden disagrees with an expectation written here, the golden wins: fix the
  plan's expectation and report it.
- **Licence:** rgatk is GPL-3.0-or-later. noodles is MIT. The vendored crate keeps the MIT
  `LICENSE` and gets a `RGATK-PATCHES.md` saying what changed. `NOTICE` gains a noodles-cram entry.
  Never read `reference/openjdk17` or any jgrapht source. Ported htsjdk/GATK logic is cited by
  file:line in comments, as the existing code does.
- **CI must pass on macOS, ubuntu and windows:** `cargo fmt --all --check`, `cargo clippy
  --workspace --all-targets -- -D warnings`, `cargo test --workspace --no-fail-fast`. `cargo fmt
  --all` also checks local path dependencies, so the vendored crate must stay rustfmt-clean.
- **Shell safety:** no `rm` on an unguarded variable path; write `"${VAR:?}"/…` (as the oracle
  scripts do). Use `mktemp -d` for temporaries. No `pgrep`/`sleep` wait loops.
- **Committed docs carry aggregate numbers only** (no per-sample or private-data detail).
- **Do not touch `~/Downloads/MyHeritage_full_sequencing.cram`.**
- **Commits** end with the session's `Co-Authored-By:` / `Claude-Session:` trailers. Do not push.

## Review Focus

1. **An old CRAM 2.1 written by htsjdk/Picard whose header container's length is 2–4 bytes
   shorter than its block** (htsjdk issue 1452, handled at `Container.java:238-244`). It must open,
   not fail. Task 7, test `header_container_shorter_than_its_block`.
2. **A CRAM 2.1 queried by `-L` on a later contig.** HC seeks straight to a mid-file container
   offset from the `.crai`, so the adapter must restart cleanly at any container start. Task 7,
   unit test `seek_to_any_container_offset` and golden `synthetic.cram21.L`.
3. **`@SQ AS` values with a comma, a space or a double quote** must be quoted and escaped exactly as
   htsjdk does. Task 2, test `contig_line_quotes_like_htsjdk` and golden `as_tag.p2` (`AS:GRCh37 alt, v2`).
4. **A mapped read with CIGAR op 9 among the reads HC queries:** GATK fails, so rgatk must fail
   too (exit 1). An unmapped op-9 read is never decoded. Task 3, goldens `cigar_b.p2` (ok) and
   `cigar_b_mapped.fail`.
5. **A CRAM `H` tag that is not hex at all** (odd length, or a non-hex digit). It must still be an
   error and must not be silently "fixed". Task 6, test `invalid_hex_is_still_refused`.

## File map

| File | Change |
|---|---|
| `crates/rgatk-markdup/src/pass2.rs` | B1 `output_header`; B8 op check in `Editor::write` |
| `crates/rgatk-markdup/src/record.rs` | B8: `collect_cigar` names htsjdk's error |
| `crates/rgatk-hc/src/vcf_out.rs` | B2 `contig_header_line`, `VcfHeader::with_contig_assemblies`, `RecordOutput::create` |
| `crates/rgatk-hc/src/reads.rs` | B7/B8 raw blocks; B3 `CramInput`; B5 helper call |
| `crates/rgatk-common/src/cram_record.rs` (new) | B5 `write_as_bam` |
| `crates/rgatk-common/src/cram_bytes.rs` (new) | CRC32 and ITF8/LTF8 helpers moved from `rgatk-markdup/src/cram_container.rs` |
| `crates/rgatk-common/src/cram21.rs` (new) | B3 `Cram21As30`, `CramInput`, `check_cram_version` |
| `crates/rgatk-common/tests/cram_decode.rs` (new) | CRAM vs BAM record equality on the new fixtures |
| `vendor/noodles-cram/` (new) | noodles-cram 0.104.0 + B4/B6 patch, `LICENSE`, `RGATK-PATCHES.md` |
| `Cargo.toml` | `[workspace] exclude = ["vendor"]`, `[patch.crates-io] noodles-cram` |
| `crates/rgatk-markdup/src/input.rs` | Task 8 (optional): CRAM 2.1 input |
| `scripts/oracle/make-hc-vcf-cases.sh` | input kinds `cram21`, `cram30`, `bam-raw` |
| `scripts/oracle/sam-raw-pnext-bam.py` (new) | BAM with PNEXT < -1 (SAM text cannot hold it) |
| `scripts/oracle/make-markdup-cases.sh` | `FIXTURES=` filter for `*` rows; input kind `cram21` (Task 8) |
| `crates/rgatk-hc/tests/common/vcfcases.rs` | input kinds `cram21`, `cram30`, `bam-raw` |
| `tests/fixtures/{hc,markdup}/…`, `tests/golden/{hc,markdup}/…` | fixtures and GATK goldens per task |
| `NOTICE` | Task 5 (noodles-cram entry) |
| `README.md`, `docs/superpowers/results/2026-12-hts-corpus.md` | Tasks 7, 8, 9 |

Fixtures that would need a `*` cases.tsv row rebuilt for every fixture go under
`tests/fixtures/markdup/nosort/` (made with `samtools view -b`, order kept, outside `*`).

---

### Task 1: B1 — MarkDuplicates writes `@HD VN:1.6` (size S)

**Files:**
- Modify: `crates/rgatk-markdup/src/pass2.rs` (`output_header` ~line 330, `set_sort_order` ~161, tests module ~1176)
- Create: `tests/fixtures/markdup/nosort/hd_version.sam`
- Modify: `tests/fixtures/markdup/cases.tsv`
- Create (oracle): `tests/golden/markdup/cases/hd_version.hd_version.{exit,bam,metrics.txt}`, `tests/golden/markdup/inputs/hd_version.bam`

**Interfaces:**
- Produces: `fn set_header_version(header: &mut sam::Header)` in `pass2.rs`. It gets or inserts `@HD`
  and sets its version to `HTSJDK_HEADER_VERSION` (1, 6), leaving the other `@HD` fields as they are.
  `output_header` calls it first, so every output header (BAM and CRAM sinks) starts
  `@HD\tVN:1.6`.

- [ ] **Step 1: Write the failing unit test** in `pass2.rs` tests:

```rust
#[test]
fn output_header_rewrites_hd_version_as_htsjdk_clone() {
    // SAMFileHeader.clone() → SAMTextHeaderCodec.writeHDLine(false): VN = CURRENT_VERSION first,
    // the other @HD attributes kept in order; a header without @HD gets "@HD\tVN:1.6".
    for (input, first_line) in [
        ("@HD\tVN:1.4\tSO:coordinate\tGO:none\n@SQ\tSN:c\tLN:10\n", "@HD\tVN:1.6\tSO:coordinate\tGO:none"),
        ("@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:c\tLN:10\n", "@HD\tVN:1.6\tSO:coordinate"),
        ("@SQ\tSN:c\tLN:10\n", "@HD\tVN:1.6"),
    ] {
        let header: sam::Header = input.parse().unwrap();
        let (out, _) = output_header(&header, &no_changes()).unwrap();
        assert_eq!(header_text(&out).lines().next().unwrap(), first_line);
    }
}
```

`no_changes()` is a `HeaderChanges` with `record_id: None`, no comments and no sort order (build
it as the existing tests do). `header_text` writes the header with `sam::io::Writer`.

- [ ] **Step 2: Add the golden fixture.** `nosort/hd_version.sam` is `basic.sam` with its first
  line replaced by `@HD\tVN:1.4\tSO:coordinate` (`sed '1s/VN:1.6/VN:1.4/'`). Add this row to
  `cases.tsv`, and note in the header comment that nosort/ also holds sorted fixtures kept out of
  `*`:

```
hd_version	hd_version	bam	bam	gatk	oracle	
```

Run: `scripts/oracle/make-markdup-cases.sh hd_version`
Expected: exit 0. `samtools view -H tests/golden/markdup/cases/hd_version.hd_version.bam | head -1` prints `@HD	VN:1.6	SO:coordinate`.

- [ ] **Step 3: Run the tests to see them fail**

Run: `cargo test -p rgatk-markdup output_header_rewrites_hd_version && cargo test -p rgatk --test cases`
Expected: both FAIL (`VN:1.4` kept; the cases test reports a header diff on `hd_version.hd_version`).

- [ ] **Step 4: Implement `set_header_version`.** Call it at the top of `output_header`.
  `set_sort_order` then keeps its `get_or_insert_with` (harmless). Cite
  `MarkDuplicates.java:287`, `SAMFileHeader.java:107-109, 396-406`, `SAMTextHeaderCodec.java:492-511`.

- [ ] **Step 5: Run the tests**

Run: `cargo test -p rgatk-markdup && cargo test -p rgatk --test cases --test golden`
Expected: PASS. The existing goldens are all VN 1.6, so nothing else changes.

- [ ] **Step 6: Commit**

```bash
git add crates/rgatk-markdup/src/pass2.rs tests/fixtures/markdup tests/golden/markdup
git commit -m "fix(markdup): write @HD VN:1.6 as Picard's header clone does (B1)"
```

---

### Task 2: B2 — HaplotypeCaller `##contig` lines carry `assembly=` (size S)

**Files:**
- Modify: `crates/rgatk-hc/src/vcf_out.rs` (`finish` ~255, `RecordOutput::create` ~1136, tests ~1214)
- Create: `tests/fixtures/hc/as_tag.sam`
- Modify: `tests/fixtures/hc/vcf_cases.tsv`, `tests/fixtures/hc/gvcf_cases.tsv`, `crates/rgatk-hc/tests/vcf_golden.rs` (case count), `crates/rgatk-hc/tests/gvcf_golden.rs` (case count, `GOLDEN_RECORDS`)
- Create (oracle): `tests/golden/hc/vcf/as_tag.p2.{exit,vcf}`, `tests/golden/hc/gvcf/as_tag.gvcf.{exit,g.vcf}`, `tests/golden/hc/inputs/as_tag.bam{,.bai}`

**Interfaces:**
- Produces: `pub fn contig_header_line(name: &str, length: u64, assembly: Option<&str>) -> String`
  (port of `VCFContigHeaderLine(SAMSequenceRecord, String)` + `VCFHeaderLine.toStringEncoding`).
  A value is wrapped in `"…"` when it contains `,` or a space, and its inner quotes are escaped
  as Java's `replaceAll("([^\\\\])\"", "$1\\\\\"")` does. That is non-overlapping: a `"` that is
  the first character, or that directly follows a `"` just matched, stays unescaped.
- Produces: `impl VcfHeader { pub fn with_contig_assemblies(self, assemblies: &[Option<String>]) -> VcfHeader }`
  replaces the i-th `##contig` line with `contig_header_line(name_i, len_i, assemblies[i])`.
  `finish` uses `contig_header_line(.., None)`. `RecordOutput::create` reads `@SQ AS`
  (`noodles::sam::header::record::value::map::reference_sequence::tag::ASSEMBLY_ID`) from
  `reads_header` and applies `with_contig_assemblies` to the header the closure built, VCF and
  GVCF alike.

- [ ] **Step 1: Write the failing unit test** (`vcf_out.rs` tests):

```rust
#[test]
fn contig_line_quotes_like_htsjdk() {
    assert_eq!(contig_header_line("chr1", 3000, None), "##contig=<ID=chr1,length=3000>");
    assert_eq!(contig_header_line("17", 4200, Some("NCBI37")), "##contig=<ID=17,length=4200,assembly=NCBI37>");
    assert_eq!(
        contig_header_line("chr2", 1500, Some("GRCh37 alt, v2")),
        "##contig=<ID=chr2,length=1500,assembly=\"GRCh37 alt, v2\">"
    );
    assert_eq!(contig_header_line("c", 1, Some("a \"b\"")), "##contig=<ID=c,length=1,assembly=\"a \\\"b\\\"\">");
    assert_eq!(contig_header_line("c", 1, Some("\"x y")), "##contig=<ID=c,length=1,assembly=\"\"x y\">");
}
```

- [ ] **Step 2: Add the fixture and goldens.** `as_tag.sam` is `synthetic.sam` with `\tAS:NCBI37`
  appended to the `@SQ SN:chr1` line and `\tAS:GRCh37 alt, v2` appended to the `@SQ SN:chr2` line.
  Add these rows:

```
vcf_cases.tsv:   as_tag.p2	as_tag	ref.fa	bam	2	ok	-
gvcf_cases.tsv:  as_tag.gvcf	as_tag	ref.fa	bam	2	ok	-ERC GVCF
```

Run: `scripts/oracle/make-hc-vcf-cases.sh as_tag.p2 && scripts/oracle/make-hc-gvcf-cases.sh as_tag.gvcf`
Expected: `as_tag.p2 exit=0 records=N` and `as_tag.gvcf exit=0 records=M`. Both goldens hold
`##contig=<ID=chr1,length=3000,assembly=NCBI37>` and
`##contig=<ID=chr2,length=1500,assembly="GRCh37 alt, v2">` (check with `grep '^##contig'`).

- [ ] **Step 3: Update the counts** in `vcf_golden.rs` (cases 50 → 51, records 311 + N) and in
  `gvcf_golden.rs` (cases 94 → 95, `GOLDEN_RECORDS` + M).

- [ ] **Step 4: Run the tests to see them fail**

Run: `cargo test -p rgatk-hc contig_line_quotes_like_htsjdk; cargo test -p rgatk-hc --test vcf_golden --test gvcf_golden`
Expected: FAIL (function missing; the goldens differ at the `##contig` lines).

- [ ] **Step 5: Implement** `contig_header_line` and `with_contig_assemblies`, and wire them into
  `RecordOutput::create`. Cite `HaplotypeCaller.java:269`, `VCFHeader.java:285-298`,
  `VCFContigHeaderLine.java:64-71`, `VCFHeaderLine.java:148-175`.

- [ ] **Step 6: Run the tests**

Run: `cargo test -p rgatk-hc`
Expected: PASS (headers without `AS` are unchanged).

- [ ] **Step 7: Commit**

```bash
git add crates/rgatk-hc tests/fixtures/hc tests/golden/hc
git commit -m "fix(hc): write @SQ AS as ##contig assembly, as GATK does (B2)"
```

---

### Task 3: B7 + B8 (HaplotypeCaller) — raw BAM blocks, htsjdk's PNEXT and lazy CIGAR (size M)

**Files:**
- Modify: `crates/rgatk-hc/src/reads.rs` (`Query`, `Inner`, `next_record`, `read_cram_container`, `record_place`, `hc_read`, tests)
- Create: `scripts/oracle/sam-raw-pnext-bam.py`
- Modify: `scripts/oracle/make-hc-vcf-cases.sh` (`input_for` kind `bam-raw`; the full-run cleanup also removes `"${INPUTS:?}/${fx:?}".raw.bam{,.bai}`)
- Modify: `crates/rgatk-hc/tests/common/vcfcases.rs` (`input`: `"bam-raw" => <fixture>.raw.bam`)
- Create: `tests/fixtures/hc/{cigar_b,cigar_b_mapped,mate_neg}.sam`
- Modify: `tests/fixtures/hc/vcf_cases.tsv`, `crates/rgatk-hc/tests/vcf_golden.rs`
- Create (oracle): `tests/golden/hc/vcf/{cigar_b.p2,cigar_b_mapped.fail,mate_neg.p2}.*`, inputs

**Interfaces:**
- `Query` holds the current record as `block: Vec<u8>` (a BAM record without `block_size`), not
  a `bam::Record`. `Inner::Cram::records` becomes `VecDeque<Vec<u8>>` (split the BAM writer's
  bytes on `block_size`). The BAM path reads from the `csi::io::Query` reader directly with
  `fn read_block(reader: &mut impl Read, block: &mut Vec<u8>) -> io::Result<bool>`, which reads a
  u32 LE `block_size` and then the block (false at a clean EOF).
- `fn decode_cigar(raw: &[u8]) -> Result<Vec<(CigarOp, u32)>, u32>` decodes raw BAM CIGAR words
  (`op = w & 0xf`, `len = w >> 4`). Codes 0..=8 map to `M I D N S H P = X`, as htsjdk's
  `CigarOperator.binaryToEnum` does. It returns `Err(code)` for the first code above 8. The raw
  bytes come from `bam::RecordRef::new(block)?.cigar().as_ref()`.
- `fn record_place(block: &[u8]) -> io::Result<RecordPlace>`. For a record with flag 0x4 it skips
  the CIGAR (`reference_length` 0; htsjdk `getAlignmentEnd` returns 0 without decoding). For any
  other record, a bad code gives `io::Error::new(InvalidData, format!("Unrecognized CigarOperator: {code}"))`.
  `start` comes from raw POS: `raw.wrapping_add(1)`, which is 0 for -1.
- `fn hc_read(block: &[u8], place: &RecordPlace, cram: bool) -> io::Result<HcRead>`.
  `mate_start` comes from raw PNEXT (offset 24): `None` for -1, else `Some(raw.wrapping_add(1))`
  (htsjdk `BAMRecord`: `mateAlignmentStart = PNEXT + 1`). An unmapped (0x4) read whose CIGAR does
  not decode gets `cigar: vec![]`. The other fields are unchanged.

- [ ] **Step 1: Write the failing unit tests** (`reads.rs` tests; build blocks by hand as
  `rgatk-markdup/src/cram_decode.rs` tests do, or patch the bytes of a noodles-written record):

```rust
#[test]
fn decode_cigar_follows_htsjdk_binary_to_enum() {
    let words: Vec<u8> = (0u32..=8).flat_map(|op| ((3 << 4) | op).to_le_bytes()).collect();
    let ops = decode_cigar(&words).unwrap();
    assert_eq!(ops.iter().map(|(k, _)| *k).collect::<Vec<_>>(), [
        CigarOp::Match, CigarOp::Insertion, CigarOp::Deletion, CigarOp::Skip, CigarOp::SoftClip,
        CigarOp::HardClip, CigarOp::Pad, CigarOp::SequenceMatch, CigarOp::SequenceMismatch]);
    assert_eq!(decode_cigar(&((2u32 << 4) | 9).to_le_bytes()), Err(9));
    assert_eq!(decode_cigar(&((2u32 << 4) | 15).to_le_bytes()), Err(15));
}

#[test]
fn pnext_below_minus_one_is_htsjdk_mate_start() {
    // mpileup-SCR.bam: RNEXT *, PNEXT -155264056 (raw -155264057)
    let b = block_with(/*flags*/ 99, /*rnext*/ -1, /*raw pnext*/ -155_264_057, &[(0, 5)]);
    let r = hc_read(&b, &record_place(&b).unwrap(), false).unwrap();
    assert_eq!((r.mate_contig, r.mate_start), (None, Some(-155_264_056)));
    let b = block_with(99, 0, -1, &[(0, 5)]);
    assert_eq!(hc_read(&b, &record_place(&b).unwrap(), false).unwrap().mate_start, None);
}

#[test]
fn op_9_is_ignored_on_unmapped_reads_and_fatal_on_mapped_ones() {
    let ops = [(0, 1), (9, 2), (0, 1)]; // 1M2B1M (view.003.expected.sam p005)
    let b = block_with(0x4, 0, 24, &ops);
    let p = record_place(&b).unwrap();
    assert_eq!(p.reference_length, 0);
    assert!(hc_read(&b, &p, false).unwrap().cigar.is_empty());
    let e = record_place(&block_with(0, 0, 24, &ops)).unwrap_err();
    assert_eq!(e.to_string(), "Unrecognized CigarOperator: 9");
}
```

`block_with(flags, rnext, raw_pnext, ops)` is a test helper that builds a valid record block: refID 0,
POS 1 (raw 0), name `r`, `ops` as `(code, len)` words, and SEQ/QUAL that match the read length.
Rewrite the existing tests' `bam_record` helper to return a block.

- [ ] **Step 2: Add fixtures, the raw-BAM builder and goldens.**
  - `cigar_b.sam`: `synthetic.sam` plus one line, inserted after the last read with POS ≤ 150:
    `ub1	4	chr1	150	0	1M2B1M	*	0	0	AC	II	RG:Z:rg1`.
  - `cigar_b_mapped.sam`: `synthetic.sam` plus `mb1	0	chr1	150	60	5M2B5M	*	0	0	ACGTAACGTA	IIIIIIIIII	RG:Z:rg1`, at the same place.
  - `mate_neg.sam`: `synthetic.sam` with two reads changed. `s00001` gets FLAG 99, RNEXT `*`,
    PNEXT `-155264056`, TLEN 167. `s00003` gets FLAG 83, RNEXT `=`, PNEXT `-4`, TLEN -100.
  - `sam-raw-pnext-bam.py in.sam out.bam` is modelled on `sam-raw-qual-bam.py`: read the SAM as
    bytes; pipe a copy with every PNEXT < 0 replaced by `0` to `samtools view -u --no-PG`; patch
    each such record's raw PNEXT (BAM offset 24 of the record block) to `PNEXT - 1`; bgzip to
    `out.bam.part`. Rename it to `out.bam` only once `samtools view -h --no-PG out.bam.part`
    reproduces the SAM byte for byte (samtools prints raw + 1). Add input kind `bam-raw`
    (`$INPUTS/<fx>.raw.bam` + `samtools index`) to `make-hc-vcf-cases.sh` and `vcfcases.rs`.
  - Rows (the comment block of `vcf_cases.tsv` gains `bam-raw`):

```
cigar_b.p2	cigar_b	ref.fa	bam	2	ok	-
cigar_b_mapped.fail	cigar_b_mapped	ref.fa	bam	2	fail:Unrecognized CigarOperator: 9	-
mate_neg.p2	mate_neg	ref.fa	bam-raw	2	ok	-
```

Run: `scripts/oracle/make-hc-vcf-cases.sh cigar_b.p2 cigar_b_mapped.fail mate_neg.p2`
Expected: `cigar_b.p2 exit=0 records=…`, `cigar_b_mapped.fail exit=3`, `mate_neg.p2 exit=0 records=…`.
If GATK fails `mate_neg.p2`, change its expect to `fail:<GATK's message>` and make rgatk match
that instead. Update `vcf_golden.rs` (cases 51 → 54; `fail:` cases 3 → 4; records + the two new totals).

- [ ] **Step 3: Run the tests to see them fail**

Run: `cargo test -p rgatk-hc --lib reads:: ; cargo test -p rgatk-hc --test vcf_golden`
Expected: FAIL. The unit tests fail to compile or fail on `invalid kind` and
`number too small to fit in target type`. The goldens fail for `cigar_b.p2` and `mate_neg.p2`
(rgatk errors), and `cigar_b_mapped.fail` fails because the message is `invalid kind`.

- [ ] **Step 4: Implement** the raw-block reading, `decode_cigar`, `record_place` and `hc_read` as
  specified, with htsjdk citations. Keep everything else bit-for-bit (`iupac_transform`, the
  filters and the CRAM decode rules are untouched).

- [ ] **Step 5: Run the tests**

Run: `cargo test -p rgatk-hc`
Expected: PASS, every existing golden included.

- [ ] **Step 6: Commit**

```bash
git add crates/rgatk-hc scripts/oracle tests/fixtures/hc tests/golden/hc
git commit -m "fix(hc): read PNEXT and CIGAR as htsjdk does: raw mate start, lazy CIGAR (B7, B8)"
```

---

### Task 4: B8 (MarkDuplicates) — a written record with CIGAR op > 8 fails as htsjdk's encoder does (size S)

**Files:**
- Modify: `crates/rgatk-markdup/src/record.rs` (`collect_cigar` ~320; new `check_cigar_codes`)
- Modify: `crates/rgatk-markdup/src/pass2.rs` (`Editor::write` ~412, tests)
- Create: `tests/fixtures/markdup/nosort/{cigar_b,cigar_b_mapped}.sam`; modify `cases.tsv`
- Modify: `crates/rgatk/tests/cli.rs` (exit code and message)
- Create (oracle): `tests/golden/markdup/cases/cigar_b*.cigar_b*.exit`, inputs

**Interfaces:**
- Produces: `pub fn check_cigar_codes(raw: &[u8]) -> Result<(), u32>` in `record.rs`. Raw BAM
  CIGAR words; `Err(code)` for the first code above 8.
- `Editor::write` calls it after the `remove_duplicates` early return (a removed duplicate is
  never encoded by htsjdk). It checks the record's CIGAR field, and the `CG` payload when
  `take_long_cigar` returns one. On failure it returns
  `MarkDupError::Bam(format!("record {name}: Unrecognized CigarOperator: {code}"))` (exit 1).
- `collect_cigar` maps noodles' `invalid kind` to the same text by decoding the raw words with
  `check_cigar_codes` first. This is pass 1 on mapped reads, where Picard decodes too.

- [ ] **Step 1: Write the failing tests.**
  - `pass2.rs`: `write_refuses_cigar_op_9_unless_removed`. Take a block with flag 0x4 and CIGAR
    `1M2B1M`, and call `Editor::write` with default edits. It must return `Err` whose text contains
    `Unrecognized CigarOperator: 9`. With `remove_duplicates: true` and `is_duplicate: true` it
    must return `Ok(false)`.
  - `crates/rgatk/tests/cli.rs`: `markdup_cigar_op_9_exits_1`. Run `rgatk MarkDuplicates` with the
    @wgse flags on `tests/golden/markdup/inputs/cigar_b.bam` and on `cigar_b_mapped.bam`. Assert
    exit code 1, that stderr contains `Unrecognized CigarOperator: 9`, and that no output or
    metrics file is left.
- [ ] **Step 2: Fixtures and goldens.**
  - `nosort/cigar_b.sam` is `basic.sam` plus
    `b_u9	4	chr1	1000	0	1M2B1M	*	0	0	AC	??	RG:Z:rg1`, placed after the last `chr1:1000` read.
  - `nosort/cigar_b_mapped.sam` is the same read with FLAG 0 and MAPQ 60.
  - Rows: `cigar_b	cigar_b	bam	bam	gatk	oracle	` and `cigar_b_mapped	cigar_b_mapped	bam	bam	gatk	oracle	`.

Run: `scripts/oracle/make-markdup-cases.sh cigar_b cigar_b_mapped`
Expected: both `.exit` files hold `3`. GATK's log (`data/golden-logs/cases/…`) shows
`java.lang.IllegalArgumentException: Unrecognized CigarOperator: 9`.

- [ ] **Step 3: Run to see them fail**

Run: `cargo test -p rgatk-markdup write_refuses_cigar_op_9; cargo test -p rgatk --test cases --test cli`
Expected: FAIL (`cigar_b`: "the oracle exited 3, rgatk succeeded"; `cigar_b_mapped`: message `invalid kind`).

- [ ] **Step 4: Implement** as specified. Cite `BAMRecordCodec.java:110-121` and
  `CigarOperator.java:130-145`. The check is one pass over at most `n_cigar_op` u32s per written
  record, so it costs nothing measurable.

- [ ] **Step 5: Run the tests**

Run: `cargo test -p rgatk-markdup && cargo test -p rgatk`
Expected: PASS (the determinism tests too: the error comes from the sequential order at any thread count).

- [ ] **Step 6: Commit**

```bash
git add crates/rgatk-markdup crates/rgatk/tests tests/fixtures/markdup tests/golden/markdup
git commit -m "fix(markdup): fail on a written record with CIGAR op > 8, as htsjdk does (B8)"
```

---

### Task 5: B4 + B6 — vendored noodles-cram: bases past the contig end, span-0 slices (size M)

**Files:**
- Create: `vendor/noodles-cram/` (copy of `~/.cargo/registry/src/index.crates.io-*/noodles-cram-0.104.0`, without `.cargo-ok`), `vendor/noodles-cram/LICENSE`, `vendor/noodles-cram/RGATK-PATCHES.md`
- Modify: `Cargo.toml` (root), `Cargo.lock`, `NOTICE`
- Modify (patch): `vendor/noodles-cram/src/record/sequence/iter.rs`, `src/record/sequence.rs`, `src/container/reference_sequence_context.rs`, `src/io/reader/container/slice.rs`
- Create: `crates/rgatk-common/tests/cram_decode.rs`
- Create: `tests/fixtures/hc/{past_end,zero_span}.sam`, `tests/fixtures/markdup/past_end.sam`
- Modify: `scripts/oracle/make-hc-vcf-cases.sh` (kind `cram30`), `crates/rgatk-hc/tests/common/vcfcases.rs`, `tests/fixtures/hc/vcf_cases.tsv`, `crates/rgatk-hc/tests/vcf_golden.rs`
- Modify: `scripts/oracle/make-markdup-cases.sh` (`FIXTURES=` filter), `crates/rgatk/tests/cases.rs` (`KNOWN_FAILURES`)

**Interfaces (the patch; every change is marked `// rgatk:` in the vendored source):**
- `record/sequence/iter.rs`: `ReferenceSequence::at(position) -> u8` returns `b'N'` past the
  end. `ReferenceSequence::slice(range) -> RefBases<'c>` returns the in-range part followed by
  `b'N'` for each missing position (`struct RefBases<'c> { bases: slice::Iter<'c, u8>, missing: usize }`,
  `Iterator<Item = u8>`). `State::Prepare` and `State::Finish` hold `RefBases`.
- `record/sequence.rs` `clone_into_vec`: the same rule at its three reference reads (two ranges
  and the substitution base). `try_clone_into_vec` (used by `RecordBuf` conversion, Task 6) must
  give the bytes `iter()` gives.
- `container/reference_sequence_context.rs`: `Context` gains `alignment_span: usize`.
  `try_from((id, start, span))` accepts span 0, storing `alignment_end = alignment_start` and
  `alignment_span = 0`. `alignment_span()` returns the stored span. `Context::new` (and so
  `some()` and `update()`, used by the writer) sets span = end − start + 1, so the writer is
  unchanged.
- `io/reader/container/slice.rs` `get_slice_reference_sequence`, external-reference branch:
  `start0 = alignment_start − 1`. If `start0 >= sequence.len()`, return
  `InvalidData("Requested start {start0} is beyond the sequence length {name}")`
  (`CRAMReferenceRegion.java:166-170`), before and independent of the MD5. The MD5 covers
  `sequence[start0 .. min(start0 + span, len)]` (`Slice.java:694-703`), so span 0 hashes nothing.
- Root `Cargo.toml`: `[workspace] exclude = ["vendor"]` and
  `[patch.crates-io] noodles-cram = { path = "vendor/noodles-cram" }`.

- [ ] **Step 1: Vendor the unmodified crate and confirm nothing changes.**

```bash
mkdir -p vendor && cp -R ~/.cargo/registry/src/index.crates.io-1949cf8c6b5b557f/noodles-cram-0.104.0 vendor/noodles-cram
rm -f vendor/noodles-cram/.cargo-ok
```

Add `LICENSE` with noodles' MIT text, taken from the noodles repository root
(https://github.com/zaeleus/noodles/blob/master/LICENSE; the crate tarball ships none). Add the
`Cargo.toml` entries.

Run: `cargo tree -i noodles-cram | head -1 && cargo fmt --all --check && cargo test --workspace --no-fail-fast 2>&1 | tail -3`
Expected: `noodles-cram v0.104.0 (…/vendor/noodles-cram)`; fmt prints nothing; all tests pass.
If rustfmt reports the vendored files, add `vendor/noodles-cram/rustfmt.toml` with
`disable_all_formatting = true` and say so in `RGATK-PATCHES.md`. Commit this step alone
(`build: vendor noodles-cram 0.104.0 unmodified`), so the patch diff is reviewable.

- [ ] **Step 2: Fixtures and goldens.**
  - `tests/fixtures/hc/past_end.sam`: `synthetic.sam` plus 12 reads appended on chr2, `pe01`…`pe12`.
    FLAG 0 for odd i and 16 for even i; MAPQ 60; POS `1411 + 7·(i−1)`; CIGAR `100M`, except
    `pe06` which is `40M2D58M`. SEQ is the chr2 reference from POS to 1500 (skipping the 2 deleted
    bases for `pe06`), then `ACGT` repeated to 100 bases. QUAL `I`×100; `RG:Z:rg1`. Every read runs
    past chr2's end (LN 1500).
  - `tests/fixtures/hc/zero_span.sam`: `synthetic.sam`'s header and chr1 reads, then
    `z0H`, `z0I`, `z0D`, `z0M`, `z0P`: `z<op>	16	chr2	4	1	0<op>	*	0	0	*	*	RG:Z:rg1`.
    samtools then writes chr2 as a container and slice with start 4, span 0 and MD5
    `d41d8cd98f00b204e9800998ecf8427e`, as for `xx#minimal`.
  - Input kind `cram30` is `samtools view -C -T ref --no-PG --output-fmt-option version=3.0`
    (samtools' default slicing, no `multi_seq_per_slice`), UR removed as for `cram`, then
    `samtools index` → `<fx>.cram30.cram`. The existing `cram` kind's `multi_seq_per_slice=1`
    would merge chr2 into a multi-reference slice. Add it to `make-hc-vcf-cases.sh` (and to the
    guarded cleanup) and to `vcfcases.rs`.
  - Rows:

```
past_end.p2	past_end	ref.fa	bam	2	ok	-
past_end.cram	past_end	ref.fa	cram	2	ok	-
zero_span.p2	zero_span	ref.fa	bam	2	ok	-
zero_span.cram30	zero_span	ref.fa	cram30	2	ok	-
```

  - `tests/fixtures/markdup/past_end.sam`: `basic.sam`'s `@HD`/`@RG` lines, `@SQ SN:ctg01 LN:2000`,
    and 6 unpaired FLAG-0 reads `pe1`…`pe6`. Their POS is 1961, 1961, 1971, 1971, 1981, 1981 (equal
    starts make duplicates), CIGAR `60M`, SEQ = ctg01 reference from POS to 2000 then `ACGT`
    repeated to 60, QUAL `?`×60, `RG:Z:rg1`. It is a top-level fixture, so the `*` rows of
    `cases.tsv` cover it, including `cram_in`/`cram_in_endq` (B4 through MarkDuplicates' CRAM
    input).
  - `make-markdup-cases.sh` gains `FIXTURES="<f> …"`: for `*` rows, only those fixtures are
    (re)built and only their goldens removed. Guard every `rm` with `"${VAR:?}"`.
  - rgatk refuses CRAM output of a read past its contig's end (README, documented). Add
    `("past_end.cram_out", "pe1")` and `("past_end.cram_both", "pe1")` to `KNOWN_FAILURES` in
    `crates/rgatk/tests/cases.rs`.

Run: `scripts/oracle/make-hc-vcf-cases.sh past_end.p2 past_end.cram zero_span.p2 zero_span.cram30`
Expected: four lines `exit=0 records=…`. The `.p2` and CRAM goldens of each fixture are
identical files (`cmp` them; a difference must be investigated before going on).

Run: `scripts/oracle/make-markdup-golden.sh past_end && FIXTURES=past_end scripts/oracle/make-markdup-cases.sh remove_dups remove_seq_dups scoring_total scoring_random cram_in cram_in_endq cram_out cram_both`
Expected: exit 0. Every `past_end.*.exit` is `0`.

Update `vcf_golden.rs` (cases 54 → 58, records).

- [ ] **Step 3: Write the failing rgatk-common test** `crates/rgatk-common/tests/cram_decode.rs`.
  Its helper decodes a CRAM with `cram::io::Reader` + `rgatk_common::reference::open(..).new_repository()`,
  BAM-encodes each record with noodles, and collects
  `DecodedRead { name, ref_id, flags, pos, end, cigar /* text */, seq, qual }`. A second helper
  reads the same fixture's BAM the same way.

```rust
#[test]
fn reads_past_the_contig_end_decode_as_from_bam() {
    let (cram, bam) = (decode_cram("past_end.cram", "ref.fa"), read_bam("past_end.bam"));
    assert_eq!(cram.len(), bam.len());
    for (c, b) in cram.iter().zip(&bam) { assert_eq!((&c.name, &c.cigar, &c.seq), (&b.name, &b.cigar, &b.seq)); }
    assert!(cram.iter().any(|r| r.name == "pe12" && r.end > 1500));
}

#[test]
fn span_zero_slices_are_read() {
    assert!(slice_contexts("zero_span.cram30.cram").iter().any(|c| c.reference_sequence_id() == 1 && c.alignment_span() == 0));
    let names: Vec<_> = decode_cram("zero_span.cram30.cram", "ref.fa").into_iter().filter(|r| r.ref_id == 1).map(|r| r.name).collect();
    assert_eq!(names, ["z0H", "z0I", "z0D", "z0M", "z0P"]);
}
```

Paths are relative to `tests/golden/hc/inputs/` and `tests/fixtures/hc/` from
`CARGO_MANIFEST_DIR/../..`.

- [ ] **Step 4: Run to see them fail**

Run: `cargo test -p rgatk-common --test cram_decode; cargo test -p rgatk-hc --test vcf_golden; cargo test -p rgatk --test cases`
Expected: FAIL. `past_end` panics at `iter.rs:30`; `zero_span` gives "number would be zero for
non-zero type"; `past_end.cram_in*` panics in MarkDuplicates.

- [ ] **Step 5: Apply the patch** described in Interfaces. Write `RGATK-PATCHES.md`: the upstream
  version, each changed file and function, the htsjdk rule it follows (file:line), and "MIT,
  modified by rgatk contributors 2026". Add a `NOTICE` entry: noodles-cram 0.104.0,
  Copyright (c) Michael Macias, MIT, vendored and modified under `vendor/noodles-cram/`.

- [ ] **Step 6: Run the tests and CI checks**

Run: `cargo test --workspace --no-fail-fast && cargo fmt --all --check && cargo clippy --workspace --all-targets -- -D warnings`
Expected: PASS, no output from fmt, no clippy warnings. Optionally also run
`cargo test --manifest-path vendor/noodles-cram/Cargo.toml --offline`; upstream's own tests must
still pass.

- [ ] **Step 7: Commit**

```bash
git add Cargo.toml Cargo.lock NOTICE vendor crates/rgatk-common/tests crates/rgatk-hc/tests crates/rgatk/tests scripts/oracle tests
git commit -m "fix(cram): patch noodles-cram for reads past the contig end and span-0 slices (B4, B6)"
```

---

### Task 6: B5 — lower-case `H` tags from CRAM (size S)

**Files:**
- Create: `crates/rgatk-common/src/cram_record.rs` (+ `pub mod cram_record;` in `lib.rs`)
- Modify: `crates/rgatk-hc/src/reads.rs` (`read_cram_container`), `crates/rgatk-markdup/src/cram_decode.rs` (`encode_as_htsjdk_bam`), `crates/rgatk-common/tests/cram_decode.rs`
- Create: `tests/fixtures/hc/hex_lower.sam`, `tests/fixtures/markdup/hex_lower.sam`; rows; goldens

**Interfaces:**
- Produces: `pub fn write_as_bam<W: Write>(writer: &mut bam::io::Writer<W>, header: &sam::Header, record: &cram::Record<'_>) -> io::Result<()>`.
  It first calls noodles' `write_alignment_record`, which writes nothing on an encode error. If
  that fails, it converts the record with `RecordBuf::try_from_alignment_record`. When
  `upper_case_hex` changed something, it writes the `RecordBuf`; otherwise it returns the
  **original** error.
- Produces: `pub fn upper_case_hex(data: &mut sam::alignment::record_buf::Data) -> bool`. It
  upper-cases each `Hex` value that is even-length and made only of ASCII hex digits of either
  case, and returns whether any value changed. Values with other characters are left alone, so
  they still fail. That matches htsjdk's `NumberFormatException` (GATK exit 3).
- HC (`read_cram_container`) and MarkDuplicates (`encode_as_htsjdk_bam`) call `write_as_bam`.

- [ ] **Step 1: Write the failing tests** (unit tests in `cram_record.rs`):

```rust
#[test]
fn upper_cases_only_valid_hex() {
    let mut d = data(&[("XH", "dead00beef"), ("XU", "CAFE"), ("XM", "Ab0F"), ("XZ", "zz"), ("XO", "abc")]);
    assert!(upper_case_hex(&mut d));
    assert_eq!(hex_values(&d), [("XH", "DEAD00BEEF"), ("XU", "CAFE"), ("XM", "AB0F"), ("XZ", "zz"), ("XO", "abc")]);
}

#[test]
fn invalid_hex_is_still_refused() { /* a RecordBuf with XZ:H:zz written through the fallback path → Err "invalid hex" */ }

#[test]
fn fallback_encoding_equals_noodles_encoding() {
    // every record of tests/golden/hc/inputs/{synthetic_rev,past_end,zero_span.cram30}.cram:
    // the RecordBuf path's bytes == write_alignment_record's bytes
}
```

In `tests/cram_decode.rs`: `lower_case_hex_tags_decode`. Decode `hex_lower.cram` with
`write_as_bam`. Reads `s00001`…`s00010` carry `XH` = `DEAD00BEEF`, and `s00021` carries `XM` = `AB0F`.
Switch the file's `decode_cram` helper to `write_as_bam`.
- [ ] **Step 2: Fixtures and goldens.**
  - HC `hex_lower.sam` is `synthetic.sam` with tags appended: `\tXH:H:dead00beef` on
    `s00001`–`s00010`, `\tXU:H:CAFE` on `s00011`–`s00020`, `\tXM:H:Ab0F` on `s00021`.
    Row: `hex_lower.cram	hex_lower	ref.fa	cram	2	ok	-`.
  - MD `hex_lower.sam` is `basic.sam` with `\tXH:H:dead00beef` on `b_s1` and `\tXM:H:Ab0F` on
    `b_s2`. The `*` rows cover it, including `cram_in`.

Run: `scripts/oracle/make-hc-vcf-cases.sh hex_lower.cram && scripts/oracle/make-markdup-golden.sh hex_lower && FIXTURES=hex_lower scripts/oracle/make-markdup-cases.sh remove_dups remove_seq_dups scoring_total scoring_random cram_in cram_in_endq cram_out cram_both`
Expected: all exit 0. In `cases/hex_lower.cram_in.bam`, GATK wrote `XH` as `B:c,-34,-83,0,-66,-17` (htsjdk's `byte[]`).
Update `vcf_golden.rs` (cases 58 → 59, records).

- [ ] **Step 3: Run to see them fail**

Run: `cargo test -p rgatk-common; cargo test -p rgatk-hc --test vcf_golden; cargo test -p rgatk --test cases`
Expected: FAIL (`invalid hex` in HC and in `hex_lower.cram_in`/`cram_in_endq`/`cram_both`).

- [ ] **Step 4: Implement** `write_as_bam` / `upper_case_hex` and switch both callers. Cite
  `StringUtil.java:394-414` and `ReadTag.java:384-386`.

- [ ] **Step 5: Run the tests**

Run: `cargo test --workspace`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add crates tests scripts/oracle
git commit -m "fix(cram): accept lower-case H tag values from CRAM, as htsjdk does (B5)"
```

---

### Task 7: B3 — CRAM 2.1 input for HaplotypeCaller (size M–L, about 400 lines with tests)

**Files:**
- Create: `crates/rgatk-common/src/cram_bytes.rs`: move `take`, `take_u8`, `take_u32`,
  `take_i32`, `take_itf8`, `take_ltf8`, `write_itf8`, `write_ltf8` and `crc32` (with its test) out
  of `crates/rgatk-markdup/src/cram_container.rs`, made `pub`. `cram_container.rs` imports them.
- Create: `crates/rgatk-common/src/cram21.rs`
- Modify: `crates/rgatk-hc/src/reads.rs` (`detect_format`, `Source::Cram`, `ReadSource::open`, `Inner::Cram`), `crates/rgatk-common/tests/cram_decode.rs`
- Modify: `scripts/oracle/make-hc-vcf-cases.sh` (kind `cram21`), `crates/rgatk-hc/tests/common/vcfcases.rs`, `tests/fixtures/hc/vcf_cases.tsv`, `crates/rgatk-hc/tests/vcf_golden.rs`, `crates/rgatk/tests/hc_cli.rs`, `README.md`

**Interfaces:**
- `pub fn check_cram_version(major: u8, minor: u8) -> Result<(), String>`. Accepts 2.1, 3.0 and
  3.1. 3.1 is rgatk's documented extra, K4. Any other version gives
  `Err(format!("CRAM version {major}.{minor} is not supported"))` (`CramIO.java:131-132`).
- `pub struct Cram21As30<R>`, created by `pub fn new(inner: R) -> io::Result<Self>` from a stream
  at offset 0 holding `CRAM\x02\x01`. Its `impl<R: Read> Read` yields the CRAM 3.0 form of the file:
  1. the file definition with version bytes `3, 0` and the same 20-byte file id;
  2. then each container, copied with three changes:
     - its header gets a CRC32;
     - each block gets a CRC32 after its data;
     - the header's length and landmarks are recomputed (each landmark shifts by 4 bytes per
       earlier block; a landmark not at a block start is `InvalidData`).
  3. The 2.1 EOF container (`ContainerHeader.isEOF` v2 rule: length 11, reference -1, start
     4542278, 1 block) becomes the spec's 38-byte CRAM 3.0 EOF container
     (`0f 00 00 00 ff ff ff ff 0f e0 45 4f 46 00 00 00 00 01 00 05 bd d9 4f 00 01 00 06 06 01 00 01 00 01 00 ee 63 01 4b`).
  4. A container's blocks are read by their own sizes. If they extend past the header's length
     (the htsjdk 2.1 header-container quirk) the blocks win. Bytes after the last block, inside
     the length, are copied as they are.
- `impl<R: Read + Seek> Seek for Cram21As30<R>`. `SeekFrom::Start(0)` restarts. `SeekFrom::Start(n)`
  for `n ≥ 26` is a container start **in the 2.1 file's coordinates** (the `.crai` offsets): it
  seeks the inner stream, drops the buffer and returns `Ok(n)`. Anything else is `Unsupported`.
- `pub enum CramInput<R> { V3(R), V21(Cram21As30<R>) }` with `Read + Seek`, and
  `pub fn open(mut inner: R, major: u8, minor: u8) -> io::Result<Self>`.
- HC: `detect_format` returns `Format::Cram { major, minor }`. On a failed
  `check_cram_version` it returns `HcError::Reads { path, message }`, before any index lookup
  (htsjdk reads the CRAM header first). `Source::Cram.reader` becomes
  `cram::io::Reader<BufReader<CramInput<File>>>`.

- [ ] **Step 1: Move the byte helpers** to `cram_bytes.rs`, with no behaviour change.

Run: `cargo test -p rgatk-markdup -p rgatk-common`
Expected: PASS. Commit (`refactor: move CRAM byte helpers to rgatk-common`).

- [ ] **Step 2: Write the failing unit tests** in `cram21.rs`. Make 3.0 bytes in the test with
  noodles' `cram::io::Writer` (a few records on two contigs of a small in-memory FASTA, so there
  are ≥ 2 data containers). Write `fn to_cram21(v30: &[u8]) -> Vec<u8>` as the inverse: drop
  the CRCs, recompute lengths and landmarks, 2.1 EOF (`0b 00 00 00 ff ff ff ff ff e0 45 4f 46 00 00 00 00 01 00 00 01 00 06 06 01 00 01 00 01 00`), version `2, 1`.

```rust
#[test] fn version_check_matches_htsjdk() {
    assert!(check_cram_version(2, 1).is_ok() && check_cram_version(3, 0).is_ok() && check_cram_version(3, 1).is_ok());
    assert_eq!(check_cram_version(2, 0).unwrap_err(), "CRAM version 2.0 is not supported");
    assert_eq!(check_cram_version(1, 0).unwrap_err(), "CRAM version 1.0 is not supported");
    assert_eq!(check_cram_version(4, 0).unwrap_err(), "CRAM version 4.0 is not supported");
}
#[test] fn round_trip_restores_the_cram30_bytes() { /* read_to_end(Cram21As30::new(to_cram21(v30))) == v30 */ }
#[test] fn eof_container_becomes_the_cram30_eof() { /* last 38 bytes as listed */ }
#[test] fn header_container_shorter_than_its_block() { /* 2.1 header container length − 4: still round-trips, length fixed */ }
#[test] fn seek_to_any_container_offset() { /* for each 2.1 container start: seek, read one container, == the 3.0 container */ }
#[test] fn landmark_not_at_a_block_start_is_invalid_data() { /* corrupt one landmark */ }
```

In `tests/cram_decode.rs`: `cram21_decodes_as_cram30`. The records of `synthetic.cram21.cram`,
read through `CramInput`, equal those of `synthetic.bam` (name, flags, pos, cigar, seq).
- [ ] **Step 3: Fixtures and goldens.**
  - Input kind `cram21` is `samtools view -C -T ref --no-PG --output-fmt-option version=2.1`,
    then UR removed with `samtools reheader` (checked: works on 2.1), then `samtools index` →
    `<fx>.cram21.cram`. Add it to `make-hc-vcf-cases.sh` (and the guarded cleanup) and to
    `vcfcases.rs`.
  - Rows:

```
synthetic.cram21	synthetic	ref.fa	cram21	2	ok	-
synthetic.cram21.L	synthetic	ref.fa	cram21	2	ok	-L chr1:600-1300 -L chr2:200-1000
```

Run: `scripts/oracle/make-hc-vcf-cases.sh synthetic.cram21 synthetic.cram21.L`
Expected: two lines `exit=0 records=…`. `head -c 6 tests/golden/hc/inputs/synthetic.cram21.cram | od -c` shows `C R A M 002 001`.
Update `vcf_golden.rs` (cases 59 → 61, records).
  - `crates/rgatk/tests/hc_cli.rs`: `cram_2_0_is_refused_like_gatk`. Write a temporary file of
    `CRAM\x02\x00` plus 20 zero bytes, and run `rgatk HaplotypeCaller -R tests/fixtures/hc/ref.fa -I it -O out.vcf`.
    Expect exit 1, stderr containing `CRAM version 2.0 is not supported`, and no `out.vcf`.

- [ ] **Step 4: Run to see them fail**

Run: `cargo test -p rgatk-common; cargo test -p rgatk-hc --test vcf_golden; cargo test -p rgatk --test hc_cli`
Expected: FAIL (`container header checksum mismatch`; missing module).

- [ ] **Step 5: Implement** `cram21.rs` and wire it into HC. Cite `ContainerHeader.java:133-145,
  240-248`, `Block.java:269-292`, `Slice.java:146-149`, `CramIO.java:47-58, 131-132` and
  `Container.java:236-245`. Update the README's HaplotypeCaller **Input** bullet: "BAM or CRAM
  (2.1, 3.0 or 3.1; GATK reads 2.1 and 3.0)".

- [ ] **Step 6: Run the tests**

Run: `cargo test --workspace && cargo clippy --workspace --all-targets -- -D warnings`
Expected: PASS.

- [ ] **Step 7: Check on the corpus inputs.**

Run: `ONLY='[cram2.1]' CASES='hc hcgvcf' scripts/oracle/hts-corpus.sh` (GATK runs are reused).
Expected: every `[cram2.1]` row is SAME or BOTH_FAIL, except `xx#rg.sam [cram2.1]` (two samples,
K6). `ONLY=mpileup.4.cram` gives SAME.

- [ ] **Step 8: Commit**

```bash
git add crates scripts/oracle tests README.md
git commit -m "feat(hc): read CRAM 2.1 through a 2.1-to-3.0 stream adapter (B3)"
```

---

### Task 8 (optional, user decision): MarkDuplicates reads CRAM 2.1 (K3) (size S)

Not one of B1–B8. It turns the accepted divergence K3 into SAME with the Task 7 adapter. Skip it
if the user wants the scope limited to B1–B8.

**Files:** `crates/rgatk-markdup/src/input.rs` (`detect_input_format`: (2,1) → `InputFormat::Cram`,
(2,0) → `UnsupportedInput` "CRAM 2.0"; `open_input` and `Containers.reader` over
`BufReader<CramInput<File>>`; the `detect` test now expects `CRAM\x02\x01` → `Cram`),
`crates/rgatk-markdup/src/error.rs` (text "BAM or CRAM 2.1/3.x"), `crates/rgatk/src/markdup_cmd.rs:119` (help),
`scripts/oracle/make-markdup-cases.sh` (input kind `cram21` → `inputs/<f>.v21.cram`, same recipe as
`cram31` with `version=2.1`), `crates/rgatk/tests/cases.rs` (`input_path`: `"cram21"`),
`tests/fixtures/markdup/cases.tsv` (row `cram_in_v21	cram_edges	cram21	bam	gatk	oracle	`), and `README.md` ("CRAM (2.1, 3.0 or 3.1 …)").

- [ ] **Step 1:** Add the row and run `scripts/oracle/make-markdup-cases.sh cram_in_v21`. Expected:
  exit 0, `cases/cram_edges.cram_in_v21.exit` = `0`.
- [ ] **Step 2:** `cargo test -p rgatk --test cases` fails ("CRAM 2.x is not supported").
- [ ] **Step 3:** Implement. `peek_container_reference` keeps working, because it reads the adapter's 3.0 bytes.
- [ ] **Step 4:** `cargo test --workspace`: PASS.
- [ ] **Step 5:** Commit `feat(markdup): read CRAM 2.1 input (K3)`.

---

### Task 9: Re-run the corpus and update the results (size M; about 1 h of wall time)

**Files:** `docs/superpowers/results/2026-12-hts-corpus.md`, `README.md` if a statement changed.

- [ ] **Step 1: Keep the old summary, rebuild, rerun.**

```bash
cp data/hc/corpus/summary.tsv data/hc/corpus/summary.before-fixes.tsv
cargo build --release
scripts/oracle/hts-corpus.sh 2>&1 | tail -40
```

GATK runs are reused (same command lines). The ggvcf rows whose gVCFs both tools now produce run
GATK once each.

- [ ] **Step 2: Check for no regressions.** Every row that was SAME is still SAME:

Run: `awk -F'\t' 'NR==FNR { if ($7=="SAME") s[$1 FS $3]=1; next } FNR>1 && ($1 FS $3) in s && $7!="SAME"' data/hc/corpus/summary.before-fixes.tsv data/hc/corpus/summary.tsv`
Expected: no output.

- [ ] **Step 3: Check the totals.** If every fix lands, they are:

| Case | SAME | DIFF_OUTPUT | DIFF_EXIT | BOTH_FAIL | SKIP |
|---|---:|---:|---:|---:|---:|
| md | 0 | 0 | 121 | 944 | 0 |
| mdflow | 32 | 2 | 38 | 993 | 0 |
| hc | 260 | 0 | 41 | 295 | 736 |
| hcgvcf | 257 | 0 | 33 | 306 | 736 |
| ggvcf | 257 | 0 | 0 | 0 | 1075 |

- mdflow: B1 → SAME (+16). K7's 2 rows stay DIFF_OUTPUT. B8 → BOTH_FAIL. With Task 8, the 3 K3
  rows move too; classify them.
- hc: 33 K4 + 7 K6 + `xx#rg [cram2.1]` (K6) remain DIFF_EXIT.
- hcgvcf: only K4 (33) remains.
- ggvcf: the 45 newly comparable rows and B2's 12 are SAME.

Every remaining DIFF row must be a K kind. Any other row is a new finding: stop and report it.

- [ ] **Step 4: Update the results doc** (aggregate numbers only):
  - mark B1–B8 "Fixed" with their commits;
  - correct B6's cause (alignment span 0 in the container and slice headers, not zero-length
    CIGAR ops);
  - give B8's traced HaplotypeCaller path (query filter and `MappedReadFilter` order);
  - name the vendored noodles-cram patch;
  - refresh the Totals and BOTH_FAIL tables (CRAM 2.0 rows now carry GATK's own message);
  - set K3's text according to Task 8.

- [ ] **Step 5: Final CI-equivalent run**

Run: `cargo fmt --all --check && cargo clippy --workspace --all-targets -- -D warnings && cargo test --workspace --no-fail-fast`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add docs/superpowers/results/2026-12-hts-corpus.md README.md
git commit -m "docs: hts corpus after the B1-B8 fixes"
```

---

## Deferred (known, not fixed here)

- A **multi-reference** CRAM slice holding a mapped read that *starts* past its contig end:
  htsjdk throws (`CRAMReferenceRegion.java:166`) while the patched noodles decodes `N`s. No
  writer known to us produces it.
- Raw **POS < -1** on a BAM record: HC now follows htsjdk (`POS + 1`). rgatk MarkDuplicates'
  CRAM *output* of a record with PNEXT < -1 is not covered.
- `gatk_command_line_header` escapes a `"` at the very start of the command line, where Java's
  regex would not. That is cosmetic, because GATK's own `##GATKCommandLine` is excluded from
  comparison.
