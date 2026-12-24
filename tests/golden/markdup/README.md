# MarkDuplicates flow-mode golden set (GATK 4.7.0.0)

Files whose records are the same under 4.6.2.0 and 4.7.0.0 were not replaced, so their headers still
name 4.6.2.0 ([what changed](../../../docs/superpowers/results/2026-12-gatk-4.7.md)).

Inputs: `tests/fixtures/markdup/*.sam` (hand-designed; `scripts/gen-markdup-fixtures.py` emits them
deterministically, but the committed `.sam` files are authoritative). Argument sets: `tests/fixtures/markdup/argsets.tsv`.

Regenerate (needs `samtools` on PATH and the GATK oracle from `scripts/oracle/install.sh`):

    scripts/oracle/make-markdup-golden.sh            # all fixtures
    scripts/oracle/make-markdup-golden.sh basic      # one fixture

The script exports `TZ=America/St_Johns` (only `run_dates` depends on it).

Per fixture: `<f>.sorted.bam` (plain `samtools sort`, the exact GATK input) and per argset
`<f>.<argset>.{bam,metrics.txt,exit}`. Non-zero `.exit` means no `.bam`/`.metrics.txt`
(`paired_error`: exit 3, "FLOW_MODE does not support paired reads"). GATK stderr logs go to
`data/golden-logs/` (git-ignored). Every metrics file has no `## HISTOGRAM` section.

Reads flagged 0x400 by GATK under `wgse` (all other reads are not duplicates). Parenthesised names are the kept members.

- `basic`: b_s1, b_s3 (b_s2 kept, highest quality sum); b_t2 (b_t1 kept: equal score, earlier wins).
- `strands`: s_a1 only (reverse, same start+end). s_b/s_d (reverse, same end, starts 5/2 apart) and
  s_e (forward, ends 5 apart) are not dups under `wgse`; `flowdefault` flags s_b1, s_d1, s_e1 too;
  `variants` flags s_d1 (end uncertainty 2). Orientation-only separation: s_f_rev ends at 6000 where s_f_fwd
  starts, s_g_rev (unclipped end 7000) vs s_g_fwd (unclipped start 7000, aligned coordinates differ): nothing
  in these pairs is flagged under any argset, including `flowdefault` where read1 is the only coordinate.
- `ends`: e_0a (e_0b kept; ends 1039 vs 1040/1041/1042/1045 are separate at uncertainty 0).
  `variants` chains e_0a, e_0b, e_1, e_2 with e_3 (end uncertainty 2; e_3 kept, e_6 is out of range) and
  flags e_s0 (start uncertainty 1). `FLOW_SKIP_FIRST_N_FLOWS 2` (`variants`): k_t5g, k_tg, k_a4, k_g8 share
  start 8000 and are one set under every other argset (wgse flags k_t5g, k_tg, k_a4; k_g8 kept) but none is
  flagged under `variants` (skipped starts 8006/8002/8004/8008). k_w1 (k_w2 kept) and k_r1 (k_r2 kept) are dups
  only under `variants`: different starts/ends become equal after skipping.
- `clipping`: c_f1, c_g1, c_g2, c_r1, c_s1, c_h2, c_i2 (aligned coordinates equal, unclipped differ,
  both strands, soft and hard clips). `flowdefault` (unclipped start/end) flags a different subset.
- `no_flow_order`: n_a1, n_b1, n_c1 (n_b1/n_c1 are dups only because unclipped coordinates are used).
  n_d_fwd/n_d_rev (unclipped reverse end == unclipped forward start) are separated by orientation only.
- `tm_tags`: under `wgse` (aligned coordinates, `tm` ignored) t_f_Z/t_r_Z are the highest-quality reads and are
  kept (t_f_A t_f_Q t_f_AQ t_f_none, t_r_* likewise, t_f_clipA, t_r_clipA flagged). Under `endquality`/`variants`
  Z reads are flagged because their end is insignificant (score -1): t_f_Z, t_r_Z (same coordinates), t_f_Zend,
  t_r_Zend (ends differ from the set, joined only because insignificant), t_f_clipZ, t_r_clipZ. Q branch:
  `endquality` (Q known end) keeps t_f_Qend/t_r_Qend alone and keeps t_f_clipQ/t_r_clipQ (flagging t_f_plain2/t_r_plain2);
  `variants` (Q insignificant) flags t_f_Qend, t_r_Qend, t_f_clipQ, t_r_clipQ and keeps the plain reads.
- `qcfail`: q_bad (QC-fail, highest qualities, loses), q_ok1 (q_ok2 kept); q_rbad1, q_rbad2 (reverse, QC-fail; q_rok kept).
- `quals`: u_f_all14, u_f_all15, u_f_start14, u_f_rightHi (u_f_start16 kept: homopolymer-start quality);
  u_g_rightHi (u_g_leftHi kept); reverse u_r_leftHi, u_r_all14 (u_r_rightHi and u_r_all15 kept: direction
  and 14/15 threshold); u_h_mix, u_h_all14 (u_h_17 kept); u_k_14 (u_k_15 kept); threshold too low: u_m_all14
  (u_m_ten20 kept; counting qual 14 would give 560 > 200); threshold too high: u_n_ten20 (u_n_all15 kept).
  `endquality`: u_e_hphead and u_e_hptail are flagged (homopolymer crossing the 10-base window pulls in the
  quality-5 base, so u_e_nohphead/u_e_nohptail with the same quals but no run win; the hp reads come first in file).
- `mixed`: m_dup1 (m_keep kept; DT removed from both), m_nopg, m_pair_mu 1097 (mate-unmapped paired read treated
  as a fragment; its unmapped mate 133 is not flagged), m_rdup (reverse), m_c2_dup (chr2; keeper m_c2_keep's
  pre-existing 0x400 is cleared). Cleared: pre-existing 0x400 on m_preflag, m_sec, m_unmapped_placed_dup, m_u3.
  Secondary m_sec/supplementary m_supp, m_suppf and placed-unmapped reads are never flagged. pgC occurs only on
  unplaced unmapped reads after pass 1 stops, so their PG is removed in the output.
- `libraries`: l_a1 (libA; l_a2 in rg2 kept), l_n1 (Unknown Library: rg4 without LB and RG `missing` share it;
  l_n2 kept), l_d1 (reverse libA). libB reads at the same position are never dups of libA.
- `read_names`: A, B (C:...:1101:100:200 kept, smallest tile/x/y though last in file); M:1:2000:6:7 (5-field,
  tile 2000, first in file) is flagged and D:...:1101:1:1 kept (rejecting 5-field names would keep M); E:...:6:1:1
  flagged, M:1101:5:6:7 (5-field, tile 5) kept; T:...:2:5:5 (tile 65537 wraps to 1, T:...:65537 kept); X:...:100:5
  (x 40000 wraps to -25536, kept); Y:...:5000 and Y:...:70000 (y 40000 wraps negative, kept); P and plainname
  (read_abc:def:ghi:jkl kept: unparsable names default to -1 and sort before tile 3); 12345 (Z with tile -3 kept);
  J:...:10abc (trailing junk parses as 10; J:...:5 kept); S:1:FC:1:1:1:1 (lower score, loses despite smallest
  location). Field counts 3/4/6 mean no location: V:1:FC:1:0:0:0, V:...:0x, V:...:0y (tile 0, first in file) are
  flagged and `1:2:3`, `n:1:2:3`, `n:m:1:2:3:4` (-1) are kept.
- `existing_pg`: p_a, p_c (p_b kept); the new PG ID is allocated around existing `MarkDuplicates`, `MarkDuplicates.1`.
- `run_dates`: dt_b (dt_a kept). The point is the header: htsjdk re-parses every `@RG DT` and writes it as
  `yyyy-MM-dd'T'HH:mm:ssZ` in the JVM's default zone, so the golden set is generated with
  `TZ=America/St_Johns` (set by `make-markdup-golden.sh`; the golden test runs rgatk with the same `TZ`).
  Covers offsets with/without colon, date-only, year-only, fractions, lenient overflow, pre-epoch truncation,
  DST, trailing junk after `Z`, and an unparseable value kept verbatim.
- `paired_error`: no output, exit 3.
- `empty`: no records; metrics has the header row and a lib1 row of zeros (pre-filled from the @RG).

## Option cases (`cases/`, `inputs/`)

`tests/fixtures/markdup/cases.tsv` (its header comment documents the columns and the `@wgse`,
`@raw`, `@noref`, `{IN}` conventions) is a second table, beside `argsets.tsv`, for options other
than the flow arguments. Regenerate with:

    scripts/oracle/make-markdup-cases.sh               # every case (empties cases/ and inputs/)
    scripts/oracle/make-markdup-cases.sh pg_custom     # one case

Per `oracle` row and fixture: `cases/<fixture>.<case>.{exit,bam,metrics.txt}` (only `.exit` when
the oracle fails). `reject` and `same:` rows have no goldens. `inputs/<fixture>.bam` are the
`tests/fixtures/markdup/nosort/*.sam` fixtures converted with `samtools view -b` (not sorted:
headers `SO:unsorted` and no `@HD`, records in coordinate order); other fixtures use
`<fixture>.sorted.bam` above. `make-markdup-golden.sh` leaves both directories alone. Logs go to
`data/golden-logs/cases/`. Tested by `crates/rgatk/tests/cases.rs`.

- `pg_custom`, `pg_short`, `legacy_header`: new `@PG` IDs allocated from `MD2` (`MD2`, `MD2.5`,
  `MD2.6` on `mixed`; `MD2`, `MD2.4`, `MD2.5` on `existing_pg`) with the given `PN`.
- `pg_null`: no `@PG` added and every record keeps its `PG` (pgC included); `DT` still removed.
- `comments`, `legacy_header`: `@CO` lines in command-line order.
- `assume_sorted`, `assume_order`, `assume_no_hd`: output header `@HD VN:1.6 SO:coordinate`
  (created for `no_hd`). `unsorted_header`: exit 3, "This program requires input that are either
  coordinate or query sorted".

Metrics column order seen: UNPAIRED_WITH_TLEN, UNPAIRED_DUPS_WITHOUT_TLEN, UNPAIRED_DUPS_WITH_TLEN,
UNPAIRED_DUP_RATE_WITHOUT_TLEN, UNPAIRED_DUP_RATE_WITH_TLEN, LIBRARY, UNPAIRED_READS_EXAMINED,
READ_PAIRS_EXAMINED, SECONDARY_OR_SUPPLEMENTARY_RDS, UNMAPPED_READS, UNPAIRED_READ_DUPLICATES,
READ_PAIR_DUPLICATES, READ_PAIR_OPTICAL_DUPLICATES, PERCENT_DUPLICATION, ESTIMATED_LIBRARY_SIZE.
