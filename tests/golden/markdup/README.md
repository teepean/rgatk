# MarkDuplicates flow-mode golden set (GATK 4.6.2.0)

Inputs: `tests/fixtures/markdup/*.sam` (hand-designed; `scripts/gen-markdup-fixtures.py` emits them
deterministically, but the committed `.sam` files are authoritative). Argument sets: `tests/fixtures/markdup/argsets.tsv`.

Regenerate (needs `samtools` on PATH and the GATK oracle from `scripts/oracle/install.sh`):

    scripts/oracle/make-markdup-golden.sh            # all fixtures
    scripts/oracle/make-markdup-golden.sh basic      # one fixture

Per fixture: `<f>.sorted.bam` (plain `samtools sort`, the exact GATK input) and per argset
`<f>.<argset>.{bam,metrics.txt,exit}`. Non-zero `.exit` means no `.bam`/`.metrics.txt`
(`paired_error`: exit 3, "FLOW_MODE does not support paired reads"). GATK stderr logs go to
`data/golden-logs/` (git-ignored). Every metrics file has no `## HISTOGRAM` section.

Reads flagged 0x400 by GATK under `wgse` (all other reads are not duplicates). The first listed
read of each set is the lower-scoring/later one; the kept read is the set member not listed.

- `basic`: b_s1, b_s3 (b_s2 kept, highest quality sum); b_t2 (b_t1 kept: equal score, earlier wins).
- `strands`: s_a1 only (reverse, same start+end). s_b/s_d (reverse, same end, starts 5/2 apart) and
  s_e (forward, ends 5 apart) are not dups under `wgse`; `flowdefault` flags s_b1, s_d1, s_e1 too;
  `variants` flags s_d1 (end uncertainty 2). Forward+reverse at 3000 are never dups.
- `ends`: e_0a (e_0b kept; ends 1039 vs 1040/1041/1042/1045 are separate at uncertainty 0).
  `variants` additionally chains e_0a, e_0b, e_1, e_2 (end uncertainty 2) and flags e_s0 (start uncertainty 1).
- `clipping`: c_f1, c_g1, c_g2, c_r1, c_s1, c_h2, c_i2 (aligned coordinates equal, unclipped differ,
  both strands, soft and hard clips). `flowdefault` (unclipped start/end) flags a different subset.
- `no_flow_order`: n_a1, n_b1, n_c1 (n_b1/n_c1 are dups only because unclipped coordinates are used).
- `tm_tags`: t_f_A, t_f_Q, t_f_Z, t_f_AQ, t_r_A, t_r_Q, t_r_Z, t_r_AQ, t_f_clipA, t_r_clipA.
  `tm` is ignored under `wgse`; under `endquality`/`variants` t_*_clipZ (tm Z, end insignificant) are also flagged.
- `qcfail`: q_bad (QC-fail, highest qualities, loses), q_ok1 (q_ok2 kept); q_rbad1, q_rbad2 (reverse, QC-fail; q_rok kept).
- `quals`: u_f_all14, u_f_all15, u_f_start14, u_f_rightHi (u_f_start16 kept: homopolymer-start quality);
  u_g_rightHi (u_g_leftHi kept); reverse u_r_leftHi, u_r_all14 (u_r_rightHi and u_r_all15 kept: direction
  and 14/15 threshold); u_h_mix, u_h_all14 (u_h_17 kept); u_k_14 (u_k_15 kept, forward 14 vs 15).
- `mixed`: m_dup1 (m_keep kept; DT removed from both), m_nopg, m_pair_mu 1097 (mate-unmapped paired read treated
  as a fragment; its unmapped mate 133 is not flagged), m_rdup (reverse), m_c2_dup (chr2; keeper m_c2_keep's
  pre-existing 0x400 is cleared). Cleared: pre-existing 0x400 on m_preflag, m_sec, m_unmapped_placed_dup, m_u3.
  Secondary m_sec/supplementary m_supp, m_suppf and placed-unmapped reads are never flagged. pgC occurs only on
  unplaced unmapped reads after pass 1 stops, so their PG is removed in the output.
- `libraries`: l_a1 (libA; l_a2 in rg2 kept), l_n1 (Unknown Library: rg4 without LB and RG `missing` share it;
  l_n2 kept), l_d1 (reverse libA). libB reads at the same position are never dups of libA.
- `read_names`: A, B (C:...:1101:100:200 kept, smallest tile/x/y though last in file); D (M:1101:5:6:7, 5-field, kept);
  T:...:2:5:5 (tile 65537 wraps to 1, kept); X:...:100:5 (x 40000 wraps to -25536, kept); Y:...:5000 and Y:...:70000
  (y 40000 wraps negative, kept); P and plainname (unparsable read_abc... kept, all -1); 12345 (Z with tile -3 kept);
  J:...:10abc (trailing junk parses as 10; J:...:5 kept); S:1:FC:1:1:1:1 (lower score, loses despite smallest location).
- `existing_pg`: p_a, p_c (p_b kept); the new PG ID is allocated around existing `MarkDuplicates`, `MarkDuplicates.1`.
- `paired_error`: no output, exit 3.
- `empty`: no records, metrics with header row only.

Metrics column order seen: UNPAIRED_WITH_TLEN, UNPAIRED_DUPS_WITHOUT_TLEN, UNPAIRED_DUPS_WITH_TLEN,
UNPAIRED_DUP_RATE_WITHOUT_TLEN, UNPAIRED_DUP_RATE_WITH_TLEN, LIBRARY, UNPAIRED_READS_EXAMINED,
READ_PAIRS_EXAMINED, SECONDARY_OR_SUPPLEMENTARY_RDS, UNMAPPED_READS, UNPAIRED_READ_DUPLICATES,
READ_PAIR_DUPLICATES, READ_PAIR_OPTICAL_DUPLICATES, PERCENT_DUPLICATION, ESTIMATED_LIBRARY_SIZE.
