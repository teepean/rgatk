#!/usr/bin/env bash
# MarkDuplicates benchmark: scripts/gate/markdup-bench.sh INPUT.bam [INPUT.bam ...]
#
# For each input runs three configurations REPS times (default 3), interleaved per repetition:
#   gatk         GATK 4.6.2.0 via scripts/oracle/gatk (-Xmx8g)
#   rgatk        rgatk default
#   rgatk_spill  rgatk --RGATK_READ_ENDS_IN_RAM 1000000 (forces read-end spilling)
# all with the wgsextract argument list, each timed with /usr/bin/time -l. Raw outputs go to
# data/bench/<input>/<config>.<rep>.time (git-ignored); a Markdown summary table (median and
# min-max of wall, user+sys CPU and peak RSS) is printed and saved as data/bench/summary.md.
# The outputs of the last repetition are kept for the accuracy check (markdup-real.sh compares).
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
REPS="${REPS:-3}"
BENCH="${BENCH_DIR:-$ROOT/data/bench}"
(cd "$ROOT" && cargo build --release -q -p rgatk)
RGATK="$ROOT/target/release/rgatk"
mkdir -p "$BENCH"

for in_rel in "$@"; do
  IN="$(cd "$(dirname "$in_rel")" && pwd)/$(basename "$in_rel")"
  name="$(basename "$IN" .bam)"
  OUT="$BENCH/$name"
  mkdir -p "$OUT"
  [[ -f "$OUT/reads.txt" ]] || samtools view -c "$IN" >"$OUT/reads.txt"
  for rep in $(seq 1 "$REPS"); do
    for cfg in gatk rgatk rgatk_spill; do
      case $cfg in
        gatk) cmd=("$ROOT/scripts/oracle/gatk") ;;
        rgatk) cmd=("$RGATK") ;;
        rgatk_spill) cmd=("$RGATK") ;;
      esac
      args=(MarkDuplicates -I "$IN" -O "$OUT/$cfg.bam" -M "$OUT/$cfg.metrics.txt"
        --TMP_DIR "$OUT/$cfg.tmp" --VALIDATION_STRINGENCY SILENT --FLOW_MODE true
        --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true
        --FLOW_UNPAIRED_END_UNCERTAINTY 0)
      [[ $cfg == rgatk_spill ]] && args+=(--RGATK_READ_ENDS_IN_RAM 1000000)
      rm -rf "$OUT/$cfg.tmp" "$OUT/$cfg.bam"; mkdir -p "$OUT/$cfg.tmp"
      echo "== $name $cfg rep $rep"
      /usr/bin/time -l -o "$OUT/$cfg.$rep.time" "${cmd[@]}" "${args[@]}" >"$OUT/$cfg.$rep.log" 2>&1 || {
        echo "FAILED: see $OUT/$cfg.$rep.log"; exit 1; }
      stat -f %z "$OUT/$cfg.bam" >"$OUT/$cfg.size"
      rmdir "$OUT/$cfg.tmp"
    done
  done
done

python3 -I - "$BENCH" "$@" <<'PY' | tee "$BENCH/summary.md"
import os, re, statistics, sys
bench, inputs = sys.argv[1], sys.argv[2:]
def parse(p):
    t = open(p).read()
    real, user, sys_ = map(float, re.search(r"([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys", t).groups())
    rss = int(re.search(r"(\d+)\s+maximum resident set size", t).group(1)) / 1048576
    return real, user + sys_, rss
def fmt(v, d=1):
    return f"{statistics.median(v):.{d}f} ({min(v):.{d}f}–{max(v):.{d}f})"
print("| Input | Reads | Config | Wall s, median (min–max) | User+sys CPU s, median (min–max) | Peak RSS MiB, median (min–max) | Output MB |")
print("|---|---:|---|---:|---:|---:|---:|")
for i in inputs:
    name = os.path.basename(i)[:-4]
    d = os.path.join(bench, name)
    reads = int(open(os.path.join(d, "reads.txt")).read())
    for cfg in ["gatk", "rgatk", "rgatk_spill"]:
        runs = sorted(f for f in os.listdir(d) if re.fullmatch(cfg + r"\.\d+\.time", f))
        vals = [parse(os.path.join(d, f)) for f in runs]
        size = int(open(os.path.join(d, cfg + ".size")).read()) / 1e6
        label = {"gatk": "GATK 4.6.2.0", "rgatk": "rgatk", "rgatk_spill": "rgatk forced spill"}[cfg]
        print(f"| {name} | {reads:,} | {label} (n={len(vals)}) | {fmt([v[0] for v in vals])} | "
              f"{fmt([v[1] for v in vals])} | {fmt([v[2] for v in vals], 0)} | {size:.1f} |")
PY
