#!/usr/bin/env bash
# MarkDuplicates benchmark:
#   scripts/gate/markdup-bench.sh [-R ref.fa] [--out-format bam|cram] INPUT [INPUT ...]
#
# For each input runs these configurations, interleaved per repetition, all with the wgsextract
# argument list (plus -R), each timed with scripts/lib/time-l (BSD time -l output):
#   gatk         GATK 4.6.2.0 via scripts/oracle/gatk (GATK_XMX, default 16g), first GATK_REPS reps
#   rgatk_tN     rgatk --RGATK_THREADS N for each N in RGATK_THREADS_LIST (default "1 4 0";
#                with --PROGRAM_GROUP_COMMAND_LINE rgatk-bench so outputs compare byte for byte;
#                0 = rgatk's default, i.e. no --RGATK_THREADS: the available parallelism)
# REPS (default 3) repetitions; GATK_REPS (default REPS) of them include GATK. Raw outputs go to
# BENCH_DIR/<input>[.to-cram]/<config>.<rep>.time (BENCH_DIR default data/bench, git-ignored). A
# Markdown summary table (median and min-max of wall, user+sys CPU and peak RSS over every
# <config>.<n>.time present, so a GATK timing copied in from a gate run counts) is printed and
# saved as BENCH_DIR/summary.md. Each config's last output is kept. Determinism: every rgatk run's
# metrics are compared with the first rgatk run's (metricsdiff), and so is its output: BAM by MD5
# of the whole file (byte-identical for any thread count), CRAM by bamdiff --strict -R (first
# repetition only; it takes minutes on a genome).
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
export GATK_XMX="${GATK_XMX:-16g}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
REPS="${REPS:-3}"
GATK_REPS="${GATK_REPS:-$REPS}"
THREADS_LIST="${RGATK_THREADS_LIST:-1 4 0}"
BENCH="${BENCH_DIR:-$ROOT/data/bench}"
usage() { echo "usage: $0 [-R ref.fa] [--out-format bam|cram] INPUT [INPUT ...]" >&2; exit 2; }
REF=""; FMT=bam; INPUTS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -R) [[ $# -ge 2 ]] || usage; REF="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; shift 2 ;;
    --out-format) [[ $# -ge 2 && ( "$2" == bam || "$2" == cram ) ]] || usage; FMT="$2"; shift 2 ;;
    -*) usage ;;
    *) INPUTS+=("$1"); shift ;;
  esac
done
[[ ${#INPUTS[@]} -ge 1 ]] || usage
REF_ARGS=(); [[ -n "$REF" ]] && REF_ARGS=(-R "$REF")
(cd "$ROOT" && cargo build --release -q -p rgatk -p rgatk-compare)
RGATK="$ROOT/target/release/rgatk"
BAMDIFF="$ROOT/target/release/bamdiff"
METRICSDIFF="$ROOT/target/release/metricsdiff"
mkdir -p "$BENCH"
CONFIGS=(gatk); for t in $THREADS_LIST; do CONFIGS+=("rgatk_t$t"); done

md5q() { if command -v md5 >/dev/null 2>&1; then md5 -q "$1"; else md5sum "$1" | cut -d" " -f1; fi; }
dirname_of() { # input -> bench dir name
  local b; b="$(basename "$1")"; b="${b%.bam}"; b="${b%.cram}"
  echo "$b$([[ $FMT == cram ]] && echo .to-cram || true)"
}

for in_rel in "${INPUTS[@]}"; do
  IN="$(cd "$(dirname "$in_rel")" && pwd)/$(basename "$in_rel")"
  name="$(dirname_of "$IN")"
  OUT="$BENCH/$name"
  mkdir -p "$OUT"
  [[ -s "$OUT/reads.txt" ]] ||
    samtools view -@4 -c ${REF:+-T "$REF"} "$IN" >"$OUT/reads.txt"
  first=""
  for rep in $(seq 1 "$REPS"); do
    for cfg in "${CONFIGS[@]}"; do
      extra=()
      case $cfg in
        gatk) [[ $rep -le $GATK_REPS ]] || continue; cmd=("$ROOT/scripts/oracle/gatk") ;;
        # A fixed @PG CL (it would hold the output path and thread count) makes BAM outputs
        # comparable byte for byte across configurations.
        rgatk_t0) cmd=("$RGATK"); extra=(--PROGRAM_GROUP_COMMAND_LINE rgatk-bench) ;;
        rgatk_t*) cmd=("$RGATK"); extra=(--PROGRAM_GROUP_COMMAND_LINE rgatk-bench --RGATK_THREADS "${cfg#rgatk_t}") ;;
      esac
      args=(MarkDuplicates -I "$IN" -O "$OUT/$cfg.$FMT" -M "$OUT/$cfg.metrics.txt"
        --TMP_DIR "$OUT/$cfg.tmp" --VALIDATION_STRINGENCY SILENT --FLOW_MODE true
        --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true
        --FLOW_UNPAIRED_END_UNCERTAINTY 0 ${REF_ARGS[@]+"${REF_ARGS[@]}"} ${extra[@]+"${extra[@]}"})
      rm -rf "${OUT:?}/${cfg:?}.tmp"; rm -f "$OUT/$cfg.$FMT"; mkdir -p "$OUT/$cfg.tmp"
      echo "== $name $cfg rep $rep"
      "$ROOT/scripts/lib/time-l" -o "$OUT/$cfg.$rep.time" "${cmd[@]}" "${args[@]}" >"$OUT/$cfg.$rep.log" 2>&1 || {
        echo "FAILED: see $OUT/$cfg.$rep.log"; exit 1; }
      wc -c <"$OUT/$cfg.$FMT" | tr -d " " >"$OUT/$cfg.size"
      rmdir "$OUT/$cfg.tmp"
      if [[ $cfg == rgatk_t* ]]; then # determinism against the first rgatk run of this input
        if [[ -z "$first" ]]; then
          first="$cfg.$rep"
          cp "$OUT/$cfg.metrics.txt" "$OUT/first.metrics.txt"
          if [[ $FMT == bam ]]; then md5q "$OUT/$cfg.$FMT" >"$OUT/first.md5"
          else cp "$OUT/$cfg.$FMT" "$OUT/first.$FMT"; fi
        else
          verdict=same
          "$METRICSDIFF" "$OUT/first.metrics.txt" "$OUT/$cfg.metrics.txt" >/dev/null || verdict=DIFFERENT
          if [[ $FMT == bam ]]; then
            [[ "$(md5q "$OUT/$cfg.$FMT")" == "$(cat "$OUT/first.md5")" ]] || verdict=DIFFERENT
          elif [[ $rep == 1 ]]; then # a record-level CRAM diff takes minutes: first repetition only
            "$BAMDIFF" --strict ${REF_ARGS[@]+"${REF_ARGS[@]}"} "$OUT/first.$FMT" "$OUT/$cfg.$FMT" >/dev/null ||
              verdict=DIFFERENT
          elif [[ $verdict == same ]]; then
            verdict="same metrics (CRAM records compared in repetition 1 only)"
          fi
          echo "$cfg.$rep vs $first: $verdict" | tee -a "$OUT/determinism.txt"
        fi
      fi
    done
  done
  rm -f "$OUT/first.$FMT"
done

python3 -I - "$BENCH" "$FMT" "${INPUTS[@]}" <<'PY' | tee "$BENCH/summary.md"
import os, re, statistics, sys
bench, fmt, inputs = sys.argv[1], sys.argv[2], sys.argv[3:]
def parse(p):
    t = open(p).read()
    real, user, sys_ = map(float, re.search(r"([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys", t).groups())
    rss = int(re.search(r"(\d+)\s+maximum resident set size", t).group(1)) / 1048576
    return real, user + sys_, rss
def fmtv(v, d=1):
    return f"{statistics.median(v):.{d}f} ({min(v):.{d}f}–{max(v):.{d}f})"
print("| Input | Reads | Config | Wall s, median (min–max) | User+sys CPU s, median (min–max) | Peak RSS MiB, median (min–max) | Output MB |")
print("|---|---:|---|---:|---:|---:|---:|")
for i in inputs:
    b = os.path.basename(i)
    for ext in (".bam", ".cram"):
        if b.endswith(ext): b = b[: -len(ext)]
    name = b + (".to-cram" if fmt == "cram" else "")
    d = os.path.join(bench, name)
    reads = int(open(os.path.join(d, "reads.txt")).read())
    cfgs = sorted({m.group(1) for f in os.listdir(d) if (m := re.fullmatch(r"(gatk|rgatk_t\d+)\.\d+\.time", f))},
                  key=lambda c: (c != "gatk", int(c[7:]) if c != "gatk" and c[7:] != "0" else 10**9))
    for cfg in cfgs:
        runs = sorted(f for f in os.listdir(d) if re.fullmatch(re.escape(cfg) + r"\.\d+\.time", f))
        vals = [parse(os.path.join(d, f)) for f in runs]
        sp = os.path.join(d, cfg + ".size")
        size = f"{int(open(sp).read()) / 1e6:.1f}" if os.path.exists(sp) else "–"
        t = cfg[7:]
        label = "GATK 4.6.2.0" if cfg == "gatk" else ("rgatk default threads" if t == "0" else f"rgatk --RGATK_THREADS {t}")
        print(f"| {name} | {reads:,} | {label} (n={len(vals)}) | {fmtv([v[0] for v in vals])} | "
              f"{fmtv([v[1] for v in vals])} | {fmtv([v[2] for v in vals], 0)} | {size} |")
PY
