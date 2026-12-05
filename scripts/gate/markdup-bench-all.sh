#!/usr/bin/env bash
# Every benchmark of the CRAM phase, one after another (the Task 12 benchmark run):
#   scripts/gate/markdup-bench-all.sh [--genome CRAM REF]
#
# Runs scripts/gate/markdup-bench.sh (REPS=3, rgatk at --RGATK_THREADS 1, 4 and the default) on:
#   --genome CRAM REF   a whole-genome CRAM to BAM and to CRAM, without GATK runs (GATK_REPS=0):
#                       GATK's timing is its gate run, copied in from
#                       data/gate/$GENOME_NAME[.to-cram]/gatk.{time,log} (run
#                       scripts/gate/markdup-gate-all.sh --genome first; GENOME_NAME default genome)
#   data/ug_chr20.sorted.bam and data/ug_chr20_10mb.sorted.bam, with 3 GATK runs each
# (an input that is missing is skipped with a note). Results go to data/bench/<input>[.to-cram]/
# (markdup-bench.sh); an existing data/bench/<input> of these two BAM inputs from before (Phase 1)
# is first moved to data/bench/phase1.<input>, unless that already exists, so old timings are not
# mixed in. Logs: data/gate/$LOG_PREFIX-<bench>.log and a start/exit line per bench in
# data/gate/$LOG_PREFIX.log (LOG_PREFIX default bench-all); disk sampled every 30 s to
# data/gate/$LOG_PREFIX-disk.log. The large outputs of each configuration are deleted after its
# bench. Exit 0 only if every bench that ran exited 0.
set -uo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
G="$ROOT/data/gate"
B="$ROOT/data/bench"
LOG_PREFIX="${LOG_PREFIX:-bench-all}"
GENOME_NAME="${GENOME_NAME:-genome}"
usage() { echo "usage: $0 [--genome CRAM REF]" >&2; exit 2; }
GENOME=""; GENOME_REF=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --genome) [[ $# -ge 3 ]] || usage; GENOME="$2"; GENOME_REF="$3"; shift 3 ;;
    *) usage ;;
  esac
done
cd "$ROOT"
mkdir -p "$G" "$B"

( while :; do
    echo "$(date +%s) $(df -k "$ROOT" | awk 'NR==2{print $3, $4}') $(du -sk "$G" "$B" | awk '{s+=$1} END{print s}')" \
      >>"$G/$LOG_PREFIX-disk.log"
    sleep 30
  done ) &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT

for d in ug_chr20.sorted ug_chr20_10mb.sorted; do
  if [[ -d "$B/$d" && ! -d "$B/phase1.$d" ]]; then mv "$B/$d" "$B/phase1.$d"; fi
done

failed=0
bench() { # label env-assignments... markdup-bench.sh args...
  local label="$1"; shift
  echo "#### bench $label start $(date)" | tee -a "$G/$LOG_PREFIX.log"
  env "$@" >"$G/$LOG_PREFIX-$label.log" 2>&1
  local st=$?
  echo "#### bench $label exit $st $(date)" | tee -a "$G/$LOG_PREFIX.log"
  [[ $st == 0 ]] || failed=1
}

if [[ -n "$GENOME" ]]; then
  base="$(basename "$GENOME")"; base="${base%.cram}"
  for fmt in bam cram; do
    gdir="$G/$GENOME_NAME"; bdir="$B/$base"
    if [[ $fmt == cram ]]; then gdir="$gdir.to-cram"; bdir="$bdir.to-cram"; fi
    if [[ ! -f "$gdir/gatk.time" ]]; then
      echo "#### bench genome-$fmt skipped: no GATK gate timing $gdir/gatk.time" |
        tee -a "$G/$LOG_PREFIX.log"
      continue
    fi
    mkdir -p "$bdir"
    cp "$gdir/gatk.time" "$bdir/gatk.1.time"
    cp "$gdir/gatk.log" "$bdir/gatk.1.log"
    bench "genome-$fmt" REPS=3 GATK_REPS=0 scripts/gate/markdup-bench.sh -R "$GENOME_REF" \
      --out-format "$fmt" "$GENOME"
    for c in rgatk_t1 rgatk_t4 rgatk_t0; do rm -f "${bdir:?}/$c.$fmt"; done
  done
else
  echo "#### genome benches skipped: no --genome" | tee -a "$G/$LOG_PREFIX.log"
fi
for pair in chr20-bam:ug_chr20.sorted 10mb-bam:ug_chr20_10mb.sorted; do
  label="${pair%%:*}"; name="${pair#*:}"
  if [[ ! -f "data/$name.bam" ]]; then
    echo "#### bench $label skipped: data/$name.bam not found" | tee -a "$G/$LOG_PREFIX.log"
    continue
  fi
  bench "$label" REPS=3 GATK_REPS=3 scripts/gate/markdup-bench.sh "data/$name.bam"
  for c in gatk rgatk_t1 rgatk_t4 rgatk_t0; do rm -f "${B:?}/${name:?}/$c.bam"; done
done
echo "#### bench ALL DONE $(date), failed=$failed" | tee -a "$G/$LOG_PREFIX.log"
exit $failed
