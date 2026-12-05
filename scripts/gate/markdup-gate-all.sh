#!/usr/bin/env bash
# Every real-data accuracy gate of the CRAM phase, one after another (the Task 12 gate run):
#   scripts/gate/markdup-gate-all.sh [--genome CRAM REF] [--chr20-ref GRCh38.fa]
#
# Gates (scripts/gate/markdup-real.sh, output in data/gate/<dir>), in this order; a gate whose
# input or reference was not given or is missing is skipped with a note:
#   genome-to-bam / genome-to-cram          --genome CRAM REF: a whole-genome CRAM and its FASTA
#                                           (dirs data/gate/$GENOME_NAME[.to-cram], default
#                                           GENOME_NAME=genome)
#   chr20cram-to-bam / chr20cram-to-cram    data/ug_chr20.cram with --chr20-ref (GRCh38; the CRAM
#                                           comes from scripts/gate/cram-region-copy.sh)
#   chr20bam-to-bam                         data/ug_chr20.sorted.bam (Phase 1 regression)
#   chr20-10mb-to-bam                       data/ug_chr20_10mb.sorted.bam (Phase 1 regression)
# Before the two BAM regression gates an existing Phase 1 GATK timing (gatk.{time,log,summary} in
# the gate dir) is kept as gatk.phase1.*. Each gate logs to data/gate/$LOG_PREFIX-<gate>.log and a
# start/exit line (with the gate's last line, "GATE PASS: zero differences" when clean) to
# data/gate/$LOG_PREFIX-gates.log (LOG_PREFIX default gate-all). Used disk and free disk are
# sampled every 30 s to data/gate/$LOG_PREFIX-disk.log ("epoch used-KiB free-KiB gate-dir-KiB").
# The large outputs (gatk/rgatk/rgatk_spill .bam/.cram) of a passing gate are deleted; a failing
# gate keeps them. Exit 0 only if every gate that ran passed.
set -uo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
G="$ROOT/data/gate"
LOG_PREFIX="${LOG_PREFIX:-gate-all}"
GENOME_NAME="${GENOME_NAME:-genome}"
usage() { echo "usage: $0 [--genome CRAM REF] [--chr20-ref GRCh38.fa]" >&2; exit 2; }
GENOME=""; GENOME_REF=""; CHR20_REF=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --genome) [[ $# -ge 3 ]] || usage; GENOME="$2"; GENOME_REF="$3"; shift 3 ;;
    --chr20-ref) [[ $# -ge 2 ]] || usage; CHR20_REF="$2"; shift 2 ;;
    *) usage ;;
  esac
done
cd "$ROOT"
mkdir -p "$G"

( while :; do
    echo "$(date +%s) $(df -k "$ROOT" | awk 'NR==2{print $3, $4}') $(du -sk "$G" | cut -f1)" \
      >>"$G/$LOG_PREFIX-disk.log"
    sleep 30
  done ) &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT

failed=0
gate() { # label outdir input [markdup-real.sh options...]
  local label="$1" dir="$2" input="$3"; shift 3
  if [[ ! -f "$input" ]]; then
    echo "#### $label skipped: $input not found" | tee -a "$G/$LOG_PREFIX-gates.log"
    return
  fi
  echo "#### $label start $(date)" | tee -a "$G/$LOG_PREFIX-gates.log"
  scripts/gate/markdup-real.sh "$input" "$@" "$dir" >"$G/$LOG_PREFIX-$label.log" 2>&1
  local st=$?
  echo "#### $label exit $st $(date): $(tail -1 "$G/$LOG_PREFIX-$label.log")" |
    tee -a "$G/$LOG_PREFIX-gates.log"
  du -sh "$dir" >>"$G/$LOG_PREFIX-gates.log"
  if [[ $st == 0 ]]; then
    for f in gatk rgatk rgatk_spill; do rm -f "${dir:?}/$f.bam" "${dir:?}/$f.cram"; done
  else
    failed=1
  fi
}

if [[ -n "$GENOME" ]]; then
  gate genome-to-bam "$G/$GENOME_NAME" "$GENOME" -R "$GENOME_REF"
  gate genome-to-cram "$G/$GENOME_NAME.to-cram" "$GENOME" -R "$GENOME_REF" --out-format cram
else
  echo "#### genome gates skipped: no --genome" | tee -a "$G/$LOG_PREFIX-gates.log"
fi
if [[ -n "$CHR20_REF" ]]; then
  gate chr20cram-to-bam "$G/ug_chr20" data/ug_chr20.cram -R "$CHR20_REF"
  gate chr20cram-to-cram "$G/ug_chr20.to-cram" data/ug_chr20.cram -R "$CHR20_REF" \
    --out-format cram
else
  echo "#### chr20 CRAM gates skipped: no --chr20-ref" | tee -a "$G/$LOG_PREFIX-gates.log"
fi
# Phase 1 regression (BAM -> BAM) with a fresh GATK run; keep Phase 1's GATK timing beside it.
for d in ug_chr20.sorted ug_chr20_10mb.sorted; do
  for f in time log summary; do
    if [[ -f "$G/$d/gatk.$f" && ! -f "$G/$d/gatk.phase1.$f" ]]; then
      cp "$G/$d/gatk.$f" "$G/$d/gatk.phase1.$f"
    fi
  done
done
gate chr20bam-to-bam "$G/ug_chr20.sorted" data/ug_chr20.sorted.bam
gate chr20-10mb-to-bam "$G/ug_chr20_10mb.sorted" data/ug_chr20_10mb.sorted.bam
echo "#### ALL DONE $(date), failed=$failed" | tee -a "$G/$LOG_PREFIX-gates.log"
exit $failed
