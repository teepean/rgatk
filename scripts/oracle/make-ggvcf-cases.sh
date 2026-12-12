#!/usr/bin/env bash
# Regenerate the GenotypeGVCFs goldens of tests/golden/ggvcf/ with the GATK oracle
# (GenotypeGVCFs 4.6.2.0).
# Usage: scripts/oracle/make-ggvcf-cases.sh [case ...]   (default: every case)
#
# Cases: every row of tests/fixtures/ggvcf/cases.tsv (columns: case, input, ref, expect, args; see
# its header), then the plan-6 cases, derived: every ok row of tests/fixtures/hc/gvcf_cases.tsv as
# hc.<case>, input plain:tests/golden/hc/gvcf/<case>.g.vcf, ref hc/<that row's ref>, expect ok;
# then the flow GVCF cases (plan 3c-2), derived: every ok or ok+note row of
# tests/fixtures/hc/flow_cases.tsv whose args hold `-ERC GVCF` as flow.<case>, input
# plain:tests/golden/hc/flow/<case>.g.vcf (GATK's gVCF; the .normal twins included), ref
# hc/<that row's ref>, expect ok.
#
# Inputs: bgzf:<fixture> is tests/golden/ggvcf/inputs/<fixture>.g.vcf.gz + .tbi (bgzip, then
# `tabix -p vcf`, from tests/fixtures/ggvcf/<fixture>.g.vcf), built only when either file is
# missing; bgzf-noindex:<fixture> is inputs/<fixture>.noindex.g.vcf.gz (no .tbi), built only when
# missing; plain:<path> is read as is. A ref nodict:<ref> / nofai:<ref> is a copy of
# tests/fixtures/<ref> in the run's temporary directory without its .dict / .fai.
#
# Per case, GATK runs from the repository root:
#   tmp=$(mktemp -d)
#   scripts/oracle/gatk GenotypeGVCFs -R <ref> -V <input> -O "$tmp/out.vcf" --tmp-dir "$tmp/tmp" <args>
# and writes ggvcf/<case>.exit (GATK's exit code); ggvcf/<case>.vcf, GATK's output without its one
# `##GATKCommandLine=<ID=GenotypeGVCFs,` line, whenever GATK left an output file (failures
# included: a partial output is recorded); on failure ggvcf/<case>.error (the message block of
# GATK's error report, the repository path made relative and the temporary directory written
# <tmp>). An ok output must hold exactly one GenotypeGVCFs command line (none with
# --add-output-vcf-command-line false). A case whose outcome disagrees with its expect column is
# reported.
#
# Oracle logs: data/ggvcf/golden-logs/<case>.log (data/ is git-ignored). Runs one GATK JVM at a
# time (GATK_XMX, default 8g). Exits 1 when a run disagrees with its expect column.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/ggvcf
OUT=tests/golden/ggvcf
INPUTS="$OUT/inputs"
LOGS=data/ggvcf/golden-logs
mkdir -p "$INPUTS" "$LOGS" || exit 1
export GATK_XMX="${GATK_XMX:-8g}"

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

all_cases() { # every case row: case input ref expect args
  grep -v '^#' "$FIX/cases.tsv" | grep -v '^$'
  local name fixture ref input ploidy expect args
  while IFS=$'\t' read -r name fixture ref input ploidy expect args; do
    [ -z "$name" ] && continue
    case "$name" in '#'*) continue ;; esac
    [ "$expect" = ok ] || continue
    printf 'hc.%s\tplain:tests/golden/hc/gvcf/%s.g.vcf\thc/%s\tok\t-\n' "$name" "$name" "$ref"
  done <tests/fixtures/hc/gvcf_cases.tsv
  while IFS=$'\t' read -r name fixture ref input ploidy expect args; do
    [ -z "$name" ] && continue
    case "$name" in '#'*) continue ;; esac
    case "$expect" in ok | ok+note) ;; *) continue ;; esac
    case " $args " in *" -ERC GVCF "*) ;; *) continue ;; esac
    printf 'flow.%s\tplain:tests/golden/hc/flow/%s.g.vcf\thc/%s\tok\t-\n' "$name" "$name" "$ref"
  done <tests/fixtures/hc/flow_cases.tsv
}

input_for() { # input spec -> path (bgzf inputs built when missing)
  local spec="$1" fx gz
  case "$spec" in
    bgzf:*)
      fx="${spec#bgzf:}"
      gz="$INPUTS/$fx.g.vcf.gz"
      if [ ! -f "$gz" ] || [ ! -f "$gz.tbi" ]; then
        bgzip -c "$FIX/$fx.g.vcf" >"$gz" && tabix -f -p vcf "$gz" ||
          { echo "input build failed: $fx" >&2; return 1; }
      fi
      echo "$gz"
      ;;
    bgzf-noindex:*)
      fx="${spec#bgzf-noindex:}"
      gz="$INPUTS/$fx.noindex.g.vcf.gz"
      if [ ! -f "$gz" ]; then
        bgzip -c "$FIX/$fx.g.vcf" >"$gz" || { echo "input build failed: $fx" >&2; return 1; }
      fi
      echo "$gz"
      ;;
    plain:*) echo "${spec#plain:}" ;;
    *) echo "unknown input kind '$spec'" >&2; return 1 ;;
  esac
}

ref_for() { # ref spec, run directory -> reference path (nodict:/nofai: copies made in the run dir)
  local spec="$1" dir="$2" r
  case "$spec" in
    nodict:*)
      r="tests/fixtures/${spec#nodict:}"
      mkdir -p "$dir/ref" && cp "$r" "$r.fai" "$dir/ref/" || return 1
      echo "$dir/ref/$(basename "$r")"
      ;;
    nofai:*)
      r="tests/fixtures/${spec#nofai:}"
      mkdir -p "$dir/ref" && cp "$r" "${r%.*}.dict" "$dir/ref/" || return 1
      echo "$dir/ref/$(basename "$r")"
      ;;
    *) echo "tests/fixtures/$spec" ;;
  esac
}

relative() { # stdin -> stdout, the repository path made relative and the run's temporary directory <tmp>
  sed "s#file://$ROOT/##g; s#$ROOT/##g; s#file:///private$tmp#<tmp>#g; s#file://$tmp#<tmp>#g; s#/private$tmp#<tmp>#g; s#$tmp#<tmp>#g"
}

WANT=("$@")
selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}

bad=0
found=0
while IFS=$'\t' read -r name input ref expect args; do
  selected "$name" || continue
  found=1
  rm -f "${OUT:?}/${name:?}".vcf "${OUT:?}/${name:?}".exit "${OUT:?}/${name:?}".error
  in="$(input_for "$input")" || { bad=1; continue; }
  tmp="$(mktemp -d)" || exit 1
  mkdir -p "$tmp/tmp"
  rf="$(ref_for "$ref" "$tmp")" || { echo "$name: reference copy failed" >&2; bad=1; rm -rf "${tmp:?}"; continue; }
  extra=()
  # shellcheck disable=SC2206
  [ "$args" = - ] || extra=($args)
  scripts/oracle/gatk GenotypeGVCFs -R "$rf" -V "$in" -O "$tmp/out.vcf" --tmp-dir "$tmp/tmp" \
    "${extra[@]+"${extra[@]}"}" >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  echo "$rc" >"$OUT/$name.exit"
  if [ -f "$tmp/out.vcf" ]; then
    grep -v '^##GATKCommandLine=<ID=GenotypeGVCFs,' "$tmp/out.vcf" >"$OUT/$name.vcf"
  fi
  if [ "$rc" -eq 0 ]; then
    want=1
    case " $args " in *" --add-output-vcf-command-line false "*) want=0 ;; esac
    n="$(grep -c '^##GATKCommandLine=<ID=GenotypeGVCFs,' "$tmp/out.vcf" 2>/dev/null)"
    [ "${n:-0}" -eq "$want" ] ||
      { echo "$name: ${n:-0} GenotypeGVCFs command lines, expected $want" >&2; bad=1; }
  else
    # The message block of GATK's error report, repository and temporary paths made relative.
    { sed -n '/^A USER ERROR has occurred/,/^\*\*\*\*\*/p' "$LOGS/$name.log" | grep -v '^\*\*\*\*\*'; } |
      relative >"$OUT/$name.error"
    [ -s "$OUT/$name.error" ] || grep -m1 -E 'Exception|ERROR' "$LOGS/$name.log" |
      relative >"$OUT/$name.error"
  fi
  rm -rf "${tmp:?}"
  case "$expect" in
    ok) [ "$rc" -eq 0 ] || { echo "$name: expected ok, GATK exit $rc" >&2; bad=1; } ;;
    fail:*)
      [ "$rc" -ne 0 ] || { echo "$name: expected a failure, GATK exit 0" >&2; bad=1; }
      grep -qF "${expect#fail:}" "$OUT/$name.error" 2>/dev/null ||
        { echo "$name: GATK's message does not contain the expected text" >&2; bad=1; }
      ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1 ;;
  esac
  if [ -f "$OUT/$name.vcf" ]; then
    echo "$name exit=$rc records=$(grep -vc '^#' "$OUT/$name.vcf")"
  else
    echo "$name exit=$rc"
  fi
done < <(all_cases)
if [ "$found" -eq 0 ]; then
  echo "no case selected" >&2
  bad=1
fi
exit $bad
