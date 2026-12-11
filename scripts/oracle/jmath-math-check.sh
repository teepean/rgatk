#!/usr/bin/env bash
# Check that java.lang.Math equals StrictMath on this JVM for the functions rgatk_java::jmath
# implements from fdlibm (log, log10, exp, log1p, expm1, pow). GATK calls Math.*, jmath computes
# the StrictMath algorithms, and tests/jmath.rs pins Math == StrictMath only on the Mac oracle
# JVM. Run this on any other JVM whose GATK output is to be truth (Linux: with
#   GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic').
# Usage: scripts/oracle/jmath-math-check.sh
#
# Runs scripts/oracle/java-fixtures-hc.jsh in its Math-digest mode (-R-Djmath.mathdigests=<file>,
# no fixture is written), with every GATK_JAVA_OPTS word passed to the JVM as -R<word>, and
# compares the digests with the committed crates/rgatk-java/tests/data/hc/jmath_math_digests.tsv
# (each of which equals its StrictMath twin). Prints JMATH MATH == STRICTMATH, or JMATH FAIL and
# exits 1.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
JH="$("$ROOT/scripts/oracle/java-home")"
JAR="$ROOT/oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar"
WANT="$ROOT/crates/rgatk-java/tests/data/hc/jmath_math_digests.tsv"

TMP="$(mktemp -d)"
trap 'rm -f "${TMP:?}/m.tsv"; rmdir "${TMP:?}" 2>/dev/null || true' EXIT

ROPTS=()
read -r -a WORDS <<< "${GATK_JAVA_OPTS:-}"
for w in "${WORDS[@]+"${WORDS[@]}"}"; do ROPTS+=("-R$w"); done

cd "$ROOT"
"$JH/bin/jshell" -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
  -R--add-opens=java.base/java.util=ALL-UNNAMED "${ROPTS[@]+"${ROPTS[@]}"}" \
  "-R-Djmath.mathdigests=$TMP/m.tsv" --class-path "$JAR" scripts/oracle/java-fixtures-hc.jsh

if [ -f "$TMP/m.tsv" ] && cmp "$TMP/m.tsv" "$WANT"; then
  echo "JMATH MATH == STRICTMATH"
else
  echo "JMATH FAIL"
  exit 1
fi
