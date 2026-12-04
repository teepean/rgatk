#!/usr/bin/env bash
# Install the GATK 4.6.2.0 oracle into oracle/ (idempotent).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
VER=4.6.2.0
JAR="$ROOT/oracle/gatk-$VER/gatk-package-$VER-local.jar"
if ! brew --prefix openjdk@17 >/dev/null 2>&1 || [ ! -x "$(brew --prefix openjdk@17)/bin/java" ]; then
  brew install openjdk@17
fi
if [ ! -f "$JAR" ]; then
  mkdir -p "$ROOT/oracle"
  ZIP="$ROOT/oracle/gatk-$VER.zip"
  curl -sS -L --fail --retry 5 --retry-delay 5 -C - -o "$ZIP" \
    "https://github.com/broadinstitute/gatk/releases/download/$VER/gatk-$VER.zip"
  unzip -q -o "$ZIP" -d "$ROOT/oracle"
fi
[ -f "$JAR" ] || { echo "missing $JAR" >&2; exit 1; }
echo "oracle ready: $JAR"
