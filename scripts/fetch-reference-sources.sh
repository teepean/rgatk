#!/usr/bin/env bash
# Shallow-clone Picard and htsjdk reference sources into reference/ (idempotent).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$ROOT/reference"
clone() { # name repo tag
  [ -d "$ROOT/reference/$1/.git" ] || git clone --depth 1 --branch "$3" "https://github.com/$2.git" "$ROOT/reference/$1"
}
clone picard broadinstitute/picard 3.4.0
clone htsjdk samtools/htsjdk 4.2.0
test -f "$ROOT/reference/picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java"
echo "reference sources ready"
