#!/usr/bin/env bash
# Shallow-clone Picard, htsjdk and Barclay reference sources into reference/ (idempotent).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$ROOT/reference"
clone() { # name repo tag
  [ -d "$ROOT/reference/$1/.git" ] || git clone --depth 1 --branch "$3" "https://github.com/$2.git" "$ROOT/reference/$1"
}
clone picard broadinstitute/picard 3.4.0
clone htsjdk samtools/htsjdk 4.2.0
# Barclay version from GATK 4.6.2.0's build.gradle (barclayVersion = '5.0.0').
clone barclay broadinstitute/barclay 5.0.0
test -f "$ROOT/reference/picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java"
test -f "$ROOT/reference/barclay/src/main/java/org/broadinstitute/barclay/argparser/CommandLineArgumentParser.java"
echo "reference sources ready"
