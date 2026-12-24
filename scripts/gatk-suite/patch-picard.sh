#!/usr/bin/env bash
# Route Picard's test helper through PicardRgatkBridge: patch-picard.sh PICARD_CHECKOUT
set -euo pipefail
P="${1:?Picard checkout}"; HERE="$(cd "$(dirname "$0")" && pwd)"
T="$P/src/test/java/picard/cmdline"
cp "$HERE/PicardRgatkBridge.java" "$T/PicardRgatkBridge.java"
perl -pi -e 's/new PicardCommandLine\(\)\.instanceMain\(/PicardRgatkBridge.run(/' "$T/CommandLineProgramTest.java"
