#!/usr/bin/env bash
# Route the test helpers of a GATK checkout through RgatkBridge: patch.sh GATK_CHECKOUT
set -euo pipefail
G="${1:?GATK checkout}"; HERE="$(cd "$(dirname "$0")" && pwd)"
U="$G/src/testUtils/java/org/broadinstitute/hellbender/testutils"
cp "$HERE/RgatkBridge.java" "$U/RgatkBridge.java"
perl -pi -e 's/new Main\(\)\.instanceMain\(/RgatkBridge.run(/' "$U/CommandLineProgramTester.java"
perl -pi -e 's/new Main\(\)\.instanceMain\(/org.broadinstitute.hellbender.testutils.RgatkBridge.run(/' \
  "$G/src/test/java/org/broadinstitute/hellbender/CommandLineProgramTest.java"
