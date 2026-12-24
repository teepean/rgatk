#!/usr/bin/env bash
# tests/golden/hc/inputs/slices.cram{,.bai,.crai}: the reads of jukebox.bam without tags or PG
# lines, as a CRAM of many small containers (300 reads a slice, 2 slices a container). The .bai is
# htsjdk's (CRAMBAIIndexer, the index GATK writes beside a CRAM), the .crai samtools'.
# Usage: scripts/oracle/make-hc-cram-bai-fixture.sh   (needs samtools and the GATK oracle)
set -euo pipefail
cd "$(dirname "$0")/../.."
I=tests/golden/hc/inputs
R=tests/fixtures/hc/flow/ref_jukebox.fa
T="$(mktemp -d)"
samtools view -h --no-PG --keep-tag RG "$I/jukebox.bam" | grep -v '^@PG' |
  samtools view -C --no-PG -T "$R" --output-fmt-option version=3.0 \
    --output-fmt-option seqs_per_slice=300 --output-fmt-option slices_per_container=2 \
    -o "$T/x.cram" -
# samtools writes the reference's absolute path (UR) into the header: drop it.
samtools view -H --no-PG "$T/x.cram" | sed 's/	UR:[^	]*//' >"$T/h.sam"
samtools reheader -P "$T/h.sam" "$T/x.cram" >"$I/slices.cram"
samtools index -o "$I/slices.cram.crai" "$I/slices.cram"
JAVA_HOME="$(scripts/oracle/java-home)"
"$JAVA_HOME/bin/jshell" --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar - <<'JSH'
htsjdk.samtools.CRAMBAIIndexer.createIndex(
    new htsjdk.samtools.seekablestream.SeekableFileStream(new java.io.File("tests/golden/hc/inputs/slices.cram")),
    new java.io.File("tests/golden/hc/inputs/slices.cram.bai"), null, htsjdk.samtools.ValidationStringency.SILENT);
JSH
