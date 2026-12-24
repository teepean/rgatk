#!/usr/bin/env bash
# Run test classes or methods of a prepared checkout, with GATK/Picard or with rgatk.
#   run-tests.sh CHECKOUT LOG_DIR [-r RGATK] -- TESTNG_ARGS...
# TESTNG_ARGS: -testclass a.B,c.D or -methods a.B.m1,a.B.m2. CHECKOUT/suite.classpath must exist.
set -euo pipefail
CO="$(cd "${1:?checkout}" && pwd)"; mkdir -p "${2:?log directory}"; LOG="$(cd "$2" && pwd)"; shift 2
unset SUITE_RGATK
if [ "$1" = -r ]; then export SUITE_RGATK="$2"; shift 2; fi
[ "$1" = -- ] && shift
export SUITE_LOG="$LOG" SPARK_LOCAL_IP=127.0.0.1
JAVA="${ORACLE_JAVA_HOME:-/opt/homebrew/opt/openjdk@17}/bin/java"
OPENS=()
while IFS= read -r o; do OPENS+=(--add-opens "$o"); done < <(
  grep -oE "'java[a-z.]*/[a-zA-Z.]+=ALL-UNNAMED'|'jdk[a-z.]*/[a-zA-Z.]+=ALL-UNNAMED'" "$CO/build.gradle" | tr -d "'" | sort -u)
cd "$CO"
exec "$JAVA" ${OPENS[@]+"${OPENS[@]}"} -Dio.netty.tryReflectionSetAccessible=true \
  -Dsamjdk.use_async_io_read_samtools=false -Dsamjdk.use_async_io_write_samtools=true \
  -Dsamjdk.use_async_io_write_tribble=false -Dsamjdk.compression_level=2 -Xmx3500m \
  -cp "$(cat suite.classpath)" org.testng.TestNG -verbose 2 -excludegroups cloud,bucket,python,R \
  -usedefaultlisteners false -listener org.testng.reporters.XMLReporter -d "$LOG/report" "$@"
