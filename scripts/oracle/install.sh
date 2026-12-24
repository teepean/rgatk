#!/usr/bin/env bash
# Install the GATK 4.7.0.0 oracle (GATK_VERSION: another one) into oracle/ (idempotent), with the JDK 17 it runs on: Homebrew's
# openjdk@17 on macOS, otherwise Eclipse Temurin 17 unpacked into oracle/jdk-17 (no root needed).
# With ORACLE_JAVA_HOME set, that JDK is used and nothing is installed for Java.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
VER="${GATK_VERSION:-4.7.0.0}"
JAR="$ROOT/oracle/gatk-$VER/gatk-package-$VER-local.jar"
if [ -n "${ORACLE_JAVA_HOME:-}" ]; then
  :
elif [ "$(uname -s)" = Darwin ]; then
  if ! brew --prefix openjdk@17 >/dev/null 2>&1 || [ ! -x "$(brew --prefix openjdk@17)/bin/java" ]; then
    brew install openjdk@17
  fi
elif [ ! -x "$ROOT/oracle/jdk-17/bin/java" ]; then
  case "$(uname -m)" in
    x86_64 | amd64) arch=x64 ;;
    aarch64 | arm64) arch=aarch64 ;;
    *) echo "no Temurin 17 build known for $(uname -m); set ORACLE_JAVA_HOME" >&2; exit 1 ;;
  esac
  os=linux; [ -f /etc/alpine-release ] && os=alpine-linux
  mkdir -p "$ROOT/oracle"
  TGZ="$ROOT/oracle/temurin-17.tar.gz"
  curl -sS -L --fail --retry 5 --retry-delay 5 -o "$TGZ" \
    "https://api.adoptium.net/v3/binary/latest/17/ga/$os/$arch/jdk/hotspot/normal/eclipse"
  rm -rf "$ROOT/oracle/jdk-17.tmp" && mkdir "$ROOT/oracle/jdk-17.tmp"
  tar -xzf "$TGZ" -C "$ROOT/oracle/jdk-17.tmp" --strip-components 1
  mv "$ROOT/oracle/jdk-17.tmp" "$ROOT/oracle/jdk-17"
  rm -f "$TGZ"
fi
JAVA_HOME_17="$("$ROOT/scripts/oracle/java-home")"
"$JAVA_HOME_17/bin/java" -version 2>&1 | head -n 1
if [ ! -f "$JAR" ]; then
  mkdir -p "$ROOT/oracle"
  ZIP="$ROOT/oracle/gatk-$VER.zip"
  curl -sS -L --fail --retry 5 --retry-delay 5 -C - -o "$ZIP" \
    "https://github.com/broadinstitute/gatk/releases/download/$VER/gatk-$VER.zip"
  unzip -q -o "$ZIP" -d "$ROOT/oracle"
fi
[ -f "$JAR" ] || { echo "missing $JAR" >&2; exit 1; }
echo "oracle ready: $JAR"
