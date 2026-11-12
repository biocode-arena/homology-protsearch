#!/bin/bash
# usage: run.sh queries.faa db.faa out.tsv threads
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
BIN="$DIR/bin/protsearch"
if [ ! -x "$BIN" ]; then
  # fallback: build.sh was not run; compile into a private temp dir
  TMPB="$(mktemp -d /tmp/protsearch.XXXXXX)"
  g++ -O3 -march=x86-64-v3 -fopenmp -std=c++17 -o "$TMPB/protsearch" "$DIR/src/main.cpp"
  BIN="$TMPB/protsearch"
fi
exec "$BIN" "$1" "$2" "$3" "${4:-8}"
