#!/usr/bin/env bash
# Runs Rust on the r1 batchfile copies (same paths as the C# golden r1) and compares FASTA/CSV byte for byte and
# the HTML report (timestamp/version/Rustitch footer normalised) with `rustitch diff`. Usage: check_all.sh [sets...]
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT"
OUT=target/check; mkdir -p $OUT
for b in tests/golden/batch/r1/*.txt tests/golden/batch/{107,227,2771}.txt tests/golden/batch_casanovo/r1/*.txt tests/golden/batch_variants/*.txt tests/golden/batch_variants2/*.txt; do
  n=$(basename "$b" .txt); [ $# -gt 0 ] && [[ ! " $* " =~ " $n " ]] && continue
  G=tests/golden/out/$n.r1; [ -d $G ] || G=tests/golden/out/$n; [ -f $G/tm.csv ] || { echo "$n: no golden"; continue; }
  rm -rf $OUT/$n; s=$(date +%s.%N)
  ./target/release/stitch.exe run "$b" -q --out $OUT/$n 2>/dev/null; e=$(date +%s.%N)
  echo "$n ($(awk "BEGIN{printf \"%.1f\", $e-$s}")s): $(./target/release/rustitch.exe diff $OUT/$n $G | head -3 | tr '
' ' ')"
done
