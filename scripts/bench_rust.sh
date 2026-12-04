#!/usr/bin/env bash
# Times the Rust port on every golden set with 1 thread and with all threads, checks outputs vs golden r1.
# Output: tests/golden/logs/rust_times.txt  (set threads total_s tm_s rec_s identical)
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT"
BIN=./target/release/stitch.exe; [ -x "$BIN" ] || BIN=./target/release/stitch
OUT=target/bench; LOG=tests/golden/logs/rust_times.txt; : > "$LOG"
ALL=$(nproc)
for f in tests/golden/batch/*.txt tests/golden/batch_casanovo/*.txt; do n=$(basename "$f" .txt)
  for t in 1 $ALL; do
    res=$($BIN run "$f" -q --timings --threads $t --out $OUT/$n.t$t)
    tot=$(echo "$res" | awk '/^total/{print $2}'); tm=$(echo "$res" | awk '/^template_matching/{print $2}'); rc=$(echo "$res" | awk '/^recombine/{print $2}')
    ok=yes; for x in tm.fasta tm.csv rec.fasta rec.csv; do cmp -s $OUT/$n.t$t/$x tests/golden/out/$n.r1/$x || ok=NO; done
    echo "$n $t $tot $tm $rc $ok" | tee -a "$LOG"
  done
done
