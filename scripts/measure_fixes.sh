#!/usr/bin/env bash
# Runs every golden set in several modes (Stitch behaviour and each opt-in fix) into target/measure/<mode>/<set>.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT"
declare -A MODES=([stitch]="" [combined]="--fix-combined" [joindoc]="--fix-join-doc" [spanend]="--fix-span-end" [gapext]="--fix-gap-extend" [all]="--fix-all")
for mode in stitch combined joindoc spanend gapext all; do
  for b in tests/golden/batch/{1028,107,218_2,227,2489,2771,3576,3597,3634}.txt tests/golden/batch_casanovo/*.txt; do
    [ -f "$b" ] || continue; n=$(basename "$b" .txt)
    ./target/release/rustitch.exe run "$b" -q --no-asides ${MODES[$mode]} --out target/measure/$mode/$n || echo "FAIL $mode $n"
  done
  echo "done $mode"
done
