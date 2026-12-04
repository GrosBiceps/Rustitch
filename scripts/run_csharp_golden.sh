#!/usr/bin/env bash
# Runs C# Stitch twice on every golden batchfile, writing directly to tests/golden/out/<name>.r{1,2}
# (per-run copies of the batchfile in tests/golden/batch/r{1,2}/, no mv: G: is a synced drive).
# Existing outputs are skipped. Wall times appended to tests/golden/logs/times.txt.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
EXE="$ROOT/stitch/bin/Release/net7.0/stitch.exe"
export DOTNET_ROLL_FORWARD=Major
G="$ROOT/stitch-rs/tests/golden"; mkdir -p "$G/logs" "$G/out"
for f in "$G"/batch/*.txt "$G"/batch_casanovo/*.txt; do n=$(basename "$f" .txt); B=$(dirname "$f")
  for r in 1 2; do
    [ -f "$G/out/$n.r$r/rec.csv" ] && continue
    mkdir -p "$B/r$r"
    sed -e 's#\.\./\.\./\.\./\.\./#../../../../../#g' -e "s#Folder: \.\./out/$n/#Folder: ../../out/$n.r$r/#" "$f" > "$B/r$r/$n.txt"
    s=$(date +%s.%N); "$EXE" run "$B/r$r/$n.txt" > "$G/logs/$n.r$r.log" 2>&1; rc=$?; e=$(date +%s.%N)
    echo "$n r$r rc=$rc wall=$(awk "BEGIN{printf \"%.1f\", $e - $s}")s" | tee -a "$G/logs/times.txt"
  done
done
