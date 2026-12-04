#!/usr/bin/env bash
# One solo, timed C# run per golden set without the HTML report (Rust has none yet), outputs in tests/golden/timing. Appends to logs/csharp_times.txt
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; EXE="$ROOT/stitch/bin/Release/net7.0/stitch.exe"; export DOTNET_ROLL_FORWARD=Major
G="$ROOT/stitch-rs/tests/golden"; mkdir -p "$G/batch/t"; : > "$G/logs/csharp_times.txt"
for f in "$G"/batch/*.txt; do n=$(basename "$f" .txt)
  sed -e 's#\.\./\.\./\.\./\.\./#../../../../../#g' -e "s#Folder: \.\./out/$n/#Folder: ../../timing/$n/#" -e "/    HTML ->/,/    <-/d" "$f" > "$G/batch/t/$n.txt"
  s=$(date +%s.%N); "$EXE" run "$G/batch/t/$n.txt" -q > /dev/null 2>&1; rc=$?; e=$(date +%s.%N)
  echo "$n rc=$rc wall=$(awk "BEGIN{printf \"%.1f\", $e - $s}")" | tee -a "$G/logs/csharp_times.txt"
done
