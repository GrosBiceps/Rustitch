#!/usr/bin/env bash
# Generates derived batchfiles (stitch-rs/tests/golden/batch/*.txt) from benchmark/*.txt and
# batchfiles/monoclonal.txt: same parameters, paths rewritten, HTML report kept and
# FASTA + CSV reports (TemplateMatching and Recombine) added. Output folder = ../out/<name>/
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="$ROOT/stitch-rs/tests/golden/batch"
mkdir -p "$OUT"
reports() {
cat <<R
Report ->
    Folder: ../out/$1/
    HTML ->
        Path: report.html
    <-
    FASTA ->
        Path: tm.fasta
        OutputType: TemplateMatching
    <-
    CSV ->
        Path: tm.csv
        OutputType: TemplateMatching
    <-
    FASTA ->
        Path: rec.fasta
        OutputType: Recombine
    <-
    CSV ->
        Path: rec.csv
        OutputType: Recombine
    <-
<-
R
}
for f in "$ROOT"/benchmark/*.txt; do
  n=$(basename "$f" .txt)
  sed -e '/^Report ->/,$d' \
      -e "s#Path     : \(.*\.csv\)#Path     : ../../../../benchmark/\1#" \
      -e 's#include!(\.\./#include!(../../../../#' "$f" > "$OUT/$n.txt"
  reports "$n" >> "$OUT/$n.txt"
done
sed -e '/^Report ->/,$d' -e 's#\.\./datasets/#../../../../datasets/#' \
    -e 's#include!(\.\./#include!(../../../../#' "$ROOT/batchfiles/monoclonal.txt" > "$OUT/monoclonal.txt"
reports monoclonal >> "$OUT/monoclonal.txt"
