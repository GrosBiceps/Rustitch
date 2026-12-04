# stitch-rs — Rust port of Stitch (C#)

Faithful, function-by-function transcription of `../stitch/` (Stitch 1.5.0). The C# code is the spec:
identical outputs first, then speed (rayon, per read), then simple code. Bugs are ported as-is and listed in
`KNOWN_DIVERGENCES.md`. Architecture and data flow: `PORTING_NOTES.md`.

## Status

- [x] Step 0: C# reference built and run twice on 9 benchmarks + monoclonal, golden outputs in `tests/golden/out/<set>.r{1,2}`.
- [x] Step 1: core done, 10/10 sets byte-identical (1 and 24 threads). Times: tests/golden/logs/{csharp_times,rust_times}.txt
- [x] Step 2 (scope reduced by user to Casanovo): mzTab input transcribed from C# (no rustyms: identical output required). 4 igpipe Casanovo sets as golden.
- [x] Step 3: HTML report, byte-identical to C# (only timestamp + version differ) on all 12 checked sets (9 benchmarks, monoclonal, 2 Casanovo; Casanovo sets pending C# golden). Check: `bash scripts/check_all.sh`.
- [x] Speed: sparse scoring matrix + per-read lookup tables (fast_match.rs), same algorithm and outputs.
- [x] Independent: data/ (alphabets, templates stitch_1.5 + imgt_patched from igpipe, examples), assets/images embedded, binaries rustitch + stitch, `rustitch diff`, `--compat`. Proposals: IMPROVEMENTS.md.

## Commands (Git Bash, from `stitch-rs/`)

```bash
cargo build --release
cargo test --release                       # unit tests + ported C# tests + .NET sort conformance
cargo test --release -- --ignored golden   # all sets vs C# golden (needs tests/golden/out)
./target/release/rustitch.exe run tests/golden/batch/1028.txt --timings [--threads N] [--out DIR] [-q] [--compat]
./target/release/rustitch.exe diff <candidate_dir> <reference_dir>
bash scripts/make_golden_batch.sh          # regenerate golden batchfiles
bash scripts/run_csharp_golden.sh          # C# reference runs (skips existing outputs)
bash scripts/check_all.sh [sets]           # Rust vs C#: FASTA/CSV byte compare + HTML (normalised timestamp/version)
```

C# reference build: `cd ../stitch && dotnet restore --configfile <nuget.config without the dead dotnetfeed source>
&& dotnet build -c Release --no-restore`; run with `DOTNET_ROLL_FORWARD=Major` (.NET 8), assets copied to
`bin/Release/net7.0/assets/`.

## Gotchas

- `G:` is a synced drive: `mv` of fresh output folders fails randomly ("Permission denied"); scripts write
  outputs directly to their final folder.
- Keep golden files byte exact: `core.autocrlf=false`, `.gitattributes` marks golden `-text`.
- The C# HTML report sorts TM template lists in place; FASTA/CSV after an HTML entry depend on it
  (`run::html_report_side_effects`).
- `tests/golden/out/` is git-ignored (large); regenerate with the scripts.

## Layout

`stitch/src`: `helper` (.NET sort/formatting, combinatorics, ProForma), `scoring_matrix`, `alignment`, `read`,
`open_reads`, `template`, `enforce_unique`, `ambiguity`, `run`, `report`, `batchfile`, `lib` (run_batchfile), `main`.
