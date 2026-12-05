<p align="center">
  <img alt="Rustitch: antibody assembly from de novo peptides, in Rust" src="logo/rustitch_banner.svg#gh-light-mode-only" width="760">
  <img alt="Rustitch: antibody assembly from de novo peptides, in Rust" src="logo/rustitch_banner_dark.svg#gh-dark-mode-only" width="760">
</p>

<p align="center">
  <img alt="Output identical to Stitch 1.5" src="https://img.shields.io/badge/output-identical%20to%20Stitch%201.5-25A08A">
  <img alt="14 to 67 times faster" src="https://img.shields.io/badge/speed-14%E2%80%9367%C3%97%20faster-E8471F">
  <img alt="Windows and Linux" src="https://img.shields.io/badge/platform-Windows%20%7C%20Linux-5E80BC">
  <img alt="Written in Rust" src="https://img.shields.io/badge/written%20in-Rust-E8471F?logo=rust&logoColor=white">
  <img alt="License MIT" src="https://img.shields.io/badge/license-MIT-23272E">
</p>

# Rustitch

Rust port of [Stitch](https://github.com/snijderlab/stitch) 1.5 (Snijderlab, MIT): template-based assembly of
de novo peptides (PEAKS, Casanovo) on IMGT germline templates to reconstruct antibody sequences.

Rustitch is a function-by-function transcription of the C# code. Its outputs (FASTA, CSV and the interactive HTML
report) are byte-identical to Stitch 1.5 on every dataset tested, while running 15 to 60 times faster.

| | Stitch 1.5 (C#) | Rustitch (24 threads) |
|---|---|---|
| Benchmark set 2489, full run with HTML | ≈ 1.5–2.5 min | ≈ 5 s |
| Casanovo input, 4 samples | ≈ 16 min | ≈ 15 s |

## Use

```bash
cargo build --release
./target/release/rustitch run data/examples/monoclonal.txt          # Herceptin example, results in data/examples/results/
./target/release/rustitch run my_batchfile.txt --threads 8 --out results/
./target/release/rustitch diff results/ stitch_results/              # compare with a Stitch C# output folder
./target/release/rustitch --help
```

A `stitch` binary with the same interface is also built, as a drop-in replacement for `stitch.exe run <batchfile>`
in existing pipelines (e.g. igpipe). The binary is self contained: the HTML assets (scripts, styles, fonts, images)
are embedded.

## Data in this repository

- `data/alphabets/` — the Stitch alphabets (`mass_alphabet.txt` is the default one).
- `data/templates/stitch_1.5/` — the templates shipped with Stitch 1.5 (use these to compare with Stitch C#).
- `data/templates/imgt_patched/` — updated templates (IMGT release 202649-1, full annotated sequences, 35 added
  genes, a human/mouse chimeric set), see `PATCH_MANIFEST.json`. Recommended for new runs.
- `data/examples/` — example batchfiles (PEAKS monoclonal, Casanovo template) and the Herceptin PEAKS export.

IMGT data: © IMGT, the international ImMunoGeneTics information system, used under its terms of use (academic use,
cite IMGT).

## Batchfiles supported

Same syntax as Stitch. Supported: `Input` with `Peaks` (format X+) and `Casanovo` (mzTab), `TemplateMatching`
(alphabet, segments, EnforceUnique, AmbiguityThreshold…), `Recombine`, `Report` with `HTML`, `FASTA`, `CSV`
(`{name}`, `{date}`, `{time}`, `{datetime}` in paths), `include!`, `MaxCores`. Raw data features
(`RawDataDirectory`, `XleDisambiguation`) and the other input formats are not available; unsupported keys stop
the run with an explicit error rather than being ignored.

## Fixes for Stitch bugs (opt-in)

By default Rustitch reproduces Stitch 1.5 exactly, bugs included. Opt-in fixes are available; on the Stitch
benchmarks they lower the residue errors from 118 to 108–110 out of 1 880 (identity 93.7 % → 94.2 %), improve
5–6 of 16 chains and degrade none. The gain is consistent but small and is not guaranteed for a given run.
Recommended set for the best reconstruction:

```bash
rustitch run my_batchfile.txt --fix-combined --fix-combined-area --fix-join-doc --fix-gap-extend
```

Details, measurements and limits: [`docs/STITCH_BUGS_AUDIT.md`](docs/STITCH_BUGS_AUDIT.md).

## Faithfulness

Behaviour of the C# code that looks like a bug is reproduced on purpose and documented in
[`KNOWN_DIVERGENCES.md`](KNOWN_DIVERGENCES.md); [`PORTING_NOTES.md`](PORTING_NOTES.md) and
[`HTML_PORT_NOTES.md`](HTML_PORT_NOTES.md) describe the port; [`docs/STITCH_BUGS_AUDIT.md`](docs/STITCH_BUGS_AUDIT.md) measures the Stitch bugs that change results and the opt-in `--fix-…` options; [`IMPROVEMENTS.md`](IMPROVEMENTS.md) lists what was
improved and what could be next; [`docs/PUBLICATION_ROADMAP.md`](docs/PUBLICATION_ROADMAP.md) lists what is still missing
before a publication. The HTML report adds one footer line saying it was generated with Rustitch
(`--compat` removes it); `rustitch diff` ignores that line, the timestamp and the version.

## License

MIT, like Stitch. Stitch © Snijderlab; Rust port © its contributors.
