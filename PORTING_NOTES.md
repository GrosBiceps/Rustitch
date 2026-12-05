<img src="logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Porting notes: Stitch (C#, .NET 7) → stitch-rs (Rust)

## Reference build (C#)

- Source: `stitch/` (Stitch 1.5.0). Built with SDK 11.0.100, target `net7.0` (EOL warning only).
- `stitch/nuget.config` points to a dead feed (`dotnetfeed.blob.core.windows.net`, HTTP 403). Restore with a
  config containing only nuget.org + hecklab: `dotnet restore --configfile <cfg>` then `dotnet build -c Release --no-restore`.
- No .NET 7 runtime installed: run with `DOTNET_ROLL_FORWARD=Major` (runs on .NET 8).
- HTML assets are looked up next to the executable: `assets/` copied into `stitch/bin/Release/net7.0/assets/`.

## Golden data

- `scripts/make_golden_batch.sh` derives `tests/golden/batch/*.txt` from `benchmark/*.txt` and
  `batchfiles/monoclonal.txt`: identical parameters, paths rewritten, report section replaced by
  HTML + FASTA/CSV (TemplateMatching and Recombine) into `tests/golden/out/<name>/`.
  (The benchmark batchfiles only had an HTML report.)
- `scripts/run_csharp_golden.sh` runs each set twice (`out/<name>.r1`, `.r2`), wall time in `logs/times.txt`.

## C# architecture (only what the port needs)

| C# file | Role | Rust module |
|---|---|---|
| `Program.cs` | CLI (`run <batchfile>`) | `main.rs` |
| `ParseBatchfiles/Tokenize.cs, KeyValue.cs, LocalParams.cs` | key/value tree (`:`, `:>`…`<:`, `->`…`<-`, `-` comments, `include!()`), keys case-insensitive | `batchfile.rs` |
| `ParseBatchfiles/Input.cs, ParseHelper.cs` | batchfile semantics, alphabets, segments, GapHead/GapTail, recombine order, PrepareInput | `batchfile.rs` |
| `RunParameters/*.cs` | parameters + defaults; `Run.Calculate` = TemplateMatching → Recombine → reports | `run.rs` |
| `Structs/ScoringMatrix.cs` | patch scoring matrix ((n+1)^patch)², sym/asym sets, swap | `scoring_matrix.rs` |
| `Structs/Alignment.cs` | DP alignment with multi-residue patches, all `AlignmentType`s | `alignment.rs` |
| `Structs/AminoAcid.cs, ReadSequence.cs` | residues (char), sequence + positional score | `read.rs` |
| `OpenReads/Read.cs` (Simple, Fasta, Peaks, Combined) | read metadata | `read.rs` |
| `OpenReads/OpenReads.cs` (Fasta, Simple, Peaks, CleanUpInput), `FileFormat.cs`, `NameFilter.cs` | input parsing, dedup to `Combined`, unique ids (`_002`) | `open_reads.rs` |
| `TemplateMatching/Segment.cs, Template.cs` | matching, AddMatch cutoff, CombinedSequence, ConsensusSequence, annotation | `template.rs` |
| `RunParameters/EnforceUnique.cs` | General and Localised uniqueness filters | `enforce_unique.rs` |
| `TemplateMatching/Ambiguity.cs` | ambiguity trees (HTML only) | `ambiguity.rs` |
| `Reporting/FASTAReport.cs, CSVReport.cs` | outputs | `report.rs` |
| `Structs/HelperFunctionality.cs` | Combinations/Permutations/Variations, FromSloppyProForma, annotations | `helper.rs` |

Not ported in step 1: HTML/JSON/FabLab reports, PhylogeneticTree (HTML only), raw data / Fragmentation
(HeckLib, `.raw` out of scope), other input formats, error-message machinery.

## Data flow of `run`

1. Parse batchfile (in file order). TemplateMatching parsing reads all template FASTA files through the shared
   `NameFilter` (so template ids are registered before read ids).
2. Recombine order → sets `GapTail=20`/`GapHead=20` on segments around `*`.
3. `PrepareInput`: read PEAKS CSV (filter `ALC >= CutoffALC`), then `CleanUpInput`: identical sequences merged
   into `Combined` reads (dictionary insertion order).
4. GapTail (then GapHead) X-padding of every template (`UpdateSequence`, positional score 0 for the X's).
5. TemplateMatching: every read × every template, `AlignmentType.ReadAlign`. Jobs = segments.
6. EnforceUnique (TM default: Localised=true), AddMatch with cutoff `CutoffScore * sqrt(min(lenA,lenB))`.
7. Recombine: per group sort templates by score (in place, **unstable** `List.Sort`), take top N, cartesian
   product, CDR joining (EndAlignment), match all reads against recombined (+ decoy) templates, EnforceUnique
   (General), AddMatch.
8. Reports (FASTA sorted by score with `List.Sort`, CSV in template/match order).

## Fidelity traps

- `List<T>.Sort(Comparison)` = .NET introsort (unstable). Ported verbatim (`dotnet_sort.rs`) so ties land in the
  same order. Used on Template lists (Recombine) and FASTA lines.
- `Dictionary` iteration = insertion order (no removals) → `IndexMap`.
- `double.ToString()` (shortest round-trip, `E+XX` outside [1e-5, 1e15)), `ToString("F2")` → custom formatters.
- Culture forced to en-GB in `Main` → '.' decimal separator.
- Parallel `matches[read].AddRange` from several segment jobs (race). Rust: per-read parallelism, results
  merged sequentially in job (segment) order.

## Rust plan

- Workspace `stitch-rs/` with one crate `stitch` (lib + bin). Deps: `rayon`, `indexmap`, `regex` (fancy-regex not
  needed for shipped templates).
- Parallelism: TemplateMatching and Recombine matching parallelised over reads (`par_iter` over reads, each read
  aligned to all templates of all segments in job order). Merge is deterministic.
- Masses (HeckLib) not needed for step 1.
