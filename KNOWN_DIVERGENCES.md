<img src="logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Known divergences and C# behaviours ported as-is

Policy: the C# code is the specification. Behaviour that looks like a bug is **ported unchanged** and listed
here. Nothing was fixed. "Ported as-is" = the Rust output is identical to the C# output.

## C# behaviours that look like bugs (ported as-is)

Bugs that change results, their measured effect and the opt-in `--fix-…` options: `docs/STITCH_BUGS_AUDIT.md`.

| # | Where (C#) | Behaviour | Effect |
|---|---|---|---|
| 1 | `Alignment.cs` ctor | `seq_a[i] == scoring_matrix.GapChar` compares an `AminoAcid` with a boxed `char`: the overloaded `==(AminoAcid, object)` is always false. | The "gap char in sequence ⇒ extend penalty" rule never applies. |
| 2 | `Read.cs` `Combined` (details: `docs/BUG_COMBINED_READS.md`, opt-in fix `--fix-combined`) | `Children` is field-initialised to an empty list *before* the base constructor computes the default positional score from `Intensity` (= 0 when no children). | Merged duplicate reads (`Combined_xxx`) have an all-zero positional score (later children are averaged in with weight). Affects consensus coverage / depth of coverage. |
| 3 | `HTMLReport.CreateSegmentTable` | `templates.Sort(...)` sorts the *live* TemplateMatching template lists in place. | TemplateMatching FASTA/CSV order depends on whether an HTML report is listed before them in the batchfile. Reproduced (`run::html_report_side_effects`). |
| 4 | `Run.RunRecombine` | `db.Templates.Sort(...)` sorts the TemplateMatching segments in place (unstable). | Template order of TM reports is the sorted order. Reproduced with a verbatim port of .NET introsort. |
| 5 | `Run.RunRecombine` | Matches store `segment_group_index` (TM group index, counting decoy groups) but are added to `recombined_segment[GroupIndex]` (decoy groups skipped). | Wrong / out-of-range segment if a `Decoy` group precedes a normal group. Not triggered by the test data. |
| 6 | `Run.CreateRecombinationTemplates` | After a `*` join, `s_doc` is not extended with the joined part; `seq_doc` repeats the doc `SequenceOption.Length` (template length) times instead of `Sequence.Length`; `Zip` truncates. | Positional scores used for CDR joining decisions are misaligned in some cases. |
| 7 | `Run.CreateRecombinationTemplates` | `Overlap` is stored on the shared TemplateMatching template, overwritten by each combination. | With `N > 1` all recombined templates use the overlap of the last combination for annotation. |
| 8 | `Run.CreateRecombinationTemplates` | Recombined segment `Index` is never set (0): ids are `REC-0-<i>` for every group; a new NameFilter is shared across groups. | Second group ids get a suffix: `REC-0-1_002`. |
| 9 | Recombine decoy templates | Keep the TemplateMatching segment as parent. | Their cutoff for `AddMatch` is the TM cutoff, not the Recombine cutoff. |
| 10 | `Template.ConsensusSequenceAnnotation` (recombined) | Annotations are zipped with the consensus string from its start after `Skip(Overlap)`. | Possibly shifted CDR annotation (CSV `CDR` column of recombined templates). |
| 11 | `CSVReport` | The Peaks header columns are decided from the *recombined* matches only, also for the TemplateMatching CSV; peaks rows always get their 16 columns. | Without Recombine, TM CSV rows are longer than the header. |
| 12 | `EnforceUnique.GetSpan` | `insertions` computed but unused for the end of the span. | — |
| 13 | `Template.CombinedSequence` | Debug `Console.WriteLine` on stdout ("Too big", "WARNING: gap left…"). | Printed on stdout as well. |
| 14 | `HelperFunctionality.Combinations` | Not a combination: first element free, later ones non-decreasing; `Variations()` uses reference equality on lists. | Only affects which swap/set entries are written in the scoring matrix; reproduced. |
| 15 | `AmbiguityTreeNode.AddPath` | The "tail" compared to the path includes the node's own variant. | HTML only. |
| 16 | `FASTAReport` | Entries joined with `Environment.NewLine` (`\r\n` on Windows) but header/sequence with `\n`. | Reproduced with `\r\n` (golden made on Windows). |

## Real divergences

| # | Topic | C# | Rust |
|---|---|---|---|
| D1 | TemplateMatching parallelism | `Parallel.ForEach` over segments; each job does `matches[read].AddRange(...)` on shared lists without a lock (data race: entries can in principle be lost or reordered, run order non-deterministic). | Parallel over reads, each read aligned to all segments in job order; merged in job order. Equal to the C# result whenever the race does not corrupt a list (all golden runs, which were deterministic). Within a row only the order of `placed` could differ and it has no effect on outputs. |
| D2 | `NameFilter` | Binary search tree ordered by culture-sensitive `string.CompareTo`. | Hash map on the escaped name. Same counts unless two different strings compare equal under the culture (not the case for ASCII ids). Invalid filename chars = Windows set (golden made on Windows). |
| D3 | Unsupported inputs | Full batchfile language, all formats. | Minimal parser (step 1): unsupported keys/formats are reported as errors, never ignored. Local PEAKS patches (`LocalCutoffALC`), `{date}`/`{time}`/`{datetime}` in report paths, `Scoring`, `CutoffScore`/`Alphabet` per segment, raw data are not supported. |
| D4 | HTML report | Footer with the Stitch version. | Same page plus one footer line "Generated with Rustitch…" and version `1.5.0+rustitch-x.y.z` (`--compat`: exact Stitch footer, version `1.5.0`). Report folder also gets the images (the reference C# build had none next to its executable). |
| D5 | Error handling | Accumulated, colour-formatted error messages. | First error returned as a plain message. |
| D7 | Linux | Stitch C# on Linux (checked under WSL, .NET 8): `log10` comes from glibc, so the PEAKS intensity and the HTML support values differ from Windows in the last digit (742 lines on benchmark 107); FASTA uses `\n`; read ids keep `:` (pages `F8-3147.html` instead of `F8_3147.html`). FASTA sequences and CSV are identical to Windows. | Rustitch on Linux: FASTA/CSV byte-identical to Stitch Windows on all 14 golden sets (always `\r\n`, Windows filename rules). HTML support values follow the platform `log10`, like Stitch: equal to Stitch on Linux (141/141 template pages), last digit differs from Windows on PEAKS sets. Use Windows for byte-identical HTML. |
| D6 | Runtime | Reference built for net7.0, executed on .NET 8 (`DOTNET_ROLL_FORWARD=Major`). Number formatting and `List.Sort` were checked against .NET 8. | — |

## Verified .NET details reproduced

- `List<T>.Sort(Comparison)`: introsort port checked on 400 random cases with ties (`tests/dotnet_sort.rs`).
- `double.ToString()`: shortest round-trip, scientific for exponent ≥ 17 or ≤ −5 (`1E+17`, `1E-05`).
- `double.ToString("F2")`: exact binary value, exact midpoints rounded to even (`0.125 → 0.12`, `16.125 → 16.12`).
- `Dictionary` enumeration = insertion order (no removals) → `IndexMap`.
- `Math.Round` = banker's rounding (Relative scoring).

## Audit (2026-12-05)

Extra C# reference runs on variants of benchmark 2489 (`tests/golden/batch_variants*`), all identical:
no Recombine, Recombine N = 2, EnforceUnique False, EnforceUnique 0.8 non-localised, two PEAKS inputs with
MinimalScore, Casanovo with `FragmentationMethod`, two HTML reports in one batchfile. Fixed during the audit:
HTML counters must not be reset between several HTML reports of one run; `FragmentationMethod` is shown as the
HeckLib enum name (`None, PQD, CID, HCD, ECD, ETD, UVPD, UVPDplus, EThcD, ETciD, All`); unknown CLI options
are rejected.
