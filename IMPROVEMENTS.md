<img src="logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Rustitch: improvements done and proposed

Rule: by default the exports (FASTA, CSV, HTML) stay identical to Stitch 1.5 so that every run can be checked
against the C# version (`rustitch diff`). Anything that changes results must be opt-in.

## Done (exports unchanged)

| Improvement | Detail |
|---|---|
| Speed | Per-read parallelism (rayon) instead of per-segment; sparse scoring matrix (the C# allocates a 387 MB dense matrix); per-read score lookup tables; reused DP buffers. TemplateMatching ≈ 2.3× faster than a direct transcription, whole runs 15–60× faster than C#. |
| Determinism | The C# appends matches from several threads to shared lists without a lock; Rustitch merges in a fixed order. |
| Self-contained binary | HTML assets (scripts, CSS, fonts, images) embedded; the C# looked for them next to its executable and silently produced reports without images when missing. |
| Bundled data | Alphabets, Stitch 1.5 templates, updated IMGT templates (igpipe), runnable examples. |
| Diagnostics | `rustitch diff <candidate> <reference>` compares two output folders (byte for byte, HTML without timestamp/version/footer); `--compat` gives the exact Stitch footer; `--timings` per step. |
| Drop-in | A `stitch` binary with the same `run <batchfile>` interface. |
| Report paths | `{date}`, `{time}`, `{datetime}`, `{name}` as in Stitch. |
| Errors | Unsupported batchfile keys fail with an explicit message instead of being silently ignored. |
| Progress | Steps and percentage on stderr (`-q` to silence). |
| `--no-asides` | Opt-in: HTML main page only, without the thousands of detail pages (big datasets). |

## Proposed (opt-in, would change results — need a decision)

1. **`--fix-known-bugs`** for the C# bugs listed in `KNOWN_DIVERGENCES.md`, most relevant first:
   - merged duplicate reads (`Combined`) get an all-zero positional score, so they weigh nothing in the
     consensus and depth of coverage (#2). **Done as `--fix-combined`**, measured in `docs/BUG_COMBINED_READS.md`
     (+0.7 to +3.5 % identity on 5 of 16 benchmark chains, never worse);
   - the "gap char in the sequence" extend-penalty rule never applies (#1);
   - `REC-0-1_002` identifiers and the decoy group index mismatch when a Decoy group is not last (#5, #8);
   - CDR joining uses misaligned positional scores (#6) and the last overlap for all combinations with N > 1 (#7).
   Each fix would be a separate flag so its effect can be measured with `rustitch diff`.
2. **JSON summary**: best templates per segment, scores, CDR sequences, for pipelines such as igpipe instead of
   parsing CSV/FASTA. (The C# `JSON` report serialises the whole object graph by reflection and its AminoAcid
   converters write a value without a property name, which throws in `Utf8JsonWriter`: it is not ported.)
3. **Raw data / I-L disambiguation**: Casanovo/PEAKS spectra from MGF/mzML (via `mzdata`/`rustyms`) to support
   `RawDataDirectory` and `XleDisambiguation`. Requires porting the HeckLib based fragment annotation and checking
   it against Stitch on real data.
4. **Further speed**: a bit-parallel or SIMD DP over several templates at once; memory streaming for very large
   inputs. Only worthwhile on bigger datasets (current runs are 2–25 s).
