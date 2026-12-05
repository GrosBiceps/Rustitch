//! Opt-in fixes of C# Stitch bugs (see KNOWN_DIVERGENCES.md and docs/). All off by default: the default output
//! stays identical to Stitch 1.5.

use std::sync::atomic::{AtomicBool, Ordering};

/// `--fix-combined`: merged duplicate reads get the mean positional score of their reads instead of zeros.
pub static COMBINED: AtomicBool = AtomicBool::new(false);
/// `--fix-join-doc`: CDR joining uses the coverage of the right residues (C#: shifted by the removed X's and
/// repeated per template position instead of per residue).
pub static JOIN_DOC: AtomicBool = AtomicBool::new(false);
/// `--fix-span-end`: EnforceUnique (localised) read span also corrects its end for deleted template X's.
pub static SPAN_END: AtomicBool = AtomicBool::new(false);
/// `--fix-gap-extend`: aligning against an existing gap ('.') uses the gap extend penalty, as the C# intended.
pub static GAP_EXTEND: AtomicBool = AtomicBool::new(false);
/// `--fix-combined-area`: merged reads carry the sum of the areas of their reads (C#: 0, hidden by `new`).
pub static COMBINED_AREA: AtomicBool = AtomicBool::new(false);

/// `--fix-casanovo-scores`: read the per residue scores of Casanovo >= 5 (`opt_global_aa_scores`).
pub static CASANOVO_SCORES: AtomicBool = AtomicBool::new(false);

/// Parses a `--fix-...` option; returns false for an unknown one.
pub fn enable(option: &str) -> bool {
    let flag = match option {
        "--fix-combined" => &COMBINED,
        "--fix-join-doc" => &JOIN_DOC,
        "--fix-span-end" => &SPAN_END,
        "--fix-gap-extend" => &GAP_EXTEND,
        "--fix-combined-area" => &COMBINED_AREA,
        "--fix-casanovo-scores" => &CASANOVO_SCORES,
        "--fix-all" => {
            for f in [
                &COMBINED,
                &JOIN_DOC,
                &SPAN_END,
                &GAP_EXTEND,
                &COMBINED_AREA,
                &CASANOVO_SCORES,
            ] {
                f.store(true, Ordering::SeqCst);
            }
            return true;
        }
        _ => return false,
    };
    flag.store(true, Ordering::SeqCst);
    true
}
