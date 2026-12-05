//! Opt-in fixes of C# Stitch bugs (see KNOWN_DIVERGENCES.md). All off by default: the default output stays
//! identical to Stitch 1.5.

use std::sync::atomic::AtomicBool;

/// `--fix-combined`: merged duplicate reads get the mean positional score of their reads instead of zeros (#2).
pub static COMBINED: AtomicBool = AtomicBool::new(false);
