//! Progress messages on stderr (disabled with `--quiet`). Never changes any output file.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

pub static QUIET: AtomicBool = AtomicBool::new(false);

pub fn step(msg: &str) {
    if !QUIET.load(Ordering::Relaxed) {
        eprintln!("{}", msg);
    }
}

/// Counts finished items and prints the percentage in steps of 5 %.
pub struct Counter {
    label: &'static str,
    total: usize,
    done: AtomicUsize,
}

impl Counter {
    pub fn new(label: &'static str, total: usize) -> Counter {
        Counter {
            label,
            total,
            done: AtomicUsize::new(0),
        }
    }

    pub fn tick(&self) {
        let d = self.done.fetch_add(1, Ordering::Relaxed) + 1;
        if QUIET.load(Ordering::Relaxed) || self.total == 0 {
            return;
        }
        if d * 20 / self.total != (d - 1) * 20 / self.total {
            eprint!("\r  {}: {:>3}%", self.label, d * 100 / self.total);
            if d == self.total {
                eprintln!();
            }
        }
    }
}
