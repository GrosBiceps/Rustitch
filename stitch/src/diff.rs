//! `rustitch diff`: diagnostic comparison of two output folders (e.g. Rustitch vs Stitch C#).
//! FASTA/CSV/other files are compared byte for byte; HTML pages ignore only the volatile parts: generation
//! timestamp, version string and the Rustitch footer line.

use std::path::{Path, PathBuf};

use regex::Regex;

fn files(root: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(d) = stack.pop() {
        let Ok(rd) = std::fs::read_dir(&d) else {
            continue;
        };
        for e in rd.flatten() {
            let p = e.path();
            if p.is_dir() {
                stack.push(p);
            } else {
                out.push(p.strip_prefix(root).unwrap().to_path_buf());
            }
        }
    }
    out.sort();
    out
}

pub fn normalise_html(s: &str) -> String {
    let ts = Regex::new(r"<p>Generated at [^<]*</p>").unwrap();
    let version = Regex::new(r"<span class='version'>[^<]*</span>").unwrap();
    let brand = Regex::new(r"<p class='rustitch'>.*?</p>").unwrap();
    let s = ts.replace_all(s, "<p>Generated at TIMESTAMP</p>");
    let s = version.replace_all(&s, "<span class='version'>VERSION</span>");
    brand.replace_all(&s, "").to_string()
}

/// Compares every file of `reference` with the same file in `candidate`. Returns (identical, differing names).
pub fn diff_dirs(candidate: &Path, reference: &Path) -> (usize, Vec<String>) {
    let mut same = 0;
    let mut bad = Vec::new();
    for f in files(reference) {
        let ext = f.extension().and_then(|e| e.to_str()).unwrap_or("");
        // Fonts/scripts/images are copied assets, not results.
        if matches!(ext, "ttf" | "js" | "css" | "png" | "svg" | "ico") {
            continue;
        }
        let a = std::fs::read(candidate.join(&f));
        let b = std::fs::read(reference.join(&f)).unwrap_or_default();
        let equal = match a {
            Err(_) => false,
            Ok(a) if ext == "html" => {
                normalise_html(&String::from_utf8_lossy(&a))
                    == normalise_html(&String::from_utf8_lossy(&b))
            }
            Ok(a) => a == b,
        };
        if equal {
            same += 1;
        } else {
            bad.push(f.to_string_lossy().to_string());
        }
    }
    (same, bad)
}
