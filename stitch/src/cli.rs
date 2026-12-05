//! Command line interface.

use std::path::PathBuf;
use std::process::ExitCode;

const HELP: &str =
    "Rustitch - Rust port of Stitch 1.5 (template-based assembly of de novo peptides)

Usage:
  rustitch run <batchfile> [options]   Run a batchfile (same batchfile format and outputs as Stitch)
  rustitch diff <candidate> <reference> Compare two output folders (FASTA/CSV byte for byte, HTML
                                       ignoring timestamp, version and the Rustitch footer line)
  rustitch --version | --help

Options for run:
  -t, --threads N   number of threads (default: MaxCores of the batchfile, else all cores)
  -o, --out DIR     write all reports into DIR instead of the batchfile Report Folder
  --compat          HTML footer exactly as Stitch (no Rustitch mention), for strict diffs
  --timings         print the time of each step
  --no-asides       HTML report without the per read/template detail pages (faster on big datasets)
  -q, --quiet       no progress messages or warnings

Opt-in fixes of Stitch bugs (change the results, see KNOWN_DIVERGENCES.md):
  --fix-combined       merged duplicate reads keep the mean positional score of their reads (Stitch: zeros)
  --fix-join-doc       CDR joining compares the coverage of the right residues (Stitch: shifted values)
  --fix-span-end       localised EnforceUnique: read span end corrected like its start
  --fix-gap-extend     aligning against a gap '.' uses the gap extend penalty (Stitch: never)
  --fix-combined-area  merged reads keep the summed area of their reads (Stitch: 0, HTML area columns)
  --fix-casanovo-scores  use the per residue scores of Casanovo >= 5 (Stitch: column not found, all 1.0)
  --fix-all            all of the above";

/// Command line entry point of both binaries (`rustitch` and `stitch`).
pub fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(|s| s.as_str()) {
        Some("--version") | Some("-V") => {
            println!(
                "rustitch {} (Stitch {} compatible)",
                env!("CARGO_PKG_VERSION"),
                crate::STITCH_VERSION
            );
            ExitCode::SUCCESS
        }
        Some("diff") if args.len() == 3 => {
            let (same, bad) =
                crate::diff::diff_dirs(&PathBuf::from(&args[1]), &PathBuf::from(&args[2]));
            println!("identical {}/{}", same, same + bad.len());
            for b in bad.iter().take(50) {
                println!("  differs: {}", b);
            }
            if bad.is_empty() {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(1)
            }
        }
        Some("run") if args.len() >= 2 => run(&args[1..]),
        _ => {
            println!("{}", HELP);
            ExitCode::from(2)
        }
    }
}

fn run(args: &[String]) -> ExitCode {
    let mut batchfile = None;
    let (mut threads, mut quiet, mut timings, mut out) = (None, false, false, None);
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--threads" | "-t" => {
                i += 1;
                threads = args.get(i).and_then(|s| s.parse().ok());
            }
            "--out" | "-o" => {
                i += 1;
                out = args.get(i).map(PathBuf::from);
            }
            "--compat" => {
                crate::html::report::COMPAT.store(true, std::sync::atomic::Ordering::SeqCst)
            }
            "--no-asides" => {
                crate::html::report::NO_ASIDES.store(true, std::sync::atomic::Ordering::SeqCst)
            }
            fix if fix.starts_with("--fix-") && crate::fixes::enable(fix) => {}
            "--quiet" | "-q" => quiet = true,
            "--timings" => timings = true,
            other if other.starts_with('-') => {
                eprintln!(
                    "Unknown option '{}'

{}",
                    other, HELP
                );
                return ExitCode::from(2);
            }
            other => batchfile = Some(PathBuf::from(other.trim_matches('"'))),
        }
        i += 1;
    }
    let Some(batchfile) = batchfile else {
        eprintln!("{}", HELP);
        return ExitCode::from(2);
    };
    match crate::run_batchfile(&batchfile, threads, out.as_deref(), quiet) {
        Ok(t) => {
            if timings {
                for (name, secs) in t {
                    println!("{:<20} {:>9.3} s", name, secs);
                }
            }
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("Error: {}", e);
            ExitCode::from(1)
        }
    }
}
