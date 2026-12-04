use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str =
    "Usage: stitch run <batchfile> [--threads N] [--quiet] [--timings] [--out <folder>]";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(|s| s.as_str()) != Some("run") || args.len() < 2 {
        eprintln!("{}", USAGE);
        return ExitCode::from(2);
    }
    let mut batchfile = None;
    let (mut threads, mut quiet, mut timings, mut out) = (None, false, false, None);
    let mut i = 1;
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
            "--quiet" | "-q" => quiet = true,
            "--timings" => timings = true,
            other => batchfile = Some(PathBuf::from(other.trim_matches('"'))),
        }
        i += 1;
    }
    let Some(batchfile) = batchfile else {
        eprintln!("{}", USAGE);
        return ExitCode::from(2);
    };
    match stitch::run_batchfile(&batchfile, threads, out.as_deref(), quiet) {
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
