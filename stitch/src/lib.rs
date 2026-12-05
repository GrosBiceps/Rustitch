#![expect(
    clippy::needless_range_loop,
    clippy::if_same_then_else,
    reason = "faithful transcription of the C# index loops and branch structure"
)]
//! Rust port of Stitch (template-based assembly of de novo peptides), transcribed from the C# sources.

pub mod alignment;
pub mod ambiguity;
pub mod batchfile;
pub mod cli;
pub mod diff;
pub mod enforce_unique;
pub mod fast_match;
pub mod fixes;
pub mod helper;
pub mod html;
pub mod open_reads;
pub mod progress;
pub mod read;
pub mod report;
pub mod run;
pub mod scoring_matrix;
pub mod template;
pub mod tree;

use std::path::Path;
use std::time::Instant;

use batchfile::ReportFile;

/// Version of the C# Stitch this port reproduces.
pub const STITCH_VERSION: &str = "1.5.0";

/// `Report.ReportParameter.CreateName`
fn create_name(run: &batchfile::Run, input: &str) -> String {
    let now = chrono::Local::now();
    input
        .replace("{alph}", "NoAlphabet")
        .replace("{name}", &run.runname)
        .replace("{date}", &now.format("%Y-%m-%d").to_string())
        .replace("{time}", &now.format("%H-%M-%S").to_string())
        .replace("{datetime}", &now.format("%Y-%m-%d@%H-%M-%S").to_string())
}

/// Runs a batchfile: parse, TemplateMatching, Recombine and FASTA/CSV reports.
/// `threads`: overrides MaxCores when given. Returns step timings (seconds) for reporting.
pub fn run_batchfile(
    path: &Path,
    threads: Option<usize>,
    out: Option<&Path>,
    quiet: bool,
) -> Result<Vec<(String, f64)>, String> {
    progress::QUIET.store(quiet, std::sync::atomic::Ordering::Relaxed);
    let t0 = Instant::now();
    progress::step(&format!("Reading batchfile and input: {}", path.display()));
    let run = batchfile::parse(path)?;
    progress::step(&format!(
        "  {} reads, {} template groups",
        run.reads.len(),
        run.template_matching.segments.len()
    ));
    let parse = t0.elapsed().as_secs_f64();
    let n = threads.unwrap_or(run.max_cores).max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .map_err(|e| e.to_string())?;
    let mut timings = run::Timings::default();
    progress::step("Assembling");
    let mut asm = pool.install(|| run::calculate(&run, &mut timings));
    let t1 = Instant::now();
    let folder = match out {
        Some(o) => o.to_string_lossy().to_string(),
        None => create_name(&run, &run.report_folder.to_string_lossy()),
    };
    for f in &run.report_files {
        match f {
            ReportFile::Html(path) => {
                let file = Path::new(&folder).join(create_name(&run, path));
                html::report::HtmlReport::save(&run, &mut asm, &file)?;
            }
            ReportFile::Fasta {
                path,
                minimal_score,
                output_type,
            } => report::save(
                &Path::new(&folder).join(create_name(&run, path)),
                &report::fasta(&asm, *minimal_score, *output_type),
            )?,
            ReportFile::Csv { path, output_type } => report::save(
                &Path::new(&folder).join(create_name(&run, path)),
                &report::csv(&asm, *output_type),
            )?,
        }
    }
    let reports = t1.elapsed().as_secs_f64();
    Ok(vec![
        ("parse+input".to_string(), parse),
        ("template_matching".to_string(), timings.template_matching),
        ("recombine".to_string(), timings.recombine),
        ("reports".to_string(), reports),
        ("total".to_string(), t0.elapsed().as_secs_f64()),
    ])
}
