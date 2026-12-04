//! Port of `Reporting/FASTAReport.cs` and `Reporting/CSVReport.cs`.

use std::path::Path;

use crate::alignment::Alignment;
use crate::batchfile::OutputType;
use crate::helper::{cmp_f64, dotnet_sort, fmt_bool, fmt_f64, fmt_fixed};
use crate::read::ReadKind;
use crate::run::Assembly;
use crate::template::Template;

/// `Environment.NewLine` of the platform the golden files were made on (Windows).
const NEWLINE: &str = "\r\n";

fn doc_string(t: &Template) -> String {
    t.consensus_sequence()
        .1
        .iter()
        .map(|d| fmt_fixed(*d, 2))
        .collect::<Vec<_>>()
        .join(",")
}

pub fn fasta(asm: &Assembly, min_score: i32, output_type: OutputType) -> String {
    let mut sequences: Vec<(f64, String)> = Vec::new();
    match output_type {
        OutputType::Recombine => {
            for t in asm.recombined.iter().flat_map(|s| s.templates.iter()) {
                if t.score() >= min_score {
                    sequences.push((
                        t.score() as f64,
                        format!(
                            ">{} score:{} depth_of_coverage:{}\n{}",
                            t.meta.identifier,
                            t.score(),
                            doc_string(t),
                            String::from_utf8_lossy(&t.consensus_flat())
                        ),
                    ));
                }
            }
        }
        OutputType::TemplateMatching => {
            for (group, dbs) in &asm.groups {
                for t in dbs.iter().flat_map(|s| s.templates.iter()) {
                    if t.score() >= min_score {
                        sequences.push((
                            t.score() as f64,
                            format!(
                                ">{} id:{}-{} score:{} depth_of_coverage:{}\n{}",
                                t.meta.identifier,
                                group,
                                t.location.template_index,
                                t.score(),
                                doc_string(t),
                                String::from_utf8_lossy(&t.consensus_flat())
                            ),
                        ));
                    }
                }
            }
        }
    }
    // `sequences.Sort((a, b) => b.Item1.CompareTo(a.Item1))` (unstable)
    dotnet_sort(&mut sequences, |a, b| cmp_f64(b.0, a.0));
    let mut buffer = String::new();
    for (_, line) in &sequences {
        buffer.push_str(line);
        buffer.push_str(NEWLINE);
    }
    buffer.trim().to_string()
}

fn opt(s: &Option<String>) -> String {
    s.clone().unwrap_or_default()
}

pub fn csv(asm: &Assembly, output_type: OutputType) -> String {
    let mut header: Vec<&str> = vec![
        "ReadID",
        "CombinedIDs",
        "TemplateID",
        "GroupID",
        "SegmentID",
        "Sequence",
        "Score",
        "Unique",
        "StartOnTemplate",
        "StartOnRead",
        "LengthOnTemplate",
        "Alignment",
        "CDR",
        "Identical",
        "Similar",
    ];
    let all = asm
        .recombined
        .iter()
        .flat_map(|s| s.templates.iter())
        .flat_map(|t| t.matches.iter());
    let peaks = all.clone().any(|m| m.read_b.is_peaks());
    // FDR columns need supporting spectra (raw data), never present here.
    if peaks {
        header.extend([
            "Fraction",
            "Source File",
            "Feature",
            "Scan",
            "Denovo Score",
            "m/z",
            "z",
            "RT",
            "Predict RT",
            "Area",
            "Mass",
            "ppm",
            "PTM",
            "local confidence (%)",
            "tag (>=0%)",
            "mode",
        ]);
    }

    let mut data: Vec<Vec<String>> = Vec::new();
    let mut add_line = |group: &str, t: &Template, m: &Alignment| {
        let annotation = asm.annotation(t);
        let mut cdr = false;
        for i in 0..m.len_a {
            let idx = (m.start_a + i).min(annotation.len().wrapping_sub(1));
            if annotation[idx].is_any_cdr() {
                cdr = true;
                break;
            }
        }
        let combined_ids = match &m.read_b.kind {
            ReadKind::Combined { children } => children
                .iter()
                .map(|c| format!("{};", c.identifier))
                .collect::<String>(),
            _ => String::new(),
        };
        let mut row = vec![
            m.read_b.identifier.clone(),
            combined_ids,
            t.meta.identifier.clone(),
            t.name.clone(),
            group.to_string(),
            String::from_utf8_lossy(m.read_b.seq()).to_string(),
            m.score.to_string(),
            fmt_bool(m.unique).to_string(),
            m.start_a.to_string(),
            m.start_b.to_string(),
            m.len_a.to_string(),
            format!("\"{}\"", m.short_path()),
            fmt_bool(cdr).to_string(),
            m.identical.to_string(),
            m.similar.to_string(),
        ];
        if let ReadKind::Peaks(p) = &m.read_b.kind {
            row.extend([
                opt(&p.fraction),
                opt(&p.source_file),
                opt(&p.feature),
                opt(&p.scan_id),
                p.de_novo_score.to_string(),
                fmt_f64(p.mass_over_charge),
                p.charge.to_string(),
                fmt_f64(p.retention_time),
                opt(&p.predicted_retention_time),
                fmt_f64(p.area),
                fmt_f64(p.mass),
                fmt_f64(p.parts_per_million),
                opt(&p.ptm),
                m.read_b
                    .sequence
                    .positional_score
                    .iter()
                    .map(|a| fmt_f64(*a))
                    .collect::<Vec<_>>()
                    .join(" "),
                opt(&p.original_tag),
                opt(&p.fragmentation_mode),
            ]);
        } else if peaks {
            row.extend(std::iter::repeat_n(String::new(), 16));
        }
        data.push(row);
    };

    match output_type {
        OutputType::Recombine => {
            for t in asm.recombined.iter().flat_map(|s| s.templates.iter()) {
                for m in &t.matches {
                    add_line("Recombine", t, m);
                }
            }
        }
        OutputType::TemplateMatching => {
            for (group, dbs) in &asm.groups {
                for t in dbs.iter().flat_map(|s| s.templates.iter()) {
                    for m in &t.matches {
                        add_line(group, t, m);
                    }
                }
            }
        }
    }

    let mut buffer = header.join(",");
    buffer.push('\n');
    for line in data {
        buffer.push_str(&line.join(","));
        buffer.push('\n');
    }
    buffer
}

pub fn save(path: &Path, content: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)
            .map_err(|e| format!("Directory could not be created: {}", e))?;
    }
    std::fs::write(path, content)
        .map_err(|e| format!("Could not save file {}: {}", path.display(), e))
}
