//! `ToHTML()` of the read metadata (OpenReads/Read.cs), `ReadSequence.RenderToHtml` and
//! `FileIdentifier.ToHTML`.

use super::builder::Html;
use super::graphs::{annotate_doc_data, bargraph};
use crate::helper::{fmt_f64, fmt_g};
use crate::read::{FileIdent, Read, ReadKind, ReadSequence};

/// `FileIdentifier.ToHTML()`
pub fn file_html(file: Option<&FileIdent>) -> Html {
    let mut html = Html::new();
    let Some(f) = file else { return html };
    if f.path.is_empty() {
        return html;
    }
    html.oac("h3", "", "Originating file");
    html.open("p", "");
    html.content(&format!("{} ", f.name));
    html.oac(
        "a",
        &format!(
            "href='file:///{}' target='_blank' title='SHA256 checksum: {}'",
            f.path, f.checksum
        ),
        &f.path,
    );
    html.close("p");
    html
}

/// `ReadSequence.ChangeProfile()`
fn change_profile(seq: &ReadSequence) -> Vec<(bool, usize)> {
    let original_len = seq
        .changes
        .iter()
        .rev()
        .fold(seq.amino_acids.len() as i64, |len, (_, old, new, _)| {
            len - new.len() as i64 + old.len() as i64
        }) as usize;
    let mut changed = vec![false; original_len];
    for (offset, old, new, _) in &seq.changes {
        let mut next: Vec<bool> = changed.iter().take(*offset).cloned().collect();
        next.extend(std::iter::repeat_n(true, new.len()));
        next.extend(changed.iter().skip(offset + old.len()));
        changed = next;
    }
    let mut out = Vec::new();
    let mut last = changed[0];
    let mut length = 1;
    for p in changed.iter().skip(1) {
        if *p == last {
            length += 1;
        } else {
            out.push((last, length));
            last = *p;
            length = 1;
        }
    }
    out.push((last, length));
    out
}

/// `ReadSequence.RenderToHtml()`
pub fn sequence_html(seq: &ReadSequence) -> Html {
    let mut html = Html::new();
    if seq.changes.is_empty() {
        return html;
    }
    html.oac("h3", "", "Changes to the peptide sequence");
    html.open("div", "class='seq'");
    let mut position = 0;
    for (changed, len) in change_profile(seq) {
        let text = String::from_utf8_lossy(&seq.amino_acids[position..position + len]).to_string();
        if changed {
            html.oac("span", "class='changed'", &text);
        } else {
            html.content(&text);
        }
        position += len;
    }
    html.close("div");
    for (offset, old, new, reason) in seq.changes.iter().rev() {
        html.open("p", "class='changed-sequence'");
        html.oac(
            "span",
            "class='seq old'",
            &if old.is_empty() {
                "∅".to_string()
            } else {
                String::from_utf8_lossy(old).to_string()
            },
        );
        html.content("→");
        html.oac(
            "span",
            "class='seq new'",
            &if new.is_empty() {
                "∅".to_string()
            } else {
                String::from_utf8_lossy(new).to_string()
            },
        );
        html.oac("span", "class='reason'", reason);
        html.oac(
            "span",
            "class='offset'",
            &format!(" (Position: {})", offset + 1),
        );
        html.close("p");
    }
    html
}

/// `General.AnnotatedLocalScore(read, pro_forma, html)`
fn annotated_local_score(read: &Read, pro_forma: &str, html: &mut Html) {
    let pf: Vec<char> = pro_forma.chars().collect();
    html.oac("h3", &format!("title='{}'", pro_forma), "Original sequence");
    html.open("div", "class='original-sequence' style='--max-value:100'");
    let mut off: usize = 0;
    let len = pf.len();
    if len >= 1 && off < len - 1 && pf[off] == '[' {
        html.open("div", "style='--value:0'");
        html.oac("p", "", "⚬");
        html.open("p", "class='modification'");
        off += 1;
        while off < len
            && !(off + 1 < len && pf[off] == ']' && pf[off + 1] == '-')
            && !(off + 1 >= len && false)
        {
            off += 1;
        }
        let s: String = pf[1..off - 2].iter().collect();
        html.content(&s);
        html.close("p");
        html.close("div");
    }
    for i in 0..read.seq().len() {
        html.open(
            "div",
            &format!(
                "style='--value:{}'",
                fmt_f64(read.sequence.positional_score[i] * 100.0)
            ),
        );
        html.oac("p", "", &(read.seq()[i] as char).to_string());
        if len >= 1 && off < len - 1 && pf[off + 1] == '[' {
            html.open("p", "class='modification'");
            let temp = off + 2;
            off += 2;
            while off < len && pf[off] != ']' {
                off += 1;
            }
            off += 1;
            let s: String = pf[temp..off - 1].iter().collect();
            html.content(&s);
            html.close("p");
        } else {
            off += 1;
        }
        html.close("div");
    }
    if len >= 1 && off < len - 1 && pf[off] == '-' {
        html.open("div", "style='--value:0'");
        html.oac("p", "", "⚬");
        html.open("p", "class='modification'");
        let s: String = pf[off + 2..len - 1].iter().collect();
        html.content(&s);
        html.close("p");
        html.close("div");
    }
    html.close("div");
}

/// `MetaData.ToHTML()` for all supported read kinds.
pub fn read_meta_html(read: &Read, area_range: (f64, f64)) -> Html {
    let mut html = Html::new();
    match &read.kind {
        ReadKind::Simple => {
            html.add(&file_html(read.file.as_deref()));
        }
        ReadKind::Fasta { header, .. } => {
            html.oac("h2", "", "Meta Information from fasta");
            html.oac("h3", "", "Identifier");
            html.oac("p", "", &read.identifier);
            html.oac("h3", "", "Fasta header");
            html.oac("p", "", header);
            html.add(&sequence_html(&read.sequence));
            html.add(&file_html(read.file.as_deref()));
        }
        ReadKind::Peaks(p) => {
            html.oac("h2", "", "Meta Information from PEAKS");
            if let Some(s) = &p.scan_id {
                html.oac("h3", "", "Scan Identifier");
                html.oac("p", "", s);
            }
            if let Some(tag) = &p.original_tag {
                annotated_local_score(read, tag, &mut html);
            }
            let opt = |html: &mut Html, title: &str, v: &Option<String>| {
                if let Some(v) = v {
                    html.oac("h3", "", title);
                    html.oac("p", "", v);
                }
            };
            opt(&mut html, "Posttranslational Modifications", &p.ptm);
            opt(&mut html, "Source File", &p.source_file);
            opt(&mut html, "Fraction", &p.fraction);
            opt(&mut html, "Scan Feature", &p.feature);
            let num = |html: &mut Html, title: &str, cond: bool, v: String| {
                if cond {
                    html.oac("h3", "", title);
                    html.oac("p", "", &v);
                }
            };
            num(
                &mut html,
                "De Novo Score",
                p.de_novo_score >= 0,
                p.de_novo_score.to_string(),
            );
            num(
                &mut html,
                "ConfidenceScore",
                p.confidence >= 0.0,
                fmt_f64(p.confidence),
            );
            num(
                &mut html,
                "m/z",
                p.mass_over_charge >= 0.0,
                fmt_f64(p.mass_over_charge),
            );
            num(&mut html, "Mass", p.mass >= 0.0, fmt_f64(p.mass));
            num(&mut html, "Charge", p.charge >= 0, p.charge.to_string());
            num(
                &mut html,
                "Retention Time",
                p.retention_time >= 0.0,
                fmt_f64(p.retention_time),
            );
            opt(
                &mut html,
                "Predicted Retention Time",
                &p.predicted_retention_time,
            );
            num(&mut html, "Area", p.area >= 0.0, fmt_g(p.area, 4));
            num(
                &mut html,
                "Parts Per Million",
                p.parts_per_million >= 0.0,
                fmt_f64(p.parts_per_million),
            );
            opt(&mut html, "Fragmentation mode", &p.fragmentation_mode);
            html.add(&sequence_html(&read.sequence));
            html.add(&file_html(read.file.as_deref()));
        }
        ReadKind::Casanovo(c) => {
            html.oac("h2", "", "Meta Information");
            annotated_local_score(read, &c.original_sequence, &mut html);
            html.oac("h3", "", "Score");
            html.oac("p", "", &fmt_g(c.score, 4));
            html.oac("h3", "", "Search Engine");
            html.oac("p", "", &c.search_engine);
            html.oac("h3", "", "Charge");
            html.oac("p", "", &c.charge.to_string());
            html.oac("h3", "", "Mz");
            html.oac(
                "p",
                "",
                &format!(
                    "{} (theoretical) {} (experimental)",
                    fmt_g(c.theoretical_mz, 4),
                    fmt_g(c.experimental_mz, 4)
                ),
            );
            html.oac("h3", "", "Error");
            let err = (c.theoretical_mz - c.experimental_mz).abs();
            html.oac(
                "p",
                "",
                &format!(
                    "{} (Th) {} (ppm)",
                    fmt_g(err, 4),
                    fmt_g(err / c.theoretical_mz * 1e6, 4)
                ),
            );
            html.oac("h3", "", "Source file");
            html.oac("p", "", &c.source_file);
            html.oac("h3", "", "Scan ID");
            html.oac("p", "", &c.scan_id.to_string());
            html.oac("h3", "", "Fragmentation Method (set in batchfile)");
            html.oac("p", "", &c.fragmentation_method);
            html.add(&sequence_html(&read.sequence));
            html.add(&file_html(read.file.as_deref()));
        }
        ReadKind::Combined { children } => {
            html.oac("h2", "", "Meta Information from Multiple reads");
            html.oac("h3", "", "Number of combined reads");
            html.oac("p", "", &children.len().to_string());
            html.oac("h3", "", "Intensity");
            html.oac("p", "", &fmt_g(read.intensity(area_range), 4));
            html.oac("h3", "", "TotalArea");
            let mut total = 0.0;
            for c in children {
                total += c.total_area;
            }
            html.oac("p", "", &fmt_g(total, 4));
            html.add(&sequence_html(&read.sequence));
            html.add(&bargraph(
                &annotate_doc_data(&read.sequence.positional_score, 0, false),
                Some(&Html::text("Positional Score")),
                None,
                None,
                1,
                None,
                None,
            ));
            for c in children {
                html.add(&read_meta_html(c, area_range));
            }
        }
    }
    html
}
