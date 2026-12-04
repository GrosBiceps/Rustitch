//! Port of `Reporting/HTMLReport/Report.cs` (`HTMLReport`): main page, assets and the aside pages.

use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering;
use std::sync::Arc;

use rayon::prelude::*;
use regex::Regex;

use super::asides::{create_read_aside, create_template_aside, Ctx};
use super::builder::{Html, COLLAPSIBLE_COUNTER};
use super::common::{
    aside_identifier, aside_link_html, aside_name, aside_raw_link, link_to_folder,
    recombine_high_decoy_warning, template_high_decoy_warning, warning, AsideType,
};
use super::graphs::{annotate_doc_data, bargraph, GRAPH_COUNTER};
use super::help;
use super::tables::{cdr_table, create_reads_table, create_segment_table, CdrRead, TABLE_COUNTER};
use crate::batchfile::{Run, SourceFile};
use crate::helper::{dotnet_sort, fmt_f64, fmt_g, fmt_g_int, Annotation};
use crate::read::{Read, ReadKind};
use crate::run::{sort_templates_by_score, Assembly};
use crate::template::{Segment, Template};
use crate::tree::{create_tree, protein_hierarchy_tree, NodeData, Tree};

/// Version shown in the footer (the C# shows its assembly informational version).
pub const VERSION: &str = concat!("1.5.0+rustitch-", env!("CARGO_PKG_VERSION"));

/// `--no-asides`: do not write the read/template detail pages (opt-in, changes the report folder).
pub static NO_ASIDES: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// `--compat`: footer exactly as the C# Stitch report (no Rustitch line).
pub static COMPAT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub struct HtmlReport<'a> {
    pub run: &'a Run,
    /// Phylogenetic trees (`Segment.ScoreHierarchy`) per TM group and segment, built in TemplateMatching order.
    pub trees: Vec<Vec<Option<Tree<NodeData>>>>,
    pub assets_folder_name: String,
    pub full_assets_folder: PathBuf,
}

/// `RunTemplateMatching.BuildTree` for every segment (on the template order of TemplateMatching).
pub fn build_trees(asm: &Assembly, build: bool) -> Vec<Vec<Option<Tree<NodeData>>>> {
    asm.groups
        .iter()
        .map(|(_, segs)| {
            segs.iter()
                .map(|seg| {
                    if !build {
                        return None;
                    }
                    // Original TemplateMatching order = Location.TemplateIndex
                    let mut original: Vec<&Template> = seg.templates.iter().collect();
                    original.sort_by_key(|t| t.location.template_index);
                    let seqs: Vec<(String, Arc<Read>)> = original
                        .iter()
                        .map(|t| (t.meta.identifier.clone(), t.meta.clone()))
                        .collect();
                    let tree = create_tree(&seqs);
                    let matches: Vec<(String, usize, bool, i32, i32, f64)> = original
                        .iter()
                        .flat_map(|t| {
                            t.matches.iter().map(|m| {
                                (
                                    m.read_b.identifier.clone(),
                                    m.read_a_index as usize,
                                    m.unique,
                                    m.score,
                                    m.similar,
                                    m.read_a.total_area,
                                )
                            })
                        })
                        .collect();
                    Some(protein_hierarchy_tree(&tree, &matches))
                })
                .collect()
        })
        .collect()
}

impl<'a> HtmlReport<'a> {
    fn ctx<'b>(&self, asm: &'b Assembly) -> Ctx<'b> {
        Ctx {
            asm,
            assets: self.assets_folder_name.clone(),
            total_reads: self.run.reads.len(),
            ambiguity_threshold: self.run.template_matching.ambiguity_threshold,
            area_range: (
                self.run.name_filter.minimal_peaks_area,
                self.run.name_filter.maximal_peaks_area,
            ),
        }
    }

    fn header(&self, title: &str, location: &[String]) -> Html {
        let link = link_to_folder(std::slice::from_ref(&self.assets_folder_name), location);
        let mut html = Html::new();
        html.open("head", "");
        html.empty("meta", "charset='utf-8'");
        html.empty(
            "meta",
            "name='viewport' content='width=device-width, initial-scale=1.0'",
        );
        html.empty("meta", "name='google' content='notranslate'");
        html.empty("meta", "http-equiv='Content-Language' content='en'");
        html.empty(
            "link",
            &format!("rel='icon' href='{}favicon.ico' type='image/x-icon'", link),
        );
        html.oac("title", "", &format!("{} | Stitch", title));
        html.open("style", "");
        html.raw(&format!(
            "@font-face {{\n  font-family: Roboto;\n  src: url({0}Roboto-Regular.ttf);\n  font-weight: normal;\n}}\n@font-face {{\n  font-family: Roboto;\n  src: url({0}Roboto-Medium.ttf);\n  font-weight: 500;\n}}\n@font-face {{\n  font-family: 'Roboto Mono';\n  src: url({0}RobotoMono-VariableFont.ttf);\n  font-weight: 100 700;\n  font-style: normal;\n}}",
            link
        ));
        html.close("style");
        html.open("script", "");
        html.raw(&format!("assets_folder = '{}';", self.assets_folder_name));
        html.close("script");
        html.oac("script", &format!("src='{}script.js'", link), "");
        html.empty(
            "link",
            &format!("rel='stylesheet' href='{}styles.css'", link),
        );
        html.close("head");
        html
    }

    fn batchfile_html(&self) -> Html {
        let open = Regex::new(r"^(\s*)([\w ]+)(\s*)(-|:)>$").unwrap();
        let single = Regex::new(r"^(\s*)([\w ]+)(\s*):(.+)$").unwrap();
        let close = Regex::new(r"^(\s*)<(-|:)$").unwrap();
        let include = Regex::new(r"^(\s*)include!\((.*)\)$").unwrap();
        let render = |line: &str| -> String {
            if line.trim().starts_with('-') {
                return format!("<span class='comment'>{}</span><br>", line);
            }
            if let Some(c) = open.captures(line) {
                return format!(
                    "{}<span class='id'>{}</span>{}<span class='op'>{}&gt;</span><br>",
                    &c[1], &c[2], &c[3], &c[4]
                );
            }
            if let Some(c) = single.captures(line) {
                return format!("{}<span class='id'>{}</span>{}<span class='op'>:</span><span class='value'>{}</span><br>", &c[1], &c[2], &c[3], &c[4]);
            }
            if let Some(c) = close.captures(line) {
                return format!("{}<span class='op'>&lt;{}</span><br>", &c[1], &c[2]);
            }
            if let Some(c) = include.captures(line) {
                return format!(
                    "{}<span class='directive'>include</span><span class='op'>!(</span><span class='value'>{}</span><span class='op'>)</span><br>",
                    &c[1], &c[2]
                );
            }
            format!("{}<br>", line)
        };
        let mut html = Html::new();
        let file = |html: &mut Html, (lines, ident): &SourceFile| {
            html.open("code", "");
            html.oac(
                "i",
                &format!("title='SHA256 checksum: {}'", ident.checksum),
                &ident.path,
            );
            html.empty("br", "");
            for l in lines {
                html.raw(&render(l.trim_end()));
            }
            html.close("code");
        };
        file(&mut html, &self.run.batchfile_source);
        for f in &self.run.included_files {
            file(&mut html, f);
        }
        html
    }

    fn create_overview(&self, asm: &Assembly) -> Html {
        let assets = &self.assets_folder_name;
        let mut html = Html::new();
        let ctx = self.ctx(asm);
        if !asm.recombined.is_empty() {
            if asm.recombined.len() <= 3 {
                for group in 0..asm.groups.len().min(asm.recombined.len()) {
                    if asm.groups[group].0.to_lowercase() == "decoy" {
                        continue;
                    }
                    let t = &asm.recombined[group].templates[0];
                    let (seq, doc) = t.consensus_sequence();
                    html.open("h2", "");
                    html.oac(
                        "a",
                        &format!(
                            "href='{}' target='_blank'",
                            aside_raw_link(&t.meta, AsideType::RecombinedTemplate, assets, &[])
                        ),
                        &asm.groups[group].0,
                    );
                    html.close("h2");
                    html.oac(
                        "p",
                        "class='aside-seq'",
                        &String::from_utf8_lossy(
                            &seq.iter()
                                .flat_map(|o| o.sequence.iter().cloned())
                                .collect::<Vec<u8>>(),
                        ),
                    );
                    html.open("div", "class='doc-plot'");
                    let ann = ctx.annotation(t);
                    html.add(&bargraph(
                        &annotate_doc_data(doc, 0, false),
                        Some(&Html::text("Depth of Coverage")),
                        None,
                        None,
                        10,
                        Some(&ann),
                        None,
                    ));
                    html.close("div");
                    html.oac("h3", "", "Best scoring segments");
                    html.open("p", "");
                    for seg in &asm.groups[group].1 {
                        if !seg.templates.is_empty() {
                            html.add(&aside_link_html(
                                &seg.templates[0].meta,
                                AsideType::Template,
                                assets,
                                &[],
                                "",
                            ));
                        }
                    }
                    html.close("p");
                }
            } else {
                html.oac("h2", "", "Overview of all recombined segments");
                html.open("table", "class='wide-table'");
                html.open("tr", "");
                html.oac("th", "", "Segment");
                html.oac("th", "", "Highest Score");
                html.tag_with_help(
                    "th",
                    "Score",
                    &Html::tag("p", help::TEMPLATESCORE),
                    None,
                    "",
                );
                html.tag_with_help("th", "Order", &Html::tag("p", help::ORDER), None, "");
                html.oac("th", "", "Highest Area");
                html.tag_with_help(
                    "th",
                    "Area",
                    &Html::tag("p", help::TEMPLATETOTALAREA),
                    None,
                    "",
                );
                html.tag_with_help("th", "Order", &Html::tag("p", help::ORDER), None, "");
                html.close("tr");
                for group in 0..asm.groups.len().min(asm.recombined.len()) {
                    if asm.groups[group].0.to_lowercase() == "decoy" {
                        continue;
                    }
                    let ts = &asm.recombined[group].templates;
                    let hs = max_by_first(ts, |t| t.score() as f64);
                    let ha = max_by_first(ts, |t| t.total_area);
                    html.open("tr", "");
                    html.oac("td", "class='center'", &asm.groups[group].0);
                    html.oac_html(
                        "td",
                        "class='center'",
                        &aside_link_html(&hs.meta, AsideType::RecombinedTemplate, assets, &[], ""),
                    );
                    html.oac("td", "class='center'", &fmt_g_int(hs.score() as i64, 4));
                    let order = |html: &mut Html| {
                        html.open("td", "");
                        for (i, m) in hs.recombination_meta.iter().flatten().enumerate() {
                            if i != 0 {
                                html.content(" → ");
                            }
                            html.add(&aside_link_html(m, AsideType::Template, assets, &[], ""));
                        }
                        html.close("td");
                    };
                    order(&mut html);
                    html.oac_html(
                        "td",
                        "class='center'",
                        &aside_link_html(&ha.meta, AsideType::RecombinedTemplate, assets, &[], ""),
                    );
                    html.oac("td", "class='center'", &fmt_g(ha.total_area, 4));
                    order(&mut html);
                    html.close("tr");
                }
                html.close("table");
            }
        } else {
            html.oac("h2", "", "Overview of all segments");
            if asm.groups.len() <= 3 {
                for (name, segs) in &asm.groups {
                    html.oac("h3", "", name);
                    for seg in segs {
                        let t = &seg.templates[0];
                        let doc = &t.consensus_sequence().1;
                        html.open("h3", "");
                        html.oac_html(
                            "a",
                            "",
                            &aside_link_html(&t.meta, AsideType::Template, assets, &[], ""),
                        );
                        html.close("h3");
                        html.open("div", "class='doc-plot'");
                        let ann = ctx.annotation(t);
                        html.add(&bargraph(
                            &annotate_doc_data(doc, 0, false),
                            Some(&Html::text("Depth of Coverage")),
                            None,
                            None,
                            10,
                            Some(&ann),
                            None,
                        ));
                        html.close("div");
                    }
                }
            } else {
                for (name, segs) in &asm.groups {
                    if name.to_lowercase() == "decoy" {
                        continue;
                    }
                    html.oac("h3", "", name);
                    html.open("table", "class='wide-table'");
                    html.open("tr", "");
                    html.oac("th", "", "Segment");
                    html.oac("th", "", "Highest Score");
                    html.tag_with_help(
                        "th",
                        "Score",
                        &Html::tag("p", help::TEMPLATESCORE),
                        None,
                        "",
                    );
                    html.oac("th", "", "Highest Area");
                    html.tag_with_help(
                        "th",
                        "Area",
                        &Html::tag("p", help::TEMPLATETOTALAREA),
                        None,
                        "",
                    );
                    html.close("tr");
                    for seg in segs {
                        let hs = max_by_first(&seg.templates, |t| t.score() as f64);
                        let ha = max_by_first(&seg.templates, |t| t.total_area);
                        html.open("tr", "");
                        html.oac("td", "class='center'", &seg.name);
                        html.oac_html(
                            "td",
                            "class='center'",
                            &aside_link_html(&hs.meta, AsideType::Template, assets, &[], ""),
                        );
                        html.oac("td", "class='center'", &fmt_g_int(hs.score() as i64, 4));
                        html.oac_html(
                            "td",
                            "class='center'",
                            &aside_link_html(&ha.meta, AsideType::Template, assets, &[], ""),
                        );
                        html.oac("td", "class='center'", &fmt_g(ha.total_area, 4));
                        html.close("tr");
                    }
                    html.close("table");
                }
            }
        }
        html
    }

    fn create_segment_joining(&self, asm: &Assembly, group: usize) -> Html {
        const PADDING: usize = 3;
        let mut html = Html::new();
        for set in &asm.recombined[group].joining {
            let a = &asm.groups[group].1[set.index - 1];
            let b = &asm.groups[group].1[set.index];
            html.oac("h2", "", &format!("{} * {}", a.name, b.name));
            let aligned_s = set.end_alignment.aligned().0;
            let aligned: Vec<&str> = aligned_s.split('\n').collect();
            let ea = &set.end_alignment;
            let a_start = set.seq_a.seq().len() - ea.len_a - PADDING;
            let seq_a =
                String::from_utf8_lossy(&set.seq_a.seq()[a_start..a_start + PADDING]).to_string();
            let seq_b =
                String::from_utf8_lossy(&set.seq_b.seq()[ea.len_b..ea.len_b + PADDING]).to_string();
            let maxf = |v: &[f64]| {
                if v.is_empty() {
                    0.0
                } else {
                    v.iter()
                        .cloned()
                        .fold(f64::NEG_INFINITY, |x, y| if y > x { y } else { x })
                }
            };
            let max_doc = [
                maxf(&ea.read_a.sequence.positional_score[ea.start_a..ea.start_a + ea.len_a]),
                maxf(&ea.read_b.sequence.positional_score[ea.start_b..ea.start_b + ea.len_b]),
                maxf(&set.seq_a.sequence.positional_score[a_start..a_start + PADDING]),
                maxf(&set.seq_b.sequence.positional_score[ea.len_b..ea.len_b + PADDING]),
            ]
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, |x, y| if y > x { y } else { x });
            let mut bars_a = Html::new();
            let mut bars_b = Html::new();
            bars_a.open(
                "div",
                &format!("class='joining a' style='--max:{}'", fmt_f64(max_doc)),
            );
            bars_b.open(
                "div",
                &format!("class='joining b' style='--max:{}'", fmt_f64(max_doc)),
            );
            for i in 0..PADDING {
                bars_a.oac(
                    "span",
                    &format!(
                        "class='bar' style='--doc:{}'",
                        fmt_f64(set.seq_a.sequence.positional_score[a_start + i])
                    ),
                    "",
                );
            }
            for _ in &ea.path {
                bars_a.oac(
                    "span",
                    &format!(
                        "class='bar' style='--doc:{}'",
                        fmt_f64(ea.read_a.sequence.positional_score[ea.start_a])
                    ),
                    "",
                );
                bars_b.oac(
                    "span",
                    &format!(
                        "class='bar' style='--doc:{}'",
                        fmt_f64(ea.read_b.sequence.positional_score[ea.start_b])
                    ),
                    "",
                );
            }
            for i in 0..PADDING {
                bars_b.oac(
                    "span",
                    &format!(
                        "class='bar' style='--doc:{}'",
                        fmt_f64(set.seq_b.sequence.positional_score[ea.len_b + i])
                    ),
                    "",
                );
            }
            bars_a.close("div");
            bars_b.close("div");
            html.add(&bars_a);
            html.oac(
                "pre",
                "class='seq'",
                &format!(
                    "...{}{}\n   {}{}{}...",
                    seq_a,
                    aligned[0],
                    " ".repeat(PADDING),
                    aligned[1],
                    seq_b
                ),
            );
            html.add(&bars_b);
            html.oac(
                "p",
                "",
                &format!(
                    "Best overlap ({}, {}) with score {} which results in the following sequence:",
                    ea.len_a, ea.len_b, ea.score
                ),
            );
            let r_start = set.seq_a.seq().len() - ea.len_a - PADDING;
            html.oac(
                "pre",
                "class='seq'",
                &format!(
                    "...{}...",
                    String::from_utf8_lossy(
                        &set.result.seq()[r_start..r_start + set.overlap + PADDING * 2]
                    )
                ),
            );
        }
        html
    }

    fn create_cdr_overview(&self, asm: &Assembly, id: &str, segments: &[Segment]) -> Html {
        let assets = &self.assets_folder_name;
        let (mut cdr1, mut cdr2, mut cdr3): (Vec<CdrRead>, Vec<CdrRead>, Vec<CdrRead>) =
            (Vec::new(), Vec::new(), Vec::new());
        let mut total_templates = 0usize;
        let mut found = false;
        let _ = asm;
        for t in segments.iter().flat_map(|s| s.templates.iter()) {
            let mut positions: indexmap::IndexMap<Annotation, (usize, usize)> =
                indexmap::IndexMap::new();
            let (mut cumulative, mut position) = (0usize, 0usize);
            if let ReadKind::Fasta {
                annotated: Some(pieces),
                ..
            } = &t.meta.kind
            {
                for (ty, s) in pieces {
                    let l = s.chars().count();
                    if ty.is_any_cdr() {
                        if let Some(v) = positions.get_mut(ty) {
                            *v = (v.0, v.1 + cumulative + l);
                        } else {
                            positions.insert(*ty, (position, l));
                        }
                        cumulative = 0;
                        total_templates += 1;
                    } else {
                        cumulative += l;
                    }
                    position += l;
                }
            }
            let piece = |m: &crate::alignment::Alignment, cdr: (usize, usize)| -> CdrRead {
                (
                    m.read_b.clone(),
                    t.meta.clone(),
                    String::from_utf8_lossy(&m.get_query_sub_match(cdr.0, cdr.1)).to_string(),
                    m.unique,
                )
            };
            if positions.contains_key(&Annotation::Cdr1) {
                found = true;
                for m in &t.matches {
                    for (g, cdr) in &positions {
                        if m.start_a < cdr.0 + cdr.1 && m.start_a + m.len_a > cdr.0 {
                            match g {
                                Annotation::Cdr1 => cdr1.push(piece(m, *cdr)),
                                Annotation::Cdr2 => cdr2.push(piece(m, *cdr)),
                                Annotation::Cdr3 => cdr3.push(piece(m, *cdr)),
                                _ => {}
                            }
                        }
                    }
                }
            } else if let Some(cdr) = positions.get(&Annotation::Cdr3) {
                found = true;
                for m in &t.matches {
                    if m.start_a < cdr.0 + cdr.1 && m.start_a + m.len_a > cdr.0 {
                        cdr3.push(piece(m, *cdr));
                    }
                }
            }
        }
        if !found {
            return Html::new();
        }
        let extend = |s: &str, size: usize| -> String {
            let c: Vec<char> = s.chars().collect();
            if c.len() < size {
                let pos = (c.len() as f64 / 2.0).ceil() as usize;
                format!(
                    "{}{}{}",
                    c[..pos].iter().collect::<String>(),
                    "~".repeat(size - c.len()),
                    c[pos..].iter().collect::<String>()
                )
            } else if c.len() > size {
                if s.starts_with('.') {
                    c[c.len() - size..].iter().collect()
                } else if s.ends_with('.') {
                    c[..size].iter().collect()
                } else {
                    s.to_string()
                }
            } else {
                s.to_string()
            }
        };
        for (list, cap) in [(&mut cdr1, 11), (&mut cdr2, 11), (&mut cdr3, 13)] {
            if !list.is_empty() {
                let len = list
                    .iter()
                    .map(|a| a.2.chars().count())
                    .max()
                    .unwrap()
                    .min(cap);
                for r in list.iter_mut() {
                    r.2 = extend(&r.2, len);
                }
            }
        }
        let mut html = Html::new();
        html.oac("p", "", "All reads matching any Template within the CDR regions are listed here. These all stem from the alignments made in the TemplateMatching step.");
        if cdr1.is_empty() && cdr2.is_empty() && cdr3.is_empty() {
            html.oac("p", "", "No CDR reads could be placed.");
        } else {
            html.open("div", "class='cdr-tables'");
            let n = self.run.reads.len();
            if !cdr1.is_empty() {
                html.add(&cdr_table(&cdr1, assets, "CDR1", n, total_templates));
            }
            if !cdr2.is_empty() {
                html.add(&cdr_table(&cdr2, assets, "CDR2", n, total_templates));
            }
            if !cdr3.is_empty() {
                html.add(&cdr_table(&cdr3, assets, "CDR3", n, total_templates));
            }
            html.close("div");
        }
        let mut outer = Html::new();
        outer.collapsible(id, &Html::text("CDR regions"), &html, false);
        outer
    }

    fn warnings(&self, asm: &Assembly) -> Html {
        let mut html = Html::new();
        let (mut max_decoy, mut max_normal) = (0i32, 0i32);
        let seg_max = |segs: &[Segment]| {
            segs.iter()
                .map(|s| {
                    s.templates
                        .iter()
                        .map(|t| t.score())
                        .max()
                        .expect("Sequence contains no elements")
                })
                .max()
                .unwrap()
        };
        for (g, (name, segs)) in asm.groups.iter().enumerate() {
            if name.to_lowercase() == "decoy" {
                max_decoy = seg_max(segs);
            } else {
                max_normal = max_normal.max(seg_max(segs));
                if !asm.recombined.is_empty() {
                    let ts = &asm.recombined[g].templates;
                    let decoys: Vec<i32> = ts
                        .iter()
                        .filter(|t| t.recombination.is_none())
                        .map(|t| t.score())
                        .collect();
                    if !decoys.is_empty() {
                        let decoy = *decoys.iter().max().unwrap();
                        let normal = ts
                            .iter()
                            .filter(|t| t.recombination.is_some())
                            .map(|t| t.score())
                            .max()
                            .expect("Sequence contains no elements");
                        if decoy as f64 > normal as f64 * 0.5 {
                            html.raw(&recombine_high_decoy_warning(name));
                        }
                    }
                }
            }
        }
        if max_decoy as f64 > max_normal as f64 * 0.5 {
            html.raw(&template_high_decoy_warning());
        }
        if !asm.recombined.is_empty() {
            for g in 0..asm.groups.len() {
                for set in &asm.recombined[g].joining {
                    if set.end_alignment.len_b == 0 {
                        let a = &asm.groups[g].1[set.index - 1];
                        let b = &asm.groups[g].1[set.index];
                        html.raw(&warning(
                            "Ineffective segment joining",
                            &format!("<p>The segment joining between {} and {} did not find a good solution, look into the specific report to see if this influences the validity of the results.</p>", a.name, b.name),
                        ));
                    }
                }
            }
        }
        html
    }

    fn docs(&self) -> Html {
        let assets = &self.assets_folder_name;
        let mut html = Html::new();
        html.open("p", "");
        html.content("Answers to common questions can be found here. If anything is unclear, or you miss any features please reach out to the authors, all information can be found on the ");
        html.oac(
            "a",
            "href='https://www.github.com/snijderlab/stitch' target='_blank'",
            "repository",
        );
        html.content(".");
        html.close("p");
        let mut export = Html::new();
        export.oac("p", "", "If the graphs are needed in a vector graphics format the whole page can be printed to a pdf. To do this print\n             the page to a pdf file and save the generated file. These files can be imported in most vector graphics editors.\n              It is best to turn on the background graphics and turn off any headers, besides this setting the margins smaller\n              and using landscape or portrait could enhance the results. See the below picture for the options. If you want to\n              be able to edit the text as text in Adobe Illustrator we had the best results using Firefox > Print > Save as PDF.");
        export.oac(
            "span",
            "onclick='window.print()' class='info-link' style='font-size:120%;margin-bottom:1em;'",
            "Or click here to print",
        );
        export.empty("img", &format!("src='{}/export_pdf_example.png' alt='Screenshot of the operation of printing to a PDF in chrome with some extra options that could be beneficial.'", assets));
        html.collapsible(
            "docs-export-svg",
            &Html::text("Export Graphs to Vector Graphics"),
            &export,
            false,
        );
        html.collapsible(
            "docs-share",
            &Html::text("Sharing this report"),
            &Html::tag("p", "To share the HTML report with someone else the html file with its accompanying folder (with the same name) can\n             be zipped and sent to anyone having a modern browser. This is quite easy to do in Windows as you can select the file\n             (eg `report-monoclonal.html`) and the folder (eg `report-monoclonal`) by holding control and clicking on both. Then\n             making a zip file can be done by right clicking and selecting `Send to` > `Compressed (zipped) folder` in Windows 10\n             or `Compress to zip file` in Windows 11. The recipient can then unzip the folder and make full use of all\n             interactivity as provided by the report."),
            false,
        );
        let mut ions = Html::new();
        ions.oac("p", "", "The Roepstorff, Fohlman, Johnson ion nomenclature is used. This is the common way of naming ions most\n            people will be familiar with. But we use two special ions, w and d also called satellite ions, which are not commonly used. These form by\n            cleavages of the side chain and are thus specially suited for the disambiguation of Leucine and Isoleucine. In the overview below the mass\n            differences and ions formed are displayed. The d ion is formed by fragmentation of the side chain of an a ion. The w ion is formed by side\n            chain fragmentation of a z ion. Because isoleucine and threonine are doubly substituted at the beta carbon these two amino acids form two\n            different w/d ions. THese ions are not formed with all fragmentation techniques though, Stitch only searches for d ions in the first amino\n            acids with CID/HCD/PQD data, and only searches for w ions in ETD/ECD/EThcD/ETciD data.");
        ions.empty("img", &format!("src='{}/ion_overview.svg' alt='Overview of ion fragmentation with the special fragments from w and d ions annotated.'", assets));
        ions.oac("a", "href='http://www.matrixscience.com/help/fragmentation_help.html' target='_blank' style='max-width:500px;display:block;'", "Find more information here.");
        html.collapsible("docs-ions", &Html::text("Ion nomenclature"), &ions, false);
        let mut outer = Html::new();
        outer.collapsible("docs", &Html::text("Documentation"), &html, false);
        outer
    }

    /// `CreateMain()`. Sorts the TemplateMatching template lists in place (as the C# does).
    fn create_main(&self, asm: &mut Assembly, timestamp: &str) -> String {
        let assets = self.assets_folder_name.clone();
        let total_reads = self.run.reads.len();
        let mut total_area = 0.0;
        for r in &self.run.reads {
            total_area += r.total_area;
        }
        let mut inner = Html::new();
        let n_groups = asm.groups.len();
        for group in 0..n_groups {
            let mut group_html = Html::new();
            let id = asm.groups[group].0.to_lowercase().replace(' ', "-");
            if !asm.recombined.is_empty() {
                if id == "decoy" && n_groups > asm.recombined.len() {
                    continue;
                }
                let ann = |t: &Template| self.ctx(asm).annotation(t);
                let recombined: Vec<&Template> = asm.recombined[group]
                    .templates
                    .iter()
                    .filter(|t| t.recombination.is_some())
                    .collect();
                let decoy: Vec<&Template> = asm.recombined[group]
                    .templates
                    .iter()
                    .filter(|t| t.recombination.is_none())
                    .collect();
                if !recombined.is_empty() {
                    let n = TABLE_COUNTER.fetch_add(1, Ordering::SeqCst) + 1;
                    let mut sorted = recombined.clone();
                    dotnet_sort(&mut sorted, |a, b| b.score().cmp(&a.score()));
                    let t = create_segment_table(
                        &format!("{}-recombination", id),
                        &sorted,
                        None,
                        AsideType::RecombinedTemplate,
                        &assets,
                        total_reads,
                        total_area,
                        true,
                        n,
                        &ann,
                    );
                    group_html.collapsible(
                        &format!("{}-recombination", id),
                        &Html::text("Recombination Table"),
                        &t,
                        false,
                    );
                }
                if !decoy.is_empty() {
                    let n = TABLE_COUNTER.fetch_add(1, Ordering::SeqCst) + 1;
                    let mut sorted = decoy.clone();
                    dotnet_sort(&mut sorted, |a, b| b.score().cmp(&a.score()));
                    let t = create_segment_table(
                        &format!("{}-recombination-decoy", id),
                        &sorted,
                        None,
                        AsideType::RecombinedTemplate,
                        &assets,
                        total_reads,
                        total_area,
                        true,
                        n,
                        &ann,
                    );
                    group_html.collapsible(
                        &format!("{}-recombination-decoy", id),
                        &Html::text("Recombination Decoy"),
                        &t,
                        false,
                    );
                }
                if !asm.recombined[group].joining.is_empty() {
                    let j = self.create_segment_joining(asm, group);
                    group_html.collapsible(
                        &format!("{}-segment-joining", id),
                        &Html::text("Segment joining"),
                        &j,
                        false,
                    );
                }
            }
            // CreateTemplateTables: sorts the live lists
            for s in 0..asm.groups[group].1.len() {
                let n = TABLE_COUNTER.fetch_add(1, Ordering::SeqCst) + 1;
                sort_templates_by_score(&mut asm.groups[group].1[s]);
                let seg = &asm.groups[group].1[s];
                let refs: Vec<&Template> = seg.templates.iter().collect();
                let ann = |t: &Template| self.ctx(asm).annotation(t);
                let t = create_segment_table(
                    &seg.name,
                    &refs,
                    self.trees[group][s].as_ref(),
                    AsideType::Template,
                    &assets,
                    total_reads,
                    total_area,
                    true,
                    n,
                    &ann,
                );
                group_html.collapsible(
                    &seg.name,
                    &Html::text(&format!("Segment {}", seg.name)),
                    &t,
                    false,
                );
            }
            group_html.add(&self.create_cdr_overview(
                asm,
                &format!("{}-cdr", id),
                &asm.groups[group].1,
            ));
            if n_groups == 1 {
                inner.add(&group_html);
            } else {
                inner.collapsible(&id, &Html::text(&asm.groups[group].0), &group_html, false);
            }
        }
        inner.collapsible(
            "reads",
            &Html::text("Reads Table"),
            &create_reads_table(&self.run.reads, &assets),
            false,
        );
        inner.collapsible(
            "batchfile",
            &Html::text("Batch File"),
            &self.batchfile_html(),
            false,
        );

        let mut html = Html::new();
        html.raw("<!DOCTYPE html>");
        html.open("html", "lang='en-GB' xml:lang='en-GB'");
        html.add(&self.header(&self.run.runname, &[]));
        html.open("body", "onload='Setup()' class='report'");
        html.open("div", "class='report'");
        html.oac(
            "h1",
            "",
            &format!("Stitch Interactive Report Run: {}", self.run.runname),
        );
        html.oac("p", "", &format!("Generated at {}", timestamp));
        html.add(&self.warnings(asm));
        html.oac_html("div", "class='overview'", &self.create_overview(asm));
        html.add(&inner);
        html.add(&self.docs());
        html.close("div");
        html.open("footer", "");
        html.open("p", "");
        html.content("Made by the Snijderlab in 2019-2023, the project is open source at ");
        html.oac(
            "a",
            "href='https://www.github.com/snijderlab/stitch' target='_blank'",
            "github.com/snijderlab/stitch",
        );
        html.content(" licensed under the ");
        html.oac(
            "a",
            "href='https://choosealicense.com/licenses/mit/' target='_blank'",
            "MIT license",
        );
        html.content(".");
        html.close("p");
        if !COMPAT.load(Ordering::SeqCst) {
            html.open("p", "class='rustitch'");
            html.content("Generated with ");
            html.oac(
                "a",
                "href='https://github.com/GrosBiceps/Rustitch' target='_blank'",
                "Rustitch",
            );
            html.content(", a Rust port of Stitch producing the same results.");
            html.close("p");
        }
        html.open("p", "");
        html.content("Version: ");
        html.oac(
            "span",
            "class='version'",
            if COMPAT.load(Ordering::SeqCst) {
                "1.5.0"
            } else {
                VERSION
            },
        );
        html.content(" please mention this if you send in a bug report.");
        html.close("p");
        html.close("footer");
        html.close("body");
        html.close("html");
        html.into_string()
    }

    fn aside_page(&self, inner: &Html, meta: &Read, aside: AsideType) -> (PathBuf, String) {
        let location = vec![
            self.assets_folder_name.clone(),
            format!("{}s", aside_name(aside)),
        ];
        let home = link_to_folder(&[], &location) + &self.assets_folder_name + ".html";
        let id = aside_identifier(meta, false);
        let link = link_to_folder(&location, &[]);
        let path = self
            .full_assets_folder
            .parent()
            .unwrap()
            .join(link)
            .join(format!("{}.html", id.replace(':', "-")));
        let mut html = Html::new();
        html.raw("<!DOCTYPE html>");
        html.open("html", "lang='en-GB' xml:lang='en-GB'");
        html.add(&self.header(&format!("Details {}", id), &location));
        html.open("body", "class='details' onload='Setup()'");
        html.oac(
            "a",
            &format!("href='{}' class='overview-link'", home),
            "Overview",
        );
        html.oac("a", "href='#' id='back-button' class='overview-link' style='display:none;' onclick='GoBack()'", "Undefined");
        html.add(inner);
        html.close("body");
        html.close("html");
        (path, html.into_string())
    }

    /// `CreateAsides()`: read, template and recombined template pages (in parallel).
    fn create_asides(&self, asm: &Assembly) -> Result<(), String> {
        let ctx = self.ctx(asm);
        enum Job<'b> {
            Read(&'b Arc<Read>),
            Template(&'b Template, AsideType),
        }
        let mut jobs: Vec<Job> = self.run.reads.iter().map(Job::Read).collect();
        for (_, segs) in &asm.groups {
            for s in segs {
                jobs.extend(
                    s.templates
                        .iter()
                        .map(|t| Job::Template(t, AsideType::Template)),
                );
            }
        }
        for s in &asm.recombined {
            jobs.extend(
                s.templates
                    .iter()
                    .map(|t| Job::Template(t, AsideType::RecombinedTemplate)),
            );
        }
        jobs.par_iter().try_for_each(|job| {
            let (path, content) = match job {
                Job::Read(r) => self.aside_page(&create_read_aside(&ctx, r), r, AsideType::Read),
                Job::Template(t, ty) => {
                    self.aside_page(&create_template_aside(&ctx, t, *ty), &t.meta, *ty)
                }
            };
            crate::report::save(&path, &content)
        })
    }

    /// `HTMLReport.Save(filename)`
    pub fn save(run: &'a Run, asm: &mut Assembly, filename: &Path) -> Result<(), String> {
        let stem = filename.file_stem().unwrap().to_string_lossy().to_string();
        let full_assets_folder = filename.parent().unwrap().join(&stem);
        std::fs::create_dir_all(&full_assets_folder).map_err(|e| e.to_string())?;
        COLLAPSIBLE_COUNTER.store(0, Ordering::SeqCst);
        TABLE_COUNTER.store(0, Ordering::SeqCst);
        GRAPH_COUNTER.store(0, Ordering::SeqCst);
        copy_assets(&full_assets_folder);
        let trees = build_trees(asm, run.template_matching.build_tree);
        let report = HtmlReport {
            run,
            trees,
            assets_folder_name: stem,
            full_assets_folder,
        };
        let timestamp = chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string();
        let main = report.create_main(asm, &timestamp);
        if !NO_ASIDES.load(Ordering::SeqCst) {
            crate::progress::step("  HTML detail pages");
            report.create_asides(asm)?;
        }
        crate::report::save(filename, &main)
    }
}

/// `MaxBy`: first maximum.
fn max_by_first(ts: &[Template], f: impl Fn(&Template) -> f64) -> &Template {
    let mut best = &ts[0];
    let mut bv = f(best);
    for t in &ts[1..] {
        let v = f(t);
        if v > bv {
            best = t;
            bv = v;
        }
    }
    best
}

/// Report assets embedded in the binary (no external files needed).
const ASSETS: &[(&str, &[u8])] = &[
    (
        "export_pdf_example.png",
        include_bytes!("../../../images/export_pdf_example.png"),
    ),
    (
        "ion_overview.svg",
        include_bytes!("../../../images/ion_overview.svg"),
    ),
    ("favicon.ico", include_bytes!("../../../images/favicon.ico")),
    ("styles.css", include_bytes!("../../../assets/styles.css")),
    ("script.js", include_bytes!("../../../assets/script.js")),
    (
        "Roboto-Regular.ttf",
        include_bytes!("../../../assets/Roboto-Regular.ttf"),
    ),
    (
        "Roboto-Medium.ttf",
        include_bytes!("../../../assets/Roboto-Medium.ttf"),
    ),
    (
        "RobotoMono-VariableFont.ttf",
        include_bytes!("../../../assets/RobotoMono-VariableFont.ttf"),
    ),
];

/// `CopyAssets()`: writes the embedded images and assets into the report folder. A folder given in the
/// environment variable `STITCH_ASSETS_ROOT` (with `assets/` and `images/`) overrides the embedded files.
fn copy_assets(target: &Path) {
    let root = std::env::var("STITCH_ASSETS_ROOT").ok().map(PathBuf::from);
    for (name, bytes) in ASSETS {
        let dir = if name.ends_with(".png") || name.ends_with(".svg") || name.ends_with(".ico") {
            "images"
        } else {
            "assets"
        };
        let external = root
            .as_ref()
            .map(|r| r.join(dir).join(name))
            .filter(|p| p.exists());
        let result = match external {
            Some(src) => std::fs::copy(src, target.join(name)).map(|_| ()),
            None => std::fs::write(target.join(name), bytes),
        };
        if let Err(e) = result {
            eprintln!("Warning: could not copy asset {}: {}", name, e);
        }
    }
}
