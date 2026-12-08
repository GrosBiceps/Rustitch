//! Port of `Reporting/HTMLReport/Asides.cs` (`HTMLAsides`): detail pages of reads and templates.

use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc;

use indexmap::IndexMap;

use super::builder::Html;
use super::common::{
    aside_identifier, aside_link_html, aside_name, aside_raw_link, copy_data_str,
    tag_with_help_str, AsideType,
};
use super::graphs::{annotate_doc_data, annotation_name, bargraph};
use super::help;
use super::read_html::read_meta_html;
use super::tables::sequence_consensus_overview;
use crate::alignment::Alignment;
use crate::ambiguity::{sequence_ambiguity_analysis, total_intensity, AmbiguityNode, NodeRef};
use crate::helper::{cmp_f64, dotnet_sort, fmt_bool, fmt_f64, fmt_g, fmt_g_int, fmt_p, Annotation};
use crate::read::Read;
use crate::run::Assembly;
use crate::template::{align_consensus_with_template, GapKey, Segment, Template};

const GAP_CHAR: char = '-';
const NBSP: char = '\u{a0}';

/// Shared report context.
pub struct Ctx<'a> {
    pub asm: &'a Assembly,
    pub assets: String,
    pub total_reads: usize,
    pub ambiguity_threshold: f64,
    pub area_range: (f64, f64),
}

impl<'a> Ctx<'a> {
    pub fn annotation(&self, t: &Template) -> Vec<Annotation> {
        self.asm.annotation(t).clone()
    }

    pub fn align_consensus(&self, t: &Template) -> Alignment {
        let seq = t.recombination.as_ref().map(|rec| {
            rec.iter()
                .flat_map(|r| self.asm.template(r).sequence.iter().cloned())
                .collect()
        });
        align_consensus_with_template(t, seq)
    }
}

/// `CreateReadAside(MetaData, segments, recombined, assets)`
pub fn create_read_aside(ctx: &Ctx, meta: &Read) -> Html {
    let assets = &ctx.assets;
    let mut html = Html::new();
    html.open(
        "div",
        &format!(
            "id='{}' class='info-block read-info'",
            aside_identifier(meta, false)
        ),
    );
    html.oac("h1", "", &format!("Read {}", aside_identifier(meta, true)));
    html.oac("h2", "", &format!("Sequence (length={})", meta.seq().len()));
    html.oac(
        "p",
        "class='aside-seq'",
        &String::from_utf8_lossy(meta.seq()),
    );

    let mono = vec!["report-monoclonal".to_string(), "reads".to_string()];
    let target = format!("aligned-{}", aside_identifier(meta, false));
    let mut locations: Vec<(&str, &Segment, &Template, &Alignment)> = Vec::new();
    for (gname, segs) in &ctx.asm.groups {
        for seg in segs {
            for t in &seg.templates {
                for m in &t.matches {
                    if m.read_b.identifier == meta.identifier {
                        locations.push((gname, seg, t, m));
                    }
                }
            }
        }
    }
    html.tag_with_help(
        "h2",
        "Reverse Lookup",
        &Html::text(help::READLOOKUP),
        None,
        "",
    );
    if !locations.is_empty() {
        html.open("table", "class='wide-table'");
        html.open("tr", "");
        for h in [
            "Group",
            "Segment",
            "Template",
            "Template Part",
            "Read Part",
            "Score",
            "Unique",
        ] {
            html.oac("th", "", h);
        }
        html.close("tr");
        for (g, seg, t, m) in &locations {
            html.open("tr", "");
            html.oac("td", "class='center'", g);
            html.oac("td", "class='center'", &seg.name);
            html.oac_html(
                "td",
                "class='center'",
                &aside_link_html(&t.meta, AsideType::Template, assets, &mono, &target),
            );
            html.oac(
                "td",
                "class='center'",
                &format!("[{}..{}]", m.start_a, m.start_a + m.len_a),
            );
            html.oac(
                "td",
                "class='center'",
                &format!("[{}..{}]", m.start_b, m.start_b + m.len_b),
            );
            html.oac("td", "class='center'", &m.score.to_string());
            html.oac("td", "class='center'", fmt_bool(m.unique));
            html.close("tr");
        }
        html.close("table");
    } else {
        html.oac("p", "class='message'", "Not placed on any template.");
    }

    if !ctx.asm.recombined.is_empty() {
        let mut rec: Vec<(&Template, &Alignment)> = Vec::new();
        for seg in &ctx.asm.recombined {
            for t in &seg.templates {
                for m in &t.matches {
                    if m.read_b.identifier == meta.identifier {
                        rec.push((t, m));
                    }
                }
            }
        }
        if !rec.is_empty() {
            html.open("table", "class='wide-table'");
            html.open("tr", "");
            for h in [
                "Recombined",
                "Template Part",
                "Read Part",
                "Score",
                "Unique",
            ] {
                html.oac("th", "", h);
            }
            html.close("tr");
            for (t, m) in rec {
                html.open("tr", "");
                html.oac_html(
                    "td",
                    "class='center'",
                    &aside_link_html(
                        &t.meta,
                        AsideType::RecombinedTemplate,
                        assets,
                        &mono,
                        &target,
                    ),
                );
                html.oac(
                    "td",
                    "class='center'",
                    &format!("[{}..{}]", m.start_a, m.start_a + m.len_a),
                );
                html.oac(
                    "td",
                    "class='center'",
                    &format!("[{}..{}]", m.start_b, m.start_b + m.len_b),
                );
                html.oac("td", "class='center'", &m.score.to_string());
                html.oac("td", "class='center'", fmt_bool(m.unique));
                html.close("tr");
            }
            html.close("table");
        }
    } else {
        html.oac(
            "p",
            "class='message'",
            "Not placed on any recombined template.",
        );
    }
    html.add(&read_meta_html(meta, ctx.area_range));
    html.close("div");
    html
}

/// `CreateTemplateAside(template, type, assets, totalReads)`
pub fn create_template_aside(ctx: &Ctx, template: &Template, aside: AsideType) -> Html {
    let assets = &ctx.assets;
    let mut html = Html::new();
    let id = aside_identifier(&template.meta, false);
    let human_id = aside_identifier(&template.meta, true);
    let location = vec![assets.clone(), format!("{}s", aside_name(aside))];
    let display_area = template.total_area != 0.0 || template.total_unique_area != 0.0;
    let (consensus, consensus_doc) = template.consensus_sequence();
    let ambiguous = sequence_ambiguity_analysis(template, ctx.ambiguity_threshold, ctx.area_range);
    let annotation = ctx.annotation(template);

    let mut based = Html::new();
    let mut title = "Segment";
    if aside == AsideType::RecombinedTemplate {
        based = create_recombination_order(template, &location, assets);
        title = "Recombined Template";
    }
    html.open(
        "div",
        &format!("id='{}' class='info-block template-info'", id),
    );
    html.oac("h1", "", &format!("{} {}", title, human_id));
    html.tag_with_help(
        "h2",
        "Consensus Sequence",
        &Html::text(help::CONSENSUSSEQUENCE),
        None,
        "",
    );
    html.oac(
        "p",
        "class='aside-seq'",
        &String::from_utf8_lossy(
            &consensus
                .iter()
                .flat_map(|o| o.sequence.iter().cloned())
                .collect::<Vec<u8>>(),
        ),
    );
    html.add(&create_annotated_sequence(ctx, template, &annotation));
    html.add(&template_consensus_overview(
        template,
        &annotation,
        &ambiguous,
    ));
    let (alignment, gaps) = create_template_alignment(
        template,
        &location,
        assets,
        display_area,
        &annotation,
        &ambiguous,
    );
    html.add(&sequence_ambiguity_overview(
        &ambiguous,
        &gaps,
        ctx.ambiguity_threshold,
    ));
    html.open("div", "class='doc-plot'");
    html.add(&bargraph(
        &annotate_doc_data(consensus_doc, 0, false),
        Some(&Html::text("Depth of Coverage of the Consensus Sequence")),
        Some(&Html::tag("p", help::DOCGRAPH)),
        None,
        10,
        Some(&annotation),
        None,
    ));
    html.close("div");

    html.oac("h2", "", "Scores");
    html.open("table", "class='wide-table'");
    html.open("tr", "");
    html.tag_with_help(
        "th",
        "Length",
        &Html::text(help::TEMPLATELENGTH),
        Some("small-cell"),
        "",
    );
    html.tag_with_help(
        "th",
        "Score",
        &Html::text(help::TEMPLATESCORE),
        Some("small-cell"),
        "",
    );
    html.tag_with_help(
        "th",
        "Matches",
        &Html::text(help::TEMPLATEMATCHES),
        Some("small-cell"),
        "",
    );
    if display_area {
        html.tag_with_help(
            "th",
            "Total Area",
            &Html::text(help::TEMPLATETOTALAREA),
            Some("small-cell"),
            "",
        );
    }
    html.tag_with_help(
        "th",
        "Unique Score",
        &Html::text(help::TEMPLATEUNIQUESCORE),
        Some("small-cell"),
        "",
    );
    html.tag_with_help(
        "th",
        "Unique Matches",
        &Html::text(help::TEMPLATEUNIQUEMATCHES),
        Some("small-cell"),
        "",
    );
    if display_area {
        html.tag_with_help(
            "th",
            "Unique Area",
            &Html::text(help::TEMPLATEUNIQUEAREA),
            Some("small-cell"),
            "",
        );
    }
    html.close("tr");
    html.open("tr", "");
    html.oac(
        "td",
        "class='center'",
        &fmt_g_int(template.sequence.len() as i64, 4),
    );
    html.oac(
        "td",
        "class='center'",
        &fmt_g_int(template.score() as i64, 4),
    );
    html.oac(
        "td",
        "class='center'",
        &fmt_g_int(template.matches.len() as i64, 4),
    );
    if display_area {
        html.oac("td", "class='center'", &fmt_g(template.total_area, 4));
    }
    html.oac(
        "td",
        "class='center'",
        &fmt_g_int(template.unique_score() as i64, 4),
    );
    html.oac(
        "td",
        "class='center'",
        &fmt_g_int(template.unique_matches as i64, 4),
    );
    if display_area {
        html.oac(
            "td",
            "class='center'",
            &fmt_g(template.total_unique_area, 4),
        );
    }
    html.close("tr");
    html.close("table");
    html.add(&based);
    html.add(&alignment);
    html.tag_with_help(
        "h2",
        "Template Sequence",
        &Html::text(if template.recombination.is_some() {
            help::RECOMBINEDSEQUENCE
        } else {
            help::TEMPLATESEQUENCE
        }),
        None,
        "",
    );
    html.oac(
        "p",
        "class='aside-seq'",
        &String::from_utf8_lossy(&template.sequence),
    );
    if aside == AsideType::Template {
        html.add(&read_meta_html(&template.meta, ctx.area_range));
    }
    html.close("div");
    html
}

fn create_recombination_order(template: &Template, location: &[String], assets: &str) -> Html {
    let mut based = Html::new();
    if let Some(metas) = &template.recombination_meta {
        let mut order = Html::new();
        for (i, m) in metas.iter().enumerate() {
            if i != 0 {
                order.content(" → ");
            }
            order.add(&aside_link_html(
                m,
                AsideType::Template,
                assets,
                location,
                "",
            ));
        }
        based.oac("h2", "", "Order");
        based.oac_html("p", "", &order);
    }
    based
}

fn create_annotated_sequence(ctx: &Ctx, template: &Template, annotated: &[Annotation]) -> Html {
    let m = ctx.align_consensus(template);
    let gap = (template.parent.alphabet.gap_char as char).to_string();
    let mut columns: Vec<(String, String, String, Annotation)> = Vec::new();
    let (mut pos_a, mut pos_b) = (m.start_a, m.start_b);
    for piece in &m.path {
        let a = String::from_utf8_lossy(&m.read_a.seq()[pos_a..pos_a + piece.step_a as usize])
            .to_string();
        let b = String::from_utf8_lossy(&m.read_b.seq()[pos_b..pos_b + piece.step_b as usize])
            .to_string();
        if !(a.is_empty() && b == "X") {
            columns.push((
                if a.is_empty() { gap.clone() } else { a.clone() },
                if b.is_empty() { gap.clone() } else { b.clone() },
                if a == b {
                    NBSP.to_string().repeat(piece.step_a as usize)
                } else {
                    b.clone()
                },
                if pos_b >= annotated.len() {
                    Annotation::None
                } else {
                    annotated[pos_b]
                },
            ));
        }
        pos_a += piece.step_a as usize;
        pos_b += piece.step_b as usize;
    }
    let mut html = Html::new();
    html.open("div", "class='annotated-consensus-sequence'");
    html.raw(&tag_with_help_str(
        "h2",
        "Annotated Consensus Sequence",
        help::ANNOTATEDCONSENSUSSEQUENCE,
        None,
        "",
    ));
    html.raw(&copy_data_str("Annotated Consensus Sequence (TXT)", None));
    html.open("div", "class='annotated'");
    html.open("div", "class='names'");
    html.oac("span", "", "Consensus");
    html.oac("span", "", "Template");
    html.close("div");
    let mut present: Vec<Annotation> = Vec::new();
    for c in &columns {
        if c.0 == "X" && (c.1 == gap || c.1 == "X") {
            continue;
        }
        html.open("div", &format!("class='{}'", annotation_name(c.3)));
        if c.3.is_any_cdr() && !present.contains(&c.3) {
            present.push(c.3);
            html.oac("span", "class='title'", annotation_name(c.3));
        }
        html.oac("span", "", &c.1);
        html.oac("span", "", &c.0);
        html.oac("span", "class='dif'", &c.2);
        html.close("div");
    }
    html.close("div");
    if present.len() > 1 {
        html.open("div", "class='annotated legend'");
        html.oac("p", "class='names'", "Legend");
        html.oac("span", "class='CDR'", "CDR");
        html.oac("span", "class='Conserved'", "Conserved");
        html.oac(
            "span",
            "class='Glycosylationsite'",
            "Possible glycosylation site",
        );
        html.close("div");
    }
    html.open("textarea", "class='graph-data hidden' aria-hidden='true'");
    let (mut c, mut g, mut d) = (String::new(), String::new(), String::new());
    for col in &columns {
        c.push_str(&col.1);
        g.push_str(&col.0);
        d.push_str(&col.2);
    }
    html.content(&format!(
        "Consensus  {}\nTemplate   {}\nDifference {}",
        c, g, d
    ));
    html.close("textarea");
    html.close("div");
    html
}

fn sum(v: &[usize]) -> usize {
    v.iter().sum()
}

fn create_template_alignment(
    template: &Template,
    location: &[String],
    assets: &str,
    display_area: bool,
    annotation: &[Annotation],
    ambiguous: &[AmbiguityNode],
) -> (Html, Vec<usize>) {
    let mut html = Html::new();
    let gaps = template.gaps();
    if template.matches.is_empty() {
        return (html, gaps);
    }
    html.open("div", "class='alignment'");
    html.tag_with_help(
        "h2",
        "Alignment",
        &Html::text(help::READSALIGNMENT),
        None,
        "",
    );
    html.copy_data(
        "Reads Alignment (FASTA)",
        Some(&Html::text(help::READSALIGNMENTDATA)),
    );
    let mut data = String::new();
    let consensus = template.consensus_flat();
    let mut local: Vec<&Alignment> = template.matches.iter().collect();
    dotnet_sort(&mut local, |a, b| b.len_a.cmp(&a.len_a));
    let max_start_insertion = local.iter().fold(0usize, |acc, m| {
        acc.max(if m.start_a == 1 {
            m.path
                .iter()
                .take_while(|p| p.step_a == 0)
                .map(|p| p.step_b as usize)
                .sum()
        } else {
            0
        })
    });
    let total_length = max_start_insertion + sum(&gaps) + template.sequence.len() + 1;
    data.push_str(&format!(
        ">{} template\n{}{}\r\n",
        template.meta.escaped_identifier,
        ".".repeat(max_start_insertion),
        String::from_utf8_lossy(&consensus).replace(GAP_CHAR, ".")
    ));

    // DisplayTemplateWithGaps (linked lists replaced by vectors with cursors)
    let mut sequence: Vec<String> = template
        .sequence
        .iter()
        .map(|c| (*c as char).to_string())
        .collect();
    let mut ann: Vec<Annotation> = annotation.to_vec();
    let (mut node, mut an) = (0usize, 0usize);
    for pos in 0..template.sequence.len() {
        if gaps[pos] != 0 {
            let mut current = ann[an];
            if (pos > 0 && ann[an - 1] == Annotation::None) || ann[an] == Annotation::None {
                current = Annotation::None;
            } else if pos > 0 && ann[an - 1] != ann[an] {
                current = Annotation::None;
            }
            for _ in 0..gaps[pos] {
                ann.insert(an, current);
                an += 1;
            }
            sequence.insert(node, GAP_CHAR.to_string().repeat(gaps[pos]));
            node += 1;
        }
        node += 1;
        if an + 1 >= ann.len() {
            ann.push(Annotation::None);
        }
        an += 1;
    }
    let template_sequence: String = sequence.concat();
    let annotated_sequence = ann;

    let mut numbering = String::new();
    let mut last_size = 1usize;
    const BLOCK: usize = 10;
    let mut i = BLOCK;
    while (i as i64) < gaps.len() as i64 - BLOCK as i64 {
        let s = i.to_string();
        numbering.push_str(
            &NBSP
                .to_string()
                .repeat(BLOCK - last_size + sum(&gaps[i - BLOCK..i])),
        );
        numbering.push_str(&s);
        last_size = s.len();
        i += BLOCK;
    }

    html.open("div", "class='buttons'");
    if annotated_sequence.iter().any(|a| a.is_any_cdr()) {
        html.oac(
            "button",
            "onclick='ToggleCDRReads()'",
            "Only show CDR reads",
        );
    }
    html.oac(
        "button",
        "onclick='ToggleAlignmentComic()'",
        "Show as comic",
    );
    html.close("div");
    html.open("div", "class='alignment-wrapper'");
    html.open(
        "div",
        &format!(
            "class='alignment-body' style='grid-template-columns:repeat({}, 1ch);{}'",
            total_length,
            template_alignment_annotation(&annotated_sequence)
        ),
    );
    html.oac("div", "class='numbering'", &numbering);
    html.oac(
        "div",
        "class='template'",
        &format!(
            "{}{}",
            NBSP.to_string().repeat(max_start_insertion),
            template_sequence
        ),
    );
    for m in &local {
        create_single_read_alignment(
            m,
            template.parent.alphabet.swap,
            location,
            assets,
            &mut html,
            &gaps,
            &mut data,
            max_start_insertion,
            total_length,
            &annotated_sequence,
            ambiguous,
        );
    }
    html.close("div");
    html.close("div");
    html.open("div", "id='index-menus'");
    for m in &template.matches {
        html.add(&alignment_details(m, template, display_area));
    }
    html.close("div");
    html.oac(
        "textarea",
        "class='graph-data hidden' aria-hidden='true'",
        &data,
    );
    html.close("div");
    (html, gaps)
}

#[allow(clippy::too_many_arguments)]
fn create_single_read_alignment(
    m: &Alignment,
    swap: i32,
    location: &[String],
    assets: &str,
    html: &mut Html,
    gaps: &[usize],
    data: &mut String,
    max_start_insertion: usize,
    total_length: usize,
    annotated: &[Annotation],
    ambiguous: &[AmbiguityNode],
) {
    let mut classes: Vec<String> = Vec::new();
    if m.unique {
        classes.push("unique".to_string());
    }
    for i in 0..m.len_a {
        if annotated[m.start_a + i].is_any_cdr() {
            classes.push("cdr".to_string());
            break;
        }
    }
    for a in ambiguous {
        if a.supporting_reads.contains(&m.read_b.identifier) {
            classes.push(format!("a{}", a.position));
        }
    }
    let cs = classes.join(" ");
    let cs = if cs.is_empty() {
        String::new()
    } else {
        format!("class='{}' ", cs)
    };
    let len_start: usize = m
        .path
        .iter()
        .take_while(|p| p.step_a == 0)
        .map(|p| p.step_b as usize)
        .sum();
    let len_end: usize = m
        .path
        .iter()
        .rev()
        .take_while(|p| p.step_a == 0)
        .map(|p| p.step_b as usize)
        .sum();
    let start = (1 + m.start_a as i64 + sum(&gaps[..m.start_a + 1]) as i64 - len_start as i64
        + max_start_insertion as i64)
        .max(1);
    let end = start
        + m.len_a as i64
        + sum(&gaps[m.start_a..m.start_a + m.len_a]) as i64
        + 1
        + len_start as i64
        + len_end as i64;
    html.open(
        "a",
        &format!(
            "{}id='aligned-{}' href='{}' target='_blank' style='grid-column:{} / {};' onmouseover='AlignmentDetails(\"{}\")' onmouseout='AlignmentDetailsClear()'",
            cs,
            aside_identifier(&m.read_b, false),
            aside_raw_link(&m.read_b, AsideType::Read, assets, location),
            start,
            end,
            m.read_b.escaped_identifier
        ),
    );
    let (mut pos_a, mut pos_b) = (m.start_a, m.start_b);
    let mut inserted: i64 = 0;
    let mut seq = String::new();
    let b = m.read_b.seq();
    for piece in &m.path {
        let (sa, sb) = (piece.step_a as usize, piece.step_b as usize);
        let content: Vec<char> = b[pos_b..pos_b + sb].iter().map(|c| *c as char).collect();
        let content_s: String = content.iter().collect();
        let mut total_gaps: i64 = if sa == 0 {
            0
        } else {
            sum(&gaps[pos_a..pos_a + sa]) as i64
        };
        let pgc = if pos_a == m.start_a { NBSP } else { GAP_CHAR };
        let rep = |c: char, n: i64| c.to_string().repeat(n.max(0) as usize);
        if sa == sb && sa > 1 && swap != 0 && piece.local_score as i32 == sa as i32 * swap {
            if inserted > total_gaps {
                inserted = total_gaps;
            }
            let already = gaps[pos_a] as i64;
            if pos_a != m.start_a && gaps[pos_a] > 0 {
                html.oac(
                    "span",
                    "class='template-gap'",
                    &rep(pgc, gaps[pos_a] as i64),
                );
                seq.push_str(&rep(pgc, gaps[pos_a] as i64));
            }
            let insert_size = sb as i64 + total_gaps - inserted - already;
            let template_size = sa as i64 + total_gaps - already;
            html.open(
                "span",
                &format!(
                    "class='swap' style='--i:{};--w:{};'",
                    insert_size, template_size
                ),
            );
            for i in 0..sa {
                if i != 0 {
                    html.content(&rep(GAP_CHAR, gaps[pos_a + i] as i64));
                    seq.push_str(&rep(GAP_CHAR, gaps[pos_a + i] as i64));
                }
                html.content(&content[i].to_string());
                seq.push(content[i]);
            }
            html.close("span");
            inserted = 0;
        } else if sa == 0 {
            if pos_a == 0 && pos_b == 0 {
                let n = (gaps[pos_a] as i64 - len_start as i64).max(0);
                html.content(&rep(NBSP, n));
                seq.push_str(&rep(NBSP, n));
                inserted += n;
            }
            if pos_a == m.start_a {
                html.open("span", "class='insertion'");
            }
            html.content(&content_s);
            if pos_a == m.start_a {
                html.close("span");
            }
            seq.push_str(&content_s);
            inserted += sb as i64;
        } else if sb == 0 {
            if inserted > total_gaps {
                inserted = total_gaps;
            }
            if total_gaps - inserted > 0 {
                html.oac(
                    "span",
                    "class='template-gap'",
                    &rep(pgc, total_gaps - inserted),
                );
            }
            html.content(&rep(pgc, sa as i64));
            seq.push_str(&rep(pgc, sa as i64 + total_gaps - inserted));
            inserted = 0;
        } else if sa != sb {
            if inserted > total_gaps {
                inserted = total_gaps;
            }
            if pos_a == m.start_a {
                total_gaps -= gaps[pos_a] as i64;
            }
            let already = gaps[pos_a] as i64;
            if total_gaps - inserted > 0 {
                html.oac(
                    "span",
                    "class='template-gap'",
                    &rep(pgc, total_gaps - inserted),
                );
            }
            html.oac(
                "span",
                &format!(
                    "style='--i:{};--w:{};'",
                    sb,
                    sa as i64 + total_gaps - already
                ),
                &content_s,
            );
            seq.push_str(&format!("{}{}", rep(pgc, already), content_s));
            inserted = 0;
        } else {
            if inserted > total_gaps {
                inserted = total_gaps;
            }
            if pos_a != m.start_a && total_gaps - inserted > 0 {
                html.oac(
                    "span",
                    "class='template-gap'",
                    &rep(pgc, total_gaps - inserted),
                );
                seq.push_str(&rep(GAP_CHAR, total_gaps - inserted));
            }
            html.content(&content_s);
            seq.push_str(&content_s);
            inserted = 0;
        }
        pos_a += sa;
        pos_b += sb;
    }
    html.close("a");
    data.push_str(&format!(
        ">{} score:{} alignment:{} unique:{}\n{}{}{}\r\n",
        m.read_b.escaped_identifier,
        m.score,
        m.very_short_path(),
        fmt_bool(m.unique),
        "~".repeat(start.max(0) as usize),
        seq.replace(GAP_CHAR, "."),
        "~".repeat((total_length as i64 - end).max(0) as usize)
    ));
}

fn template_alignment_annotation(annotated: &[Annotation]) -> String {
    let color = |t: Annotation| {
        if t.is_any_cdr() {
            "var(--color-secondary-o)"
        } else if t == Annotation::Conserved {
            "var(--color-tertiary-o)"
        } else {
            "var(--color-primary-o)"
        }
    };
    let mut grouped: Vec<(Annotation, u32)> = vec![(annotated[0], 1)];
    for a in &annotated[1..] {
        let last = grouped.len() - 1;
        if *a == grouped[last].0 {
            grouped[last].1 += 1;
        } else {
            grouped.push((*a, 1));
        }
    }
    let (mut o1, mut o2, mut o3) = (
        "background-image:".to_string(),
        "background-size:".to_string(),
        "background-position:".to_string(),
    );
    let mut len = 0u32;
    for (a, n) in grouped {
        if a != Annotation::None {
            o1.push_str(&format!(
                "linear-gradient(to right, {}, {}),",
                color(a),
                color(a)
            ));
            o2.push_str(&format!("{}ch 100%,", n));
            o3.push_str(&format!("{}ch,", len));
        }
        len += n;
    }
    o1.push_str("linear-gradient(to right, var(--color-primary-o), var(--color-primary-o))");
    o2.push_str("1ch 100%");
    o3.push_str("var(--highlight-pos)");
    format!("{};{};{};background-repeat:no-repeat;", o1, o2, o3)
}

fn alignment_details(m: &Alignment, template: &Template, display_area: bool) -> Html {
    let ty = "Read";
    let mut html = Html::new();
    let row = |html: &mut Html, name: &str, content: &str| {
        html.open("tr", "");
        html.oac("td", "", name);
        html.oac("td", "", content);
        html.close("tr");
    };
    let row_html = |html: &mut Html, name: &str, header: &str, content: &Html| {
        html.open("tr", "");
        html.oac("td", "", name);
        html.oac_html("td", header, content);
        html.close("tr");
    };
    html.open(
        "div",
        &format!(
            "class='alignment-details' id='alignment-details-{}'",
            m.read_b.escaped_identifier
        ),
    );
    html.oac("h4", "", &m.read_b.identifier);
    html.open("table", "");
    row(&mut html, "Type", ty);
    row(&mut html, "Score", &m.score.to_string());
    if display_area {
        row(&mut html, "Total area", &fmt_g(m.read_b.total_area, 4));
    }
    row(&mut html, "Start on Template", &m.start_a.to_string());
    row(&mut html, "Length on Template", &m.len_a.to_string());
    row(
        &mut html,
        &format!("Start on {}", ty),
        &m.start_b.to_string(),
    );
    row(
        &mut html,
        &format!("Length of {}", ty),
        &m.len_b.to_string(),
    );
    if template.forced_on_single_template {
        row(&mut html, "Unique", if m.unique { "Yes" } else { "No" });
    }
    if let crate::read::ReadKind::Peaks(p) = &m.read_b.kind {
        row(&mut html, "Peaks ALC", &p.de_novo_score.to_string());
    }
    let ps = &m.read_b.sequence.positional_score;
    if !ps.is_empty() {
        row_html(
            &mut html,
            "Positional Score",
            "class='doc-plot'",
            &bargraph(
                &annotate_doc_data(&ps[m.start_b..m.start_b + m.len_b], m.start_b, true),
                None,
                None,
                None,
                2,
                None,
                None,
            ),
        );
    }
    row_html(
        &mut html,
        "Alignment graphic",
        "class='sequence-match-graphic'",
        &sequence_match_graphic(m, template.parent.alphabet.swap),
    );
    html.close("table");
    html.close("div");
    html
}

fn sequence_match_graphic(m: &Alignment, swap: i32) -> Html {
    let mut html = Html::new();
    for p in &m.path {
        let id = if p.step_a == 0 {
            "gap-in-template"
        } else if p.step_b == 0 {
            "gap-in-query"
        } else if p.step_a != p.step_b {
            "set"
        } else if swap != 0 && p.local_score as i32 == p.step_a as i32 * swap {
            "swap"
        } else {
            "match"
        };
        html.oac(
            "span",
            &format!(
                "class='{}' style='flex-grow:{}'",
                id,
                p.step_a.max(p.step_b)
            ),
            "",
        );
    }
    html
}

/// Aside version of `SequenceConsensusOverview(template, title, help)`
fn template_consensus_overview(
    template: &Template,
    annotation: &[Annotation],
    ambiguous: &[AmbiguityNode],
) -> Html {
    let combined = template.combined_sequence();
    let mut diversity: Vec<IndexMap<(String, usize), f64>> = Vec::new();
    for pos in combined.iter() {
        let items: IndexMap<(String, usize), f64> = pos
            .amino_acids
            .iter()
            .map(|(k, v)| {
                (
                    (String::from_utf8_lossy(&k.sequence).to_string(), k.length),
                    *v,
                )
            })
            .collect();
        if !(items.len() == 1 && items.keys().all(|k| k.0.is_empty())) {
            diversity.push(items);
        }
        // `item.Key == (IGap)new None()` is a reference comparison (always false): None maps to ("", 0)
        let mut max: (Option<&GapKey>, i32) = (None, -1);
        let mut gaps: IndexMap<(String, usize), f64> = IndexMap::new();
        for (k, v) in &pos.gaps {
            let text = match k {
                GapKey::None => String::new(),
                GapKey::Gap(s) => String::from_utf8_lossy(s).to_string(),
            };
            let len = text.chars().count();
            if v.0 > max.1 {
                max = (Some(k), v.0);
            }
            gaps.insert((text, len), v.0 as f64);
        }
        if max.1 >= 1 && matches!(max.0, Some(GapKey::Gap(_))) {
            diversity.push(gaps);
        }
    }
    let positions: Vec<usize> = ambiguous.iter().map(|a| a.position).collect();
    let gaps = template.gaps();
    sequence_consensus_overview(
        &diversity,
        Some("Sequence Consensus Overview"),
        Some(&Html::tag("p", help::SEQUENCECONSENSUSOVERVIEW)),
        Some(annotation),
        Some(&positions),
        Some(&gaps),
    )
}

fn sequence_ambiguity_overview(
    ambiguous: &[AmbiguityNode],
    gaps: &[usize],
    threshold: f64,
) -> Html {
    let mut html = Html::new();
    html.open("div", "class='ambiguity-overview'");
    html.tag_with_help(
        "h2",
        "Variant Graph",
        &Html::text(&help::AMBIGUITYOVERVIEW.replace("{threshold}", &fmt_p(threshold, 0))),
        None,
        "",
    );
    if ambiguous.is_empty() || ambiguous.iter().all(|n| n.support.is_empty()) {
        html.oac("i", "", "No ambiguous positions for analysis.");
        html.close("div");
        return html;
    }
    let max_support = ambiguous
        .iter()
        .flat_map(|n| n.support.values().cloned())
        .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a });
    let mut placed: Vec<Vec<(u8, f64)>> = vec![Vec::new(); ambiguous.len()];
    let update = |placed: &mut Vec<Vec<(u8, f64)>>, i: usize, key: u8, value: f64| match placed[i]
        .iter()
        .position(|p| p.0 == key)
    {
        None => placed[i].push((key, value)),
        Some(p) => placed[i][p].1 += value,
    };
    for i in 0..ambiguous.len() - 1 {
        for ((a, b), v) in &ambiguous[i].support {
            update(&mut placed, i, *a, *v);
            update(&mut placed, i + 1, *b, *v);
        }
    }
    for p in placed.iter_mut() {
        dotnet_sort(p, |a, b| cmp_f64(b.1, a.1));
    }
    let max_nodes = placed.iter().map(|n| n.len()).max().unwrap();
    let (width_option, height_option, pad, text_pad, clearing, bar_size) =
        (80i64, 20i64, 10i64, 12i64, 2i64, 5i64);
    let w = (placed.len() as i64 - 1) * width_option + width_option / 2 + pad * 2;
    let h = (max_nodes as i64 + 1) * height_option + pad;
    let mut svg = Html::new();
    svg.open(
        "svg",
        &format!("viewBox='0 0 {} {}' width='{}px' height='{}px'", w, h, w, h),
    );
    let mut max_higher = 0.0f64;
    for node_pos in 0..placed.len() {
        let position = ambiguous[node_pos].position;
        let g: usize = gaps.iter().take(position + 1).sum();
        let x = pad + node_pos as i64 * width_option;
        svg.oac(
            "rect",
            &format!(
                "class='node a{}' onclick='HighlightAmbiguous(\"a{}\", {})' x='{}px' y='{}px' width='{}px' height='{}px'",
                position,
                position,
                g + position,
                x - clearing,
                clearing,
                width_option,
                h - clearing * 2
            ),
            "",
        );
        svg.oac(
            "text",
            &format!("x='{}px' y='{}px' class='position'", x, height_option),
            &(position + 1).to_string(),
        );
        let max_local = if !ambiguous[node_pos].support.is_empty() {
            ambiguous[node_pos]
                .support
                .values()
                .cloned()
                .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a })
        } else {
            0.0
        };
        for (option_pos, (aa, _)) in placed[node_pos].iter().enumerate() {
            let (back, fore) = ambiguous[node_pos]
                .support_trees
                .get(aa)
                .expect("The given key was not present in the dictionary.");
            let support = total_intensity(back) + total_intensity(fore);
            max_higher = max_higher.max(support);
            let c = (*aa as char).to_string();
            svg.oac(
                "rect",
                &format!(
                    "x='{}px' y='{}px' width='{}px' height='{}px' class='support-bar' style='--support:{}'",
                    x + text_pad,
                    (option_pos as i64 + 2) * height_option,
                    bar_size,
                    text_pad,
                    fmt_f64(support)
                ),
                &c,
            );
            svg.oac(
                "text",
                &format!(
                    "x='{}px' y='{}px' class='option'",
                    x,
                    (option_pos as i64 + 2) * height_option
                ),
                &c,
            );
        }
        for ((a, b), v) in &ambiguous[node_pos].support {
            let y1 = placed[node_pos]
                .iter()
                .position(|p| p.0 == *a)
                .map_or(-1, |p| p as i64);
            let y2 = placed[node_pos + 1]
                .iter()
                .position(|p| p.0 == *b)
                .map_or(-1, |p| p as i64);
            svg.oac(
                "line",
                &format!(
                    "x1={}px y1={}px x2={}px y2={}px class='support-arrow' style='--support-global:{};--support-local:{}'",
                    x + text_pad + bar_size + clearing,
                    (y1 + 2) * height_option - text_pad / 2,
                    pad + (node_pos as i64 + 1) * width_option - clearing,
                    (y2 + 2) * height_option - text_pad / 2,
                    fmt_f64(v / max_support),
                    fmt_f64(v / max_local)
                ),
                "",
            );
        }
    }
    svg.oac(
        "line",
        &format!(
            "x1='0px' y1='{}px' x2='{}px' y2='{}px' class='baseline'",
            height_option + clearing * 2,
            w,
            height_option + clearing * 2
        ),
        "",
    );
    svg.close("svg");

    html.oac("p", "", "Determine stroke width:");
    html.empty("input", "type='checkbox' id='ambiguity-stroke-selector'");
    html.open("label", "for='ambiguity-stroke-selector'");
    html.oac("span", "", "Local");
    html.oac("span", "", "Global");
    html.close("label");
    html.open(
        "div",
        &format!(
            "id='ambiguity-wrapper' style='--max-support:{}'",
            fmt_f64(max_higher)
        ),
    );
    html.add(&svg);
    html.close("div");
    html.open("div", "class='higher-order-graphs'");
    html.tag_with_help(
        "h2",
        "Higher Order Variant Graph",
        &Html::text(help::HIGHERORDERAMBIGUITYGRAPH),
        None,
        "",
    );
    for (ap, position) in ambiguous.iter().enumerate() {
        let graphs: Vec<(Html, usize, u8)> = position
            .support_trees
            .values()
            .map(|(back, fore)| {
                let (g, bl) = render_ambiguity_tree(back, fore);
                (g, bl, fore.borrow().variant)
            })
            .collect();
        let max_bl = graphs.iter().map(|g| g.1).max().unwrap_or(0);
        html.open(
            "div",
            &format!(
                "class='position a{}' style='--max-backward-length:{};'",
                position.position, max_bl
            ),
        );
        if graphs.is_empty() {
            html.oac("p", "class='error'", "No higher order graphs found.");
            html.close("div");
            continue;
        }
        let mut order: Vec<(u8, f64)> = graphs.iter().map(|g| (g.2, 0.0)).collect();
        if !position.support.is_empty() {
            order.extend(position.support.iter().map(|((a, _), v)| (*a, *v)));
        }
        if ap > 0 {
            order.extend(ambiguous[ap - 1].support.iter().map(|((_, b), v)| (*b, *v)));
        }
        let mut grouped: IndexMap<u8, f64> = IndexMap::new();
        for (k, v) in order {
            *grouped.entry(k).or_insert(0.0) += v;
        }
        let mut sorted: Vec<(u8, f64)> = grouped.into_iter().collect();
        dotnet_sort(&mut sorted, |a, b| cmp_f64(b.1, a.1));
        let local_max = sorted
            .iter()
            .map(|s| s.1)
            .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a })
            .max(1.0);
        html.oac("p", "class='title'", "1st order support");
        html.oac("p", "class='title'", "Higher order graph");
        for (variant, v) in &sorted {
            let g = graphs
                .iter()
                .find(|g| g.2 == *variant)
                .expect("Object reference not set to an instance of an object.");
            html.oac(
                "div",
                &format!("class='bar' style='width:{}'", fmt_p(v / local_max, 3)),
                "",
            );
            html.add(&g.0);
        }
        html.close("div");
    }
    html.close("div");
    html.close("div");
    html
}

fn render_ambiguity_tree(back: &NodeRef, fore: &NodeRef) -> (Html, usize) {
    fn get_levels(root: &NodeRef) -> Vec<Vec<NodeRef>> {
        let mut levels: Vec<Vec<(NodeRef, f64)>> =
            vec![vec![(root.clone(), total_intensity(root))]];
        let mut stack: Vec<(usize, NodeRef)> = vec![(0, root.clone())];
        let mut placed: Vec<*const std::cell::RefCell<crate::ambiguity::TreeNode>> = Vec::new();
        while let Some((level, node)) = stack.pop() {
            let children: Vec<NodeRef> = node
                .borrow()
                .connections
                .iter()
                .map(|c| c.1.clone())
                .collect();
            for child in children {
                if placed.contains(&Rc::as_ptr(&child)) {
                    continue;
                }
                placed.push(Rc::as_ptr(&child));
                while levels.len() < level + 2 {
                    levels.push(Vec::new());
                }
                stack.push((level + 1, child.clone()));
                levels[level + 1].push((
                    child.clone(),
                    total_intensity(&node) + total_intensity(&child),
                ));
            }
        }
        for level in levels.iter_mut() {
            dotnet_sort(level, |a, b| cmp_f64(b.1, a.1));
        }
        levels
            .into_iter()
            .map(|l| l.into_iter().map(|n| n.0).collect())
            .collect()
    }
    let mut backward = get_levels(back);
    let forward = get_levels(fore);
    backward.reverse();
    let levels: Vec<Vec<NodeRef>> = backward
        .iter()
        .cloned()
        .chain(forward.iter().skip(1).cloned())
        .collect();
    let (item_width, item_height, padding, clearing) = (80i64, 20i64, 10i64, 2i64);
    let max_options = levels.iter().map(|l| l.len()).max().unwrap() as i64;
    let w = (levels.len() as i64 - 1) * item_width + padding * 2;
    let h = max_options * item_height + padding;
    let max_intensity = levels
        .iter()
        .map(|l| {
            l.iter()
                .map(|n| {
                    let n = n.borrow();
                    if n.connections.is_empty() {
                        0.0
                    } else {
                        n.connections
                            .iter()
                            .map(|c| c.0)
                            .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a })
                    }
                })
                .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a })
        })
        .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a });
    let mut svg = Html::new();
    svg.open(
        "svg",
        &format!(
            "viewBox='0 0 {} {}' width='{}px' height='{}px' style='--backward-length:{};'",
            w,
            h,
            w,
            h,
            backward.len()
        ),
    );
    let mut position: HashMap<*const std::cell::RefCell<crate::ambiguity::TreeNode>, (i64, i64)> =
        HashMap::new();
    for (level, nodes) in levels.iter().enumerate() {
        let vertical_padding = max_options - nodes.len() as i64;
        for (i, node) in nodes.iter().enumerate() {
            let x = level as i64 * item_width;
            let y =
                i as i64 * item_height + padding + padding / 2 + vertical_padding * item_height / 2;
            position.entry(Rc::as_ptr(node)).or_insert((x, y));
            let mut classes = "";
            if Rc::ptr_eq(node, back) {
                classes = " root";
                assert!(
                    position.insert(Rc::as_ptr(fore), (x, y)).is_none(),
                    "An item with the same key has already been added."
                );
                svg.oac(
                    "rect",
                    &format!(
                        "class='root' x='{}px' y='{}px' width='{}px' height='{}px'",
                        x - clearing * 2,
                        y - padding - padding / 2,
                        item_height,
                        item_height
                    ),
                    "",
                );
            }
            svg.oac(
                "text",
                &format!("class='option{}' x='{}px' y='{}px'", classes, x, y),
                &(node.borrow().variant as char).to_string(),
            );
        }
    }
    for level in levels.iter().chain(forward.iter().take(1)) {
        for node in level {
            let n = node.borrow();
            for (intensity, next) in &n.connections {
                let mut p1 = *position
                    .get(&Rc::as_ptr(node))
                    .expect("The given key was not present in the dictionary.");
                let mut p2 = *position
                    .get(&Rc::as_ptr(next))
                    .expect("The given key was not present in the dictionary.");
                if p2.0 < p1.0 {
                    std::mem::swap(&mut p1, &mut p2);
                }
                svg.oac(
                    "line",
                    &format!(
                        "class='support-arrow' x1='{}px' y1='{}px' x2='{}px' y2='{}px' style='stroke-width:{}px'",
                        p1.0 + padding + clearing,
                        p1.1 - padding / 2,
                        p2.0 - clearing,
                        p2.1 - padding / 2,
                        fmt_f64(intensity / max_intensity * 10.0)
                    ),
                    "",
                );
            }
        }
    }
    svg.close("svg");
    (svg, backward.len())
}

/// Templates of a segment as references (helper for the report).
pub fn refs(seg: &Segment) -> Vec<&Template> {
    seg.templates.iter().collect()
}

/// Arc helper
pub fn arc_ptr(r: &Arc<Read>) -> *const Read {
    Arc::as_ptr(r)
}
