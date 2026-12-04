//! Port of `Reporting/HTMLReport/Tables.cs` (`HTMLTables`).

use std::cmp::Ordering;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
use std::sync::Arc;

use indexmap::{IndexMap, IndexSet};

use super::builder::Html;
use super::common::{aside_identifier, aside_link_html, AsideType};
use super::graphs::{
    annotation_name, bargraph, density_curve, grouped_bargraph, grouped_point_graph, render_tree,
};
use super::help;
use crate::helper::{cmp_f64, dotnet_sort, fmt_f64, fmt_g, fmt_g_int, fmt_p, Annotation};
use crate::read::Read;
use crate::template::Template;
use crate::tree::{NodeData, Tree};

/// (MaxScore, TotalScore, UniqueMaxScore, UniqueTotalScore, Num, Matches, UniqueMatches, Area, UniqueArea)
type TypeData = (f64, f64, f64, f64, i32, i32, i32, f64, f64);

pub static TABLE_COUNTER: AtomicUsize = AtomicUsize::new(0);

/// Culture sensitive (ICU root) string order for the characters used in sequences: punctuation before
/// symbols before digits before letters, letters case insensitive at the primary level.
pub fn culture_cmp(a: &str, b: &str) -> Ordering {
    fn weight(c: char) -> (u32, u32) {
        match c {
            '.' => (1, 0),
            '~' => (2, 0),
            '0'..='9' => (10, c as u32),
            c if c.is_alphabetic() => (100, c.to_ascii_uppercase() as u32),
            c => (5, c as u32),
        }
    }
    let wa: Vec<(u32, u32)> = a.chars().map(weight).collect();
    let wb: Vec<(u32, u32)> = b.chars().map(weight).collect();
    wa.cmp(&wb).then_with(|| a.cmp(b))
}

/// `CreateReadsTable(reads, assets)`
pub fn create_reads_table(reads: &[Arc<Read>], assets: &str) -> Html {
    let mut html = Html::new();
    html.open("div", "class='table-header-reads'");
    html.add(&density_curve(
        reads.iter().map(|r| r.seq().len() as f64).collect(),
        &Html::text("Length distribution"),
    ));
    html.close("div");
    html.open("table", "id='reads-table' class='wide-table'");
    html.open("tr", "");
    html.oac(
        "th",
        "onclick='sortTable(\"reads-table\", 0, \"string\")' class='small-cell'",
        "Identifier",
    );
    html.oac(
        "th",
        "onclick='sortTable(\"reads-table\", 1, \"string\")'",
        "Combined IDs",
    );
    html.oac(
        "th",
        "onclick='sortTable(\"reads-table\", 2, \"string\")'",
        "Sequence",
    );
    html.oac(
        "th",
        "onclick='sortTable(\"reads-table\", 3, \"number\")' class='small-cell'",
        "Sequence Length",
    );
    html.close("tr");
    for r in reads {
        let id = aside_identifier(r, false);
        html.open("tr", &format!("id='reads-{}'", id));
        html.oac_html(
            "td",
            "class='center'",
            &aside_link_html(r, AsideType::Read, assets, &[], ""),
        );
        html.open("td", "");
        if let crate::read::ReadKind::Combined { children } = &r.kind {
            for c in children {
                html.add(&aside_link_html(c, AsideType::Read, assets, &[], ""));
            }
        }
        html.close("td");
        html.oac("td", "class='seq'", &String::from_utf8_lossy(r.seq()));
        html.oac("td", "class='center'", &r.seq().len().to_string());
        html.close("tr");
    }
    html.close("table");
    html
}

/// `CreateSegmentTable(name, templates, tree, type, assets, total_reads, total_area, header)`.
/// `templates` must already be sorted (the C# sorts the list in place at the start).
#[allow(clippy::too_many_arguments)]
pub fn create_segment_table(
    name: &str,
    templates: &[&Template],
    tree: Option<&Tree<NodeData>>,
    aside: AsideType,
    assets: &str,
    total_reads: usize,
    total_area: f64,
    header: bool,
    table_number: usize,
    annotation_of: &dyn Fn(&Template) -> Vec<Annotation>,
) -> Html {
    let mut html = Html::new();
    let display_unique = templates.iter().any(|t| t.forced_on_single_template);
    let display_order = templates.iter().any(|t| t.recombination.is_some());
    let display_area = templates
        .iter()
        .any(|t| t.total_area > 0.0 || t.total_unique_area > 0.0);
    let order_factor = if display_order { 1 } else { 0 };
    let table_id = format!("table-{}", table_number);
    let _ = order_factor;

    if header {
        html.add(&table_header(
            templates,
            total_reads,
            total_area,
            aside,
            assets,
            display_area,
        ));
    }
    if let Some(tree) = tree {
        html.collapsible(
            &format!("{}-tree", name),
            &Html::text("Tree"),
            &render_tree(
                &format!("tree-{}", table_number),
                tree,
                templates,
                aside,
                assets,
                display_area,
            ),
            true,
        );
    }

    // `TagWithHelp` drops a non blank `extra` (SortOn): blank only with a single template.
    let sort_on = if templates.len() > 1 { "x" } else { "" };
    let mut tb = Html::new();
    tb.open("table", &format!("id='{}' class='wide-table'", table_id));
    tb.open("tr", "");
    tb.tag_with_help(
        "th",
        "Identifier",
        &Html::tag("p", help::TEMPLATEIDENTIFIER),
        Some("small-cell"),
        sort_on,
    );
    tb.tag_with_help(
        "th",
        "Length",
        &Html::tag("p", help::TEMPLATELENGTH),
        Some("small-cell"),
        sort_on,
    );
    if display_order {
        tb.tag_with_help(
            "th",
            "Order",
            &Html::tag("p", help::ORDER),
            Some("small-cell"),
            sort_on,
        );
    }
    tb.tag_with_help(
        "th",
        "Score",
        &Html::tag("p", help::TEMPLATESCORE),
        Some("small-cell"),
        "x",
    );
    tb.tag_with_help(
        "th",
        "Matches",
        &Html::tag("p", help::TEMPLATEMATCHES),
        Some("small-cell"),
        sort_on,
    );
    if display_area {
        tb.tag_with_help(
            "th",
            "Total Area",
            &Html::tag("p", help::TEMPLATETOTALAREA),
            Some("small-cell"),
            sort_on,
        );
    }
    if display_unique {
        tb.tag_with_help(
            "th",
            "Unique Score",
            &Html::tag("p", help::TEMPLATEUNIQUESCORE),
            Some("small-cell"),
            sort_on,
        );
        tb.tag_with_help(
            "th",
            "Unique Matches",
            &Html::tag("p", help::TEMPLATEUNIQUEMATCHES),
            Some("small-cell"),
            sort_on,
        );
        if display_area {
            tb.tag_with_help(
                "th",
                "Unique Area",
                &Html::tag("p", help::TEMPLATEUNIQUEAREA),
                Some("small-cell"),
                sort_on,
            );
        }
    }
    tb.close("tr");

    let mut maxv = (f64::MIN, f64::MIN, f64::MIN, f64::MIN, f64::MIN, f64::MIN);
    for t in templates {
        maxv = (
            mmax(maxv.0, t.score() as f64),
            mmax(maxv.1, t.matches.len() as f64),
            mmax(maxv.2, t.total_area),
            mmax(maxv.3, t.unique_score() as f64),
            mmax(maxv.4, t.unique_matches as f64),
            mmax(maxv.5, t.total_unique_area),
        );
    }
    let vd = |v1: f64, v2: f64| if v2 == 0.0 { 0.0 } else { v1 / v2 };
    let mut doc_buffer = Html::new();
    for t in templates {
        let id = aside_identifier(&t.meta, false);
        tb.open("tr", &format!("id='{}-{}'", table_id, id));
        tb.oac_html(
            "td",
            "class='center'",
            &aside_link_html(&t.meta, aside, assets, &[], ""),
        );
        tb.oac("td", "class='center'", &t.sequence.len().to_string());
        if display_order {
            tb.open("td", "");
            if let Some(rec) = &t.recombination_meta {
                for (k, m) in rec.iter().enumerate() {
                    if k != 0 {
                        tb.content(" → ");
                    }
                    tb.add(&aside_link_html(m, AsideType::Template, assets, &[], ""));
                }
            }
            tb.close("td");
        }
        let cell = |tb: &mut Html, v: f64, max: f64, text: String| {
            tb.oac(
                "td",
                &format!(
                    "class='center bar' style='--relative-value:{}'",
                    fmt_f64(vd(v, max))
                ),
                &text,
            );
        };
        cell(
            &mut tb,
            t.score() as f64,
            maxv.0,
            fmt_g_int(t.score() as i64, 4),
        );
        cell(
            &mut tb,
            t.matches.len() as f64,
            maxv.1,
            fmt_g_int(t.matches.len() as i64, 4),
        );
        if display_area {
            cell(&mut tb, t.total_area, maxv.2, fmt_g(t.total_area, 4));
        }
        if display_unique {
            cell(
                &mut tb,
                t.unique_score() as f64,
                maxv.3,
                fmt_g_int(t.unique_score() as i64, 4),
            );
            cell(
                &mut tb,
                t.unique_matches as f64,
                maxv.4,
                fmt_g_int(t.unique_matches as i64, 4),
            );
            if display_area {
                cell(
                    &mut tb,
                    t.total_unique_area,
                    maxv.5,
                    fmt_g(t.total_unique_area, 4),
                );
            }
        }
        tb.close("tr");

        doc_buffer.open("div", "class='doc-plot'");
        let doc = &t.consensus_sequence().1;
        let ann = annotation_of(t);
        doc_buffer.add(&bargraph(
            &super::graphs::annotate_doc_data(doc, 0, false),
            Some(&aside_link_html(&t.meta, aside, assets, &[], "")),
            None,
            None,
            10,
            Some(&ann),
            Some(&t.meta.identifier),
        ));
        doc_buffer.close("div");
    }
    tb.close("table");
    let open = templates.len() < 5;
    html.collapsible(&format!("{}-table", name), &Html::text("Table"), &tb, open);
    html.collapsible(
        &format!("{}-docs", name),
        &Html::text("Depth Of Coverage Overview"),
        &doc_buffer,
        open,
    );
    html
}

/// `Math.Max(double, double)`
fn mmax(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

/// One CDR read: (read, template, sequence, unique)
pub type CdrRead = (Arc<Read>, Arc<Read>, String, bool);

/// `CDRTable(CDRs, assets, title, total_reads, total_templates)`
pub fn cdr_table(
    cdrs: &[CdrRead],
    assets: &str,
    title: &str,
    total_reads: usize,
    total_templates: usize,
) -> Html {
    let n = TABLE_COUNTER.fetch_add(1, AtomicOrdering::SeqCst) + 1;
    let table_id = format!("table-{}", n);
    let mut html = Html::new();
    html.open("div", "class='cdr-group'");
    html.oac("h2", "", title);
    html.open("div", "class='table-header-columns'");
    let matched = cdrs
        .iter()
        .map(|c| c.0.escaped_identifier.clone())
        .collect::<IndexSet<_>>()
        .len();
    let templates = cdrs
        .iter()
        .map(|c| c.1.escaped_identifier.clone())
        .collect::<IndexSet<_>>()
        .len();
    let unique = cdrs
        .iter()
        .filter(|c| c.3)
        .map(|c| c.0.escaped_identifier.clone())
        .collect::<IndexSet<_>>()
        .len();
    html.oac(
        "p",
        "class='text-header'",
        &format!(
            "{} ({} of all input reads) distinct reads were matched on {} ({} of all templates with CDRs) distinct templates, of these {} ({} of all matched reads) were matched uniquely (on a single template). The consensus sequence is shown below.",
            matched,
            fmt_p(matched as f64 / total_reads as f64, 2),
            templates,
            fmt_p(templates as f64 / total_templates as f64, 2),
            unique,
            fmt_p(unique as f64 / matched as f64, 2)
        ),
    );
    html.open("p", "");
    let mut diversity: Vec<IndexMap<(String, usize), f64>> = Vec::new();
    for row in cdrs {
        for (i, c) in row.2.chars().enumerate() {
            if i >= diversity.len() {
                diversity.push(IndexMap::new());
            }
            if c != '.' {
                *diversity[i].entry((c.to_string(), 1)).or_insert(0.0) += 1.0;
            }
        }
    }
    html.add(&sequence_consensus_overview(
        &diversity, None, None, None, None, None,
    ));
    html.close("p");
    html.close("div");
    html.open("table", &format!("id='{}'", table_id));
    html.open("tr", "");
    let sort_on =
        |c: usize, t: &str| format!("onclick=\"sortTable('{}', {}, '{}')\"", table_id, c, t);
    html.oac(
        "th",
        &format!("{} class='small-cell'", sort_on(1, "id")),
        "Identifier",
    );
    html.oac(
        "th",
        &format!("{} class='small-cell'", sort_on(2, "string")),
        "Sequence",
    );
    html.oac(
        "th",
        &format!("{} class='small-cell'", sort_on(0, "id")),
        "Template",
    );
    html.close("tr");

    // GroupBy (first occurrence order) then the stable OrderBy on the culture string order
    let mut groups: IndexMap<&str, Vec<&CdrRead>> = IndexMap::new();
    for c in cdrs {
        groups.entry(c.2.as_str()).or_default().push(c);
    }
    let mut groups: Vec<(&str, Vec<&CdrRead>)> = groups.into_iter().collect();
    groups.sort_by(|a, b| culture_cmp(a.0, b.0));
    for (_, group) in groups {
        let row = group[0];
        let id = aside_identifier(&row.0, false);
        html.open("tr", &format!("id='{}-{}'", table_id, id));
        html.open("td", "class='center'");
        let mut seen: Vec<*const Read> = Vec::new();
        for g in &group {
            if !seen.contains(&Arc::as_ptr(&g.0)) {
                seen.push(Arc::as_ptr(&g.0));
                html.add(&aside_link_html(&g.0, AsideType::Read, assets, &[], ""));
            }
        }
        html.close("td");
        html.oac("td", "class='seq'", &row.2.replace('~', "."));
        html.open("td", "class='center'");
        let mut seen: Vec<*const Read> = Vec::new();
        for g in &group {
            if !seen.contains(&Arc::as_ptr(&g.1)) {
                seen.push(Arc::as_ptr(&g.1));
                html.add(&aside_link_html(&g.1, AsideType::Template, assets, &[], ""));
            }
        }
        html.close("td");
        html.close("tr");
    }
    html.close("table");
    html.close("div");
    html
}

/// `SequenceConsensusOverview(diversity, title, help, annotation, ambiguous, gaps)`
pub fn sequence_consensus_overview(
    diversity: &[IndexMap<(String, usize), f64>],
    title: Option<&str>,
    help_html: Option<&Html>,
    annotation: Option<&[Annotation]>,
    ambiguous: Option<&[usize]>,
    gaps: Option<&[usize]>,
) -> Html {
    const THRESHOLD: f64 = 0.05;
    const HEIGHT: i32 = 35;
    const FONT_SIZE: f64 = 30.0;
    let mut html = Html::new();
    let mut data_buffer = String::new();
    html.open("div", "class='graph'");
    if let Some(title) = title {
        match help_html {
            Some(h) => html.tag_with_help("h2", title, h, None, ""),
            None => html.oac("h2", "class='title'", title),
        }
        html.copy_data(
            &format!("{} (TSV)", title),
            Some(&Html::tag("p", help::SEQUENCECONSENSUSOVERVIEWDATA)),
        );
    }
    html.open("div", &format!("class='sequence-logo' style='--sequence-logo-height:{}px;--sequence-logo-font-size:{}px;'", HEIGHT, FONT_SIZE as i32));
    let mut offsets = [0.0f64; 20];
    for (i, d) in diversity.iter().enumerate() {
        let offset = offsets[0];
        let class = match annotation {
            Some(a) if i < a.len() && a[i] != Annotation::None => {
                format!(" {}", annotation_name(a[i]))
            }
            _ => String::new(),
        };
        let is_amb = ambiguous.is_some_and(|a| a.contains(&i));
        let amb = if is_amb {
            format!(" ambiguous a{}", i)
        } else {
            String::new()
        };
        let click = if is_amb {
            let g: usize = gaps.unwrap().iter().take(i + 1).sum();
            format!(" onclick='HighlightAmbiguous(\"a{}\", {})'", i, g + i)
        } else {
            String::new()
        };
        html.open(
            "div",
            &format!("class='sequence-logo-position{}{}'{}", class, amb, click),
        );
        let mut sum = 0.0;
        for v in d.values() {
            sum += *v;
        }
        let mut sorted: Vec<(&(String, usize), &f64)> = d.iter().collect();
        dotnet_sort(&mut sorted, |a, b| {
            let r = a.0 .1.cmp(&b.0 .1);
            if r == Ordering::Equal {
                cmp_f64(*a.1, *b.1)
            } else {
                r
            }
        });
        data_buffer.push_str(&i.to_string());
        let mut placed = false;
        for ((text, len), value) in sorted {
            if text != "~" && value / sum > THRESHOLD {
                let size = fmt_f64(value / sum * (FONT_SIZE - offset));
                let inverse = fmt_f64(sum / value);
                let translate = if *len < 4 { [0, 0, 25, 33][*len] } else { 38 };
                html.oac(
                    "span",
                    &format!(
                        "style='font-size:{}px;transform:scaleX({}) translateX({}%)'",
                        size, inverse, translate
                    ),
                    text,
                );
                placed = true;
                if *len > 1 {
                    for o in offsets.iter_mut().take(*len).skip(1) {
                        *o += value / sum * (FONT_SIZE - offset);
                    }
                }
            }
            data_buffer.push_str(&format!("\t{}\t{}\t{}", text, len, fmt_f64(*value)));
        }
        if !placed {
            html.oac("span", "", ".");
        }
        if offset != 0.0 {
            html.oac(
                "span",
                &format!("style='font-size:{}px;opacity:0'", fmt_g(offset, 3)),
                "A",
            );
        }
        html.close("div");
        data_buffer.push('\n');
        offsets.rotate_left(1);
        offsets[19] = 0.0;
    }
    html.close("div");
    if title.is_none() {
        html.copy_data(
            "Sequence Consensus Overview (TSV)",
            Some(&Html::tag("p", help::SEQUENCECONSENSUSOVERVIEWDATA)),
        );
    }
    html.oac(
        "textarea",
        "class='graph-data hidden' aria-hidden='true'",
        &data_buffer,
    );
    html.close("div");
    html
}

/// `TableHeader(templates, totalReads, total_area, asideType, assets, location, displayArea)`
pub fn table_header(
    templates: &[&Template],
    total_reads: usize,
    total_area: f64,
    aside: AsideType,
    assets: &str,
    display_area: bool,
) -> Html {
    let mut html = Html::new();
    html.open("div", "class='table-header'");
    if templates.len() > 15 {
        html.add(&points_table_header(templates, aside, assets));
    } else if templates.len() > 5 {
        html.add(&bar_table_header(templates));
    }
    html.add(&text_table_header(
        templates,
        total_reads,
        total_area,
        display_area,
    ));
    html.close("div");
    html
}

fn points_table_header(templates: &[&Template], aside: AsideType, assets: &str) -> Html {
    if templates.iter().map(|t| t.score() as i64).sum::<i64>() == 0 {
        return Html::new();
    }
    let display_unique = templates.iter().any(|t| t.forced_on_single_template);
    let mut data: Vec<super::graphs::PointGroup> = Vec::new();
    for t in templates {
        let class = &t.meta.class_identifier;
        let g = match data.iter().position(|d| &d.0 == class) {
            Some(g) => g,
            None => {
                data.push((class.clone(), Vec::new()));
                data.len() - 1
            }
        };
        let mut v = vec![t.score() as f64, t.matches.len() as f64, t.total_area];
        if display_unique {
            v.extend([
                t.unique_score() as f64,
                t.unique_matches as f64,
                t.total_unique_area,
            ]);
        }
        data[g].1.push((t.meta.as_ref(), v));
    }
    let header: Vec<&str> = if display_unique {
        vec![
            "Score",
            "Matches",
            "Area",
            "UniqueScore",
            "UniqueMatches",
            "UniqueArea",
        ]
    } else {
        vec!["Score", "Matches", "Area"]
    };
    grouped_point_graph(
        &data,
        &header,
        "Overview of scores",
        &Html::tag("p", help::OVERVIEWOFSCORES),
        None,
        aside,
        assets,
        &[],
    )
}

fn bar_table_header(templates: &[&Template]) -> Html {
    let mut html = Html::new();
    if templates.iter().map(|t| t.score() as i64).sum::<i64>() == 0 {
        return html;
    }
    let display_unique = templates.iter().any(|t| t.forced_on_single_template);
    let display_area = templates
        .iter()
        .any(|t| t.total_area > 0.0 || t.total_unique_area > 0.0);
    // (MaxScore, TotalScore, UniqueMaxScore, UniqueTotalScore, Num, Matches, UniqueMatches, Area, UniqueArea)
    let mut type_data: IndexMap<String, TypeData> = IndexMap::new();
    for t in templates {
        let (score, uscore) = (t.score() as f64, t.unique_score() as f64);
        match type_data.get_mut(&t.meta.class_identifier) {
            Some(d) => {
                if d.0 < score {
                    d.0 = score;
                }
                d.1 += score;
                if d.2 < score {
                    d.2 = uscore;
                }
                d.3 += uscore;
                d.4 += 1;
                d.5 += t.matches.len() as i32;
                d.6 += t.unique_matches;
                d.7 += t.total_area;
                d.8 += t.total_unique_area;
            }
            None => {
                type_data.insert(
                    t.meta.class_identifier.clone(),
                    (
                        score,
                        score,
                        uscore,
                        uscore,
                        1,
                        t.matches.len() as i32,
                        t.unique_matches,
                        t.total_area,
                        t.total_unique_area,
                    ),
                );
            }
        }
    }
    let mut score_data = Vec::new();
    let mut area_data = Vec::new();
    for (ty, d) in &type_data {
        let mut sl = vec![d.0, d.1 / d.4 as f64];
        let mut al = if display_area {
            vec![d.5 as f64, d.7]
        } else {
            vec![d.5 as f64]
        };
        if display_unique {
            sl.push(d.2);
            sl.push(d.3 / d.4 as f64);
            al.push(d.6 as f64);
            if display_area {
                al.push(d.8);
            }
        }
        score_data.push((ty.clone(), sl));
        area_data.push((ty.clone(), al));
    }
    let mut score_labels: Vec<(&str, usize)> = vec![("Max Score", 0), ("Average Score", 0)];
    let mut area_labels: Vec<(&str, usize)> = if display_area {
        vec![("Matches", 0), ("Total Area", 1)]
    } else {
        vec![("Matches", 0)]
    };
    if display_unique {
        score_labels.push(("Unique Max Score", 0));
        score_labels.push(("Unique Average Score", 0));
        area_labels.push(("Unique Matches", 0));
        if display_area {
            area_labels.push(("Unique Total Area", 1));
        }
    }
    html.open("div", "");
    html.add(&grouped_bargraph(
        &score_data,
        &score_labels,
        "Scores per group",
    ));
    html.close("div");
    html.open("div", "");
    html.add(&grouped_bargraph(
        &area_data,
        &area_labels,
        if display_area {
            "Area per group"
        } else {
            "Matches per group"
        },
    ));
    html.close("div");
    html
}

fn text_table_header(
    templates: &[&Template],
    total_reads: usize,
    total_area: f64,
    display_area: bool,
) -> Html {
    // HashSet<General> (reference identity, insertion order)
    let mut set: IndexMap<*const Read, f64> = IndexMap::new();
    let mut unique_set: IndexMap<*const Read, f64> = IndexMap::new();
    for t in templates {
        for m in &t.matches {
            set.entry(Arc::as_ptr(&m.read_b))
                .or_insert(m.read_b.total_area);
        }
        for m in t.matches.iter().filter(|m| m.unique) {
            unique_set
                .entry(Arc::as_ptr(&m.read_b))
                .or_insert(m.read_b.total_area);
        }
    }
    let unique_percent = if set.is_empty() {
        String::new()
    } else {
        format!(
            " ({} of all matched reads)",
            fmt_p(unique_set.len() as f64 / set.len() as f64, 2)
        )
    };
    let placed_area = set.values().fold(0.0, |acc, a| acc + a);
    let unique_area = unique_set.values().fold(0.0, |acc, a| acc + a);
    let area = if display_area {
        format!(
            " The total area of all placed reads is {} ({} of the area of all input reads). The total area of all uniquely placed reads is {} ({} of the area of all matched reads).",
            fmt_g(placed_area, 4),
            fmt_p(placed_area / total_area, 2),
            fmt_g(unique_area, 4),
            fmt_p(unique_area / placed_area, 2)
        )
    } else {
        String::new()
    };
    let mut html = Html::new();
    html.oac(
        "p",
        "class='text-header'",
        &format!(
            "{} ({} of all input reads) reads where matched to this segment of these {}{} were matched uniquely.{}",
            set.len(),
            fmt_p(set.len() as f64 / total_reads as f64, 2),
            unique_set.len(),
            unique_percent,
            area
        ),
    );
    html
}
