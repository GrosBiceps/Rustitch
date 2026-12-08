//! Port of `Reporting/HTMLReport/Graphs.cs` (`HTMLGraph`).

use std::sync::atomic::{AtomicUsize, Ordering};

use super::builder::Html;
use super::common::{aside_identifier, aside_raw_link, copy_data_str, user_help_str, AsideType};
use super::help;
use crate::helper::{cmp_f64, fmt_f64, fmt_g, fmt_g_int, fmt_p, Annotation};
use crate::read::Read;
use crate::template::Template;
use crate::tree::{NodeData, Tree};

/// A group of points (label, [(template, values)]) for `GroupedPointGraph`.
pub type PointGroup<'a> = (String, Vec<(&'a Read, Vec<f64>)>);

pub static GRAPH_COUNTER: AtomicUsize = AtomicUsize::new(0);

/// `Annotation.ToString()`
pub fn annotation_name(a: Annotation) -> &'static str {
    match a {
        Annotation::None => "None",
        Annotation::Cdr => "CDR",
        Annotation::Cdr1 => "CDR1",
        Annotation::Cdr2 => "CDR2",
        Annotation::Cdr3 => "CDR3",
        Annotation::Conserved => "Conserved",
        Annotation::PossibleGlycan => "Glycosylationsite",
        Annotation::Other => "Other",
    }
}

/// `HelperFunctionality.RoundToHumanLogicalFactor`
pub fn round_to_human_logical_factor(input: i32) -> i32 {
    if input == 0 {
        return 0;
    }
    let mut factor = ((input as f64).log10().floor() as i32) * 10;
    let abs = input.abs();
    if factor == 0 {
        return input;
    } else if abs < 10 {
        factor = 2;
    } else if abs < 50 {
        factor = 5;
    }
    input / factor * factor
}

/// `AnnotateDOCData(data, offset, skipOnMagnitude)`
pub fn annotate_doc_data(
    data: &[f64],
    offset: usize,
    skip_on_magnitude: bool,
) -> Vec<(String, f64)> {
    let mut label = round_to_human_logical_factor((data.len() / 10) as i32);
    if label == 0 {
        label = 1;
    }
    let mut out = Vec::with_capacity(data.len());
    for i in offset..data.len() + offset {
        let fi = i as f64;
        let show = (skip_on_magnitude && (fi % fi.log10().ceil() == 0.0 || i == 1))
            || (!skip_on_magnitude && i as i32 % label == 0);
        out.push((
            if show {
                fmt_g_int(i as i64, 3)
            } else {
                String::new()
            },
            data[i - offset],
        ));
    }
    out
}

fn max_f64(v: impl Iterator<Item = f64>) -> f64 {
    // LINQ Max: NaN is the smallest except when all are NaN
    let mut m: Option<f64> = None;
    for x in v {
        m = Some(match m {
            None => x,
            Some(c) => {
                if c.is_nan() || x > c {
                    x
                } else {
                    c
                }
            }
        });
    }
    m.expect("Sequence contains no elements")
}

fn min_f64(v: impl Iterator<Item = f64>) -> f64 {
    let mut m: Option<f64> = None;
    for x in v {
        m = Some(match m {
            None => x,
            Some(c) => {
                if x.is_nan() || x < c {
                    x
                } else {
                    c
                }
            }
        });
    }
    m.expect("Sequence contains no elements")
}

/// `Bargraph(data, title, help, data_help, factor, annotation, title_string)`
pub fn bargraph(
    data: &[(String, f64)],
    title: Option<&Html>,
    help: Option<&Html>,
    data_help: Option<&Html>,
    factor: i32,
    annotation: Option<&[Annotation]>,
    title_string: Option<&str>,
) -> Html {
    let mut html = Html::new();
    if data.is_empty() {
        html.oac("em", "", "No data.");
        return html;
    }
    let mut data_buffer = String::from("Label\tValue");
    html.open("div", "class='graph'");
    if let Some(title) = title {
        if let Some(help) = help {
            html.open("h2", "");
            html.add(title);
            html.user_help("Bargraph", help);
            html.close("h2");
        } else {
            html.oac_html("h2", "class='title'", title);
        }
        let t = title_string
            .map(|s| s.to_string())
            .unwrap_or_else(|| title.as_str().to_string());
        html.copy_data(&format!("{} (TSV)", t), data_help);
    }
    let f = factor as f64;
    let max = (max_f64(data.iter().map(|a| a.1)) / f).ceil() * f;
    let min = (min_f64(data.iter().map(|a| a.1)) / f).ceil() * f;
    let class_of = |i: usize| -> String {
        match annotation {
            Some(a) if i < a.len() && a[i] != Annotation::None => {
                format!(" {}", annotation_name(a[i]))
            }
            _ => String::new(),
        }
    };
    if min < 0.0 {
        let max = max.max(0.0);
        html.open(
            "div",
            &format!(
                "class='histogram negative' oncontextmenu='CopyGraphData()' aria-hidden='true' style='grid-template-rows:{}px {}px 1fr'",
                fmt_f64(max / (max - min) * 150.0),
                fmt_f64(min / (min - max) * 150.0)
            ),
        );
        html.open("span", "class='y-axis'");
        html.oac("span", "class='max'", &fmt_g(max, 3));
        html.oac("span", "class='min'", &fmt_g(min, 3));
        html.close("span");
        html.oac("span", "class='empty'", "");
        for (i, (label, value)) in data.iter().enumerate() {
            let class = class_of(i);
            if *value >= 0.0 {
                html.oac(
                    "span",
                    &format!(
                        "class='b{}' style='height:{}'",
                        class,
                        fmt_p(value / max, 2)
                    ),
                    "",
                );
                html.oac("span", "class='empty'", "");
                html.oac("span", "class='l'", label);
            } else {
                html.oac("span", "class='empty'", "");
                html.oac(
                    "span",
                    &format!(
                        "class='b negative' style='height:{}'",
                        fmt_p(value / min, 2)
                    ),
                    "",
                );
                html.oac("span", "class='l'", label);
            }
            data_buffer.push_str(&format!("\n\"{}\"\t{}", label, fmt_g(*value, 3)));
        }
    } else {
        html.open(
            "div",
            "class='histogram' oncontextmenu='CopyGraphData()' aria-hidden='true'",
        );
        html.open("span", "class='y-axis'");
        html.oac("span", "class='max'", &fmt_g(max, 3));
        html.oac("span", "class='min'", "0");
        html.close("span");
        html.oac("span", "class='empty'", "");
        for (i, (label, value)) in data.iter().enumerate() {
            let class = class_of(i);
            html.oac(
                "span",
                &format!(
                    "class='b{}' style='height:{}'",
                    class,
                    fmt_p(value / max, 2)
                ),
                "",
            );
            html.oac("span", "class='l'", label);
            data_buffer.push_str(&format!("\n\"{}\"\t{}", label, fmt_g(*value, 3)));
        }
    }
    html.close("div");
    if title.is_some() {
        html.oac(
            "textarea",
            "class='graph-data hidden' aria-hidden='true'",
            &data_buffer,
        );
    }
    html.close("div");
    html
}

/// `GroupedBargraph(data, header, title, factor = 2, baseYMinOnData = false)`
pub fn grouped_bargraph(
    data: &[(String, Vec<f64>)],
    header: &[(&str, usize)],
    title: &str,
) -> Html {
    let factor = 2.0;
    let mut html = Html::new();
    if data.is_empty() || data.iter().any(|a| a.1.is_empty()) {
        html.oac("em", "", "No data, or a dataset contains no data.");
        return html;
    }
    let dims = header.len();
    let mut max_values = vec![f64::MIN; dims];
    let mut min_values = vec![f64::MAX; dims];
    for (_, d) in data {
        assert_eq!(
            d.len(),
            dims,
            "Row does not have the correct amount of dimensions"
        );
        for i in 0..dims {
            if d[i] > max_values[i] {
                max_values[i] = d[i];
            }
            if d[i] < min_values[i] {
                min_values[i] = d[i];
            }
        }
    }
    let dd = header.iter().map(|h| h.1).max().unwrap();
    let mut dim_max = vec![0.0f64; dd + 1];
    let mut dim_min = vec![0.0f64; dd + 1];
    for i in 0..dims {
        let k = header[i].1;
        if max_values[i] > dim_max[k] {
            dim_max[k] = max_values[i];
        }
        if min_values[i] > dim_min[k] {
            dim_min[k] = max_values[i];
        }
    }
    for v in dim_max.iter_mut().take(dd) {
        *v = (*v / factor).ceil() * factor;
    }
    dim_min.iter_mut().for_each(|v| *v = 0.0);

    let mut data_buffer = String::from("Group");
    html.open("div", "class='graph'");
    html.oac("h2", "class='title'", title);
    html.open("div", "class='histogram-header'");
    for (label, _) in header {
        html.oac("span", "", label);
        data_buffer.push_str(&format!("\t\"{}\"", label));
    }
    html.close("div");
    html.copy_data(&format!("{} (TSV)", title), None);
    html.open(
        "div",
        "class='histogram grouped' aria-hidden='true' oncontextmenu='CopyGraphData()'",
    );
    for (label, d) in data {
        html.open("span", "class='group'");
        data_buffer.push_str(&format!("\n\"{}\"", label));
        for i in 0..dims {
            let k = header[i].1;
            let height = fmt_f64((d[i] - dim_min[k]) / (dim_max[k] - dim_min[k]) * 100.0);
            html.oac(
                "span",
                &format!("class='bar' style='height:{}%'", height),
                "",
            );
            data_buffer.push_str(&format!("\t{}", fmt_f64(d[i])));
        }
        html.open("span", "class='tooltip'");
        html.content(label);
        for v in d {
            html.oac("span", "class='dim'", &fmt_g(*v, 3));
        }
        html.close("span");
        html.close("span");
        html.oac("span", "class='label'", label);
    }
    html.close("div");
    html.oac(
        "textarea",
        "class='graph-data hidden' aria-hidden='true'",
        &data_buffer,
    );
    html.close("div");
    html
}

/// `GroupedPointGraph(data, header, title, help, data_help, asideType, assets, location)`
#[allow(clippy::too_many_arguments)]
pub fn grouped_point_graph(
    data: &[PointGroup],
    header: &[&str],
    title: &str,
    help: &Html,
    data_help: Option<&Html>,
    aside: AsideType,
    assets: &str,
    location: &[String],
) -> Html {
    let mut html = Html::new();
    if data.is_empty() || data.iter().any(|a| a.1.is_empty()) {
        html.oac("em", "", "No data, or a dataset contains no data.");
        return html;
    }
    let n = GRAPH_COUNTER.fetch_add(1, Ordering::SeqCst) + 1;
    let identifier = format!("graph-{}", n);
    let dims = header.len();
    let mut max_values = vec![f64::MIN; dims];
    let mut min_values = vec![0.0f64; dims];
    for (_, group) in data {
        for (_, values) in group {
            assert_eq!(
                values.len(),
                dims,
                "Row does not have the correct amount of dimensions"
            );
            for i in 0..dims {
                if values[i] > max_values[i] {
                    max_values[i] = values[i];
                }
                if values[i] < min_values[i] {
                    min_values[i] = values[i];
                }
            }
        }
    }
    let mut data_buffer = String::from("Group\tPoint");
    html.open(
        "div",
        "class='graph point-graph' oncontextmenu='CopyGraphData()' aria-hidden='true'",
    );
    html.tag_with_help("h2", title, help, None, "");
    html.copy_data(&format!("{} (TSV)", title), data_help);
    for (i, h) in header.iter().enumerate() {
        let check = if i < 3 { " checked " } else { "" };
        html.empty(
            "input",
            &format!(
                "type='checkbox' class='show-data-{}' id='{}-show-data-{}'{}",
                i, identifier, i, check
            ),
        );
        html.oac("label", &format!("for='{}-show-data-{}'", identifier, i), h);
        data_buffer.push_str(&format!("\t\"{}\"", h));
    }
    html.open("div", "class='plot'");
    html.open("div", "class='y-axis'");
    html.oac("span", "class='max'", "100%");
    html.oac("span", "class='title'", "Linear Relative Value");
    html.oac("span", "class='min'", "0%");
    html.close("div");
    for (group_label, points) in data {
        html.open(
            "div",
            &format!("class='group' style='flex-grow:{}'", points.len()),
        );
        for (label, values) in points {
            let link = aside_raw_link(label, aside, assets, location);
            data_buffer.push_str(&format!("\n\"{}\"\t{}", group_label, label.identifier));
            html.open("a", &format!("href='{}' class='values'", link));
            for i in 0..dims {
                html.oac(
                    "span",
                    &format!(
                        "class='point' style='--x:{}'",
                        fmt_f64((values[i] - min_values[i]) / (max_values[i] - min_values[i]))
                    ),
                    "",
                );
                data_buffer.push_str(&format!("\t{}", fmt_f64(values[i])));
            }
            html.close("a");
            html.open("span", "class='label'");
            html.oac("a", &format!("href='{}'", link), &label.identifier);
            html.close("span");
        }
        if points.len() > 2 {
            html.oac("span", "class='group-label'", group_label);
        }
        html.close("div");
    }
    html.close("div");
    html.oac(
        "textarea",
        "class='graph-data hidden' aria-hidden='true'",
        &data_buffer,
    );
    html.close("div");
    html
}

/// `DensityCurve(data, title)`
pub fn density_curve(mut data: Vec<f64>, title: &Html) -> Html {
    if data.is_empty() {
        return Html::new();
    }
    data.sort_by(|a, b| cmp_f64(*a, *b));
    let n = data.len();
    let min_value = data[0];
    let max_value = data[n - 1];
    const STEPS: usize = 256;
    let avg = |v: &[f64]| -> f64 {
        assert!(!v.is_empty(), "Sequence contains no elements");
        let mut s = 0.0;
        for x in v {
            s += *x;
        }
        s / v.len() as f64
    };
    let mean = avg(&data);
    let mut sq = 0.0;
    for p in &data {
        sq += (mean - p).powf(2.0);
    }
    let stdev = (sq / n as f64).sqrt();
    let iqr = avg(&data[n - n / 2..]) - avg(&data[..n / 2]);
    // Math.Min (NaN propagates); Math.Pow(n, -1 / 5) == n^0 because of the integer division in C#
    let a = iqr / 1.34;
    let m = if stdev.is_nan() || a.is_nan() {
        f64::NAN
    } else {
        stdev.min(a)
    };
    let h = 0.9 * m * (n as f64).powf(0.0);
    let gaussian =
        |x: f64| 1.0 / (2.0 * std::f64::consts::PI).sqrt() * (-(x.powf(2.0)) / 2.0).exp();
    let kde = |x: f64| -> f64 {
        let mut s = 0.0;
        for i in &data {
            s += gaussian((x - i) / h);
        }
        1.0 / (n as f64 * h) * s
    };
    let densities: Vec<f64> = (0..STEPS)
        .map(|i| kde(min_value + (max_value - min_value) / (STEPS - 1) as f64 * i as f64))
        .collect();
    let max_density = max_f64(densities.iter().cloned());
    let mut path = String::new();
    for (i, d) in densities.iter().enumerate() {
        if i != 0 {
            path.push_str(" L ");
        }
        path.push_str(&format!(
            "{} {}",
            fmt_f64(i as f64),
            fmt_f64((max_density - d) / max_density * 100.0)
        ));
    }
    let mut html = Html::new();
    html.open("div", "class='graph'");
    html.oac_html("h2", "class='title'", title);
    html.open(
        "div",
        "class='histogram density' oncontextmenu='CopyGraphData()' aria-hidden='true'",
    );
    html.oac("span", "class='y-axis'", "");
    html.oac("span", "class='empty'", "");
    let mut svg = Html::new();
    svg.open(
        "svg",
        &format!(
            "viewbox='0 -1 {} 100' preserveAspectRatio='none'",
            STEPS - 1
        ),
    );
    svg.oac("path", &format!("class='line' d='M {}'", path), "");
    svg.oac(
        "path",
        &format!(
            "class='volume' d='M 0 100 L {} L {} 100 Z'",
            path,
            STEPS - 1
        ),
        "",
    );
    svg.close("svg");
    html.add(&svg);
    html.open("span", "class='x-axis'");
    html.oac("span", "class='min'", &fmt_f64(min_value));
    html.oac(
        "span",
        "class='middle'",
        &fmt_f64((min_value * 3.0 + max_value) / 4.0),
    );
    html.oac(
        "span",
        "class='middle'",
        &fmt_f64((min_value + max_value) / 2.0),
    );
    html.oac(
        "span",
        "class='middle'",
        &fmt_f64((min_value + max_value * 3.0) / 4.0),
    );
    html.oac("span", "class='max'", &fmt_f64(max_value));
    html.close("span");
    html.close("div");
    html.close("div");
    html
}

#[derive(Clone)]
struct TreePos<'a> {
    x: f64,
    y: f64,
    d: NodeData,
    meta: Option<&'a Read>,
}

/// `RenderTree(id, tree, templates, type, assets, displayArea)`
pub fn render_tree(
    id: &str,
    data_tree: &Tree<NodeData>,
    templates: &[&Template],
    aside: AsideType,
    assets: &str,
    display_area: bool,
) -> Html {
    let mut html = Html::new();
    let (xf, yf, radius, stroke, text_width) = (30.0f64, 22.0f64, 10.0f64, 2.0f64, 100.0f64);

    let mut pos = 0.0f64;
    let y_tree: Tree<TreePos> = data_tree.reverse_remodel(
        &mut |l: &TreePos, r: &TreePos, v: &NodeData| TreePos {
            x: 0.0,
            y: (l.y + r.y) / 2.0,
            d: v.clone(),
            meta: None,
        },
        &mut |v: &NodeData| {
            pos += 1.0;
            let meta = templates
                .iter()
                .find(|t| t.meta.identifier == v.name)
                .map(|t| t.meta.as_ref());
            TreePos {
                x: 0.0,
                y: pos,
                d: v.clone(),
                meta,
            }
        },
    );
    let mut columns = 0usize;
    let pos_tree: Tree<TreePos> = y_tree.remodel_depth(
        &mut |t: &Tree<TreePos>, depth: usize| {
            if depth > columns {
                columns = depth;
            }
            let v = t.value();
            TreePos {
                x: depth as f64,
                y: v.y,
                d: v.d.clone(),
                meta: v.meta,
            }
        },
        0,
    );
    let max_x = xf * (columns as f64 + 1.0);
    let max = data_tree.fold_values(
        (0i32, 0i32, 0i32, 0i32, 0.0f64, 0.0f64),
        &mut |acc, v: &NodeData| {
            (
                acc.0.max(v.score),
                acc.1.max(v.unique_score),
                acc.2.max(v.matches),
                acc.3.max(v.unique_matches),
                math_max(v.area, acc.4),
                math_max(v.unique_area, acc.5),
            )
        },
    );

    html.open("div", "class='phylogenetic-tree'");
    html.raw(&user_help_str("Tree", help::TREE));
    let names: &[&str] = if display_area {
        &["Score", "Matches", "Area"]
    } else {
        &["Score", "Matches"]
    };
    for (i, n) in names.iter().enumerate() {
        let check = if i == 0 { " checked " } else { "" };
        html.empty(
            "input",
            &format!(
                "type='radio' class='show-data-{}' name='{}' id='{}-{}'{}",
                i, id, id, i, check
            ),
        );
        html.oac("label", &format!("for='{}-{}'", id, i), n);
    }
    html.oac(
        "p",
        "class='legend'",
        "Cumulative value of all children (excluding unique)",
    );
    html.oac(
        "p",
        "class='legend unique'",
        "Cumulative value for unique matches",
    );
    html.raw(&copy_data_str("Tree (JSON)", Some(help::TREEDATA)));
    html.open("div", "class='container'");
    html.open(
        "div",
        &format!(
            "class='tree' style='max-width:{}px'",
            fmt_f64(max_x + radius + text_width)
        ),
    );
    let svg_cell = std::cell::RefCell::new(Html::new());
    let height = ((pos as i64) + 1) as f64 * yf;
    svg_cell.borrow_mut().open(
        "svg",
        &format!(
            "viewBox='0 0 {} {}' width='100%' height='{}px' preserveAspectRatio='none'",
            fmt_f64(max_x + radius + text_width),
            fmt_f64(height),
            fmt_f64(height)
        ),
    );

    let scores = |v: &NodeData, unique: bool| -> String {
        let norm = |x: f64| if x.is_nan() { 0.0 } else { x };
        let (a, b, c) = if !unique {
            (
                norm(v.score as f64 / max.0 as f64),
                norm(v.matches as f64 / max.2 as f64),
                norm(v.area / max.4),
            )
        } else {
            (
                norm(v.unique_score as f64 / max.1 as f64),
                norm(v.unique_matches as f64 / max.3 as f64),
                norm(v.unique_area / max.5),
            )
        };
        format!("--score:{};--matches:{};", fmt_f64(a), fmt_f64(b))
            + &if display_area {
                format!("--area:{};", fmt_f64(c))
            } else {
                String::new()
            }
    };
    let display_int = |value: i32, max: i32| -> String {
        if max == 0 {
            fmt_g_int(value as i64, 3)
        } else {
            format!(
                "{} ({})",
                fmt_g_int(value as i64, 3),
                fmt_p(value as f64 / max as f64, 3)
            )
        }
    };
    let display_double = |value: f64, max: f64| -> String {
        if max.is_nan() || max == 0.0 {
            fmt_g(value, 3)
        } else {
            format!("{} ({})", fmt_g(value, 3), fmt_p(value / max, 3))
        }
    };
    let f = fmt_f64;

    pos_tree.apply(
        &mut |t: &Tree<TreePos>| {
            let mut svg = svg_cell.borrow_mut();
            let Tree::Node {
                value, left, right, ..
            } = t
            else {
                return;
            };
            let x = value.x * xf + radius + stroke;
            let mut x1 = (value.x + 1.0) * xf + stroke / 2.0;
            if value.x == columns as f64 - 1.0 {
                x1 += xf - radius * 2.0 - stroke;
            }
            let y = value.y * yf;
            let ly = left.1.value().y * yf;
            let ry = right.1.value().y * yf;
            svg.open("g", "");
            svg.oac(
                "line",
                &format!(
                    "x1={}px y1={}px x2={}px y2={}px",
                    f(x),
                    f(ly),
                    f(x),
                    f(y - radius)
                ),
                "",
            );
            svg.oac(
                "line",
                &format!(
                    "x1={}px y1={}px x2={}px y2={}px",
                    f(x),
                    f(y + radius),
                    f(x),
                    f(ry)
                ),
                "",
            );
            svg.oac(
                "line",
                &format!(
                    "x1={}px y1={}px x2={}px y2={}px",
                    f(x - stroke / 2.0),
                    f(ly),
                    f(x1),
                    f(ly)
                ),
                "",
            );
            svg.oac(
                "line",
                &format!(
                    "x1={}px y1={}px x2={}px y2={}px",
                    f(x - stroke / 2.0),
                    f(ry),
                    f(x1),
                    f(ry)
                ),
                "",
            );
            svg.oac(
                "circle",
                &format!(
                    "cx={}px cy={}px r={}px class='value' style='{}'",
                    f(x),
                    f(y),
                    f(radius),
                    scores(&value.d, false)
                ),
                "",
            );
            let tx = f(x + radius + stroke * 2.0);
            svg.oac(
                "text",
                &format!("x={}px y={}px class='info info-0'", tx, f(y)),
                &format!("Score: {}", display_int(value.d.score, max.0)),
            );
            svg.oac(
                "text",
                &format!("x={}px y={}px class='info info-1'", tx, f(y)),
                &format!("Matches: {}", display_int(value.d.matches, max.2)),
            );
            if display_area {
                svg.oac(
                    "text",
                    &format!("x={}px y={}px class='info info-2'", tx, f(y)),
                    &format!("Area: {}", display_double(value.d.area, max.4)),
                );
            }
            svg.close("g");
        },
        &mut |leaf: &TreePos| {
            let mut svg = svg_cell.borrow_mut();
            let x = leaf.x * xf;
            let y = leaf.y * yf;
            let end = max_x - radius - stroke;
            svg.open("g", "");
            if leaf.x != columns as f64 {
                svg.oac(
                    "line",
                    &format!(
                        "x1={}px y1={}px x2={}px y2={}px",
                        f(x + stroke / 2.0),
                        f(y),
                        f(end - radius),
                        f(y)
                    ),
                    "",
                );
            }
            svg.oac(
                "path",
                &format!(
                    "d='M {} {} A {} {} 0 0 1 {} {}' class='value' style='{}'",
                    f(end),
                    f(y + radius),
                    f(radius),
                    f(radius),
                    f(end),
                    f(y - radius),
                    scores(&leaf.d, false)
                ),
                "",
            );
            svg.oac(
                "path",
                &format!(
                    "d='M {} {} A {} {} 0 0 1 {} {}' class='value unique' style='{}'",
                    f(end),
                    f(y - radius),
                    f(radius),
                    f(radius),
                    f(end),
                    f(y + radius),
                    scores(&leaf.d, true)
                ),
                "",
            );
            let tx = f(end - radius - stroke * 2.0);
            svg.oac(
                "text",
                &format!(
                    "x={}px y={}px class='info info-0' style='text-anchor:end'",
                    tx,
                    f(y)
                ),
                &format!(
                    "Score: {} Unique: {}",
                    display_int(leaf.d.score, max.0),
                    display_int(leaf.d.unique_score, max.1)
                ),
            );
            svg.oac(
                "text",
                &format!(
                    "x={}px y={}px class='info info-1' style='text-anchor:end'",
                    tx,
                    f(y)
                ),
                &format!(
                    "Matches: {} Unique: {}",
                    display_int(leaf.d.matches, max.2),
                    display_int(leaf.d.unique_matches, max.3)
                ),
            );
            if display_area {
                svg.oac(
                    "text",
                    &format!(
                        "x={}px y={}px class='info info-2' style='text-anchor:end'",
                        tx,
                        f(y)
                    ),
                    &format!(
                        "Area: {} Unique: {}",
                        display_double(leaf.d.area, max.4),
                        display_double(leaf.d.unique_area, max.5)
                    ),
                );
            }
            let meta = leaf.meta.expect("tree leaf without template");
            svg.open(
                "a",
                &format!(
                    "class='info-link' id='tree-leaf-{}' href='{}' target='_blank'",
                    aside_identifier(meta, false),
                    aside_raw_link(meta, aside, assets, &[])
                ),
            );
            svg.oac(
                "rect",
                &format!(
                    "x={}px y={}px width={}px height={}px rx=3.2px",
                    f(max_x + radius),
                    f(y - yf / 2.0 + stroke),
                    f(text_width),
                    f(yf - stroke * 2.0)
                ),
                "",
            );
            svg.oac(
                "text",
                &format!(
                    "x={}px y={}px",
                    f(max_x + radius + stroke * 2.0),
                    f(y + 1.0)
                ),
                &aside_identifier(meta, true),
            );
            svg.close("a");
            svg.close("g");
        },
    );

    let json = data_tree.fold_branches(
        &mut |v: &NodeData, ad: f64, a: String, bd: f64, b: String| {
            let mut s = format!("{{\"left\":{},\"leftDistance\":{},\"right\":{},\"rightDistance\":{},\"score\":{},\"matches\":{}", a, f(ad), b, f(bd), f(v.score as f64), f(v.matches as f64));
            if display_area {
                s.push_str(&format!(",\"area\":{}", f(v.area)));
            }
            s.push('}');
            s
        },
        &mut |v: &NodeData| {
            let mut s = format!(
                "{{\"name\":\"{}\",\"score\":{},\"uniqueScore\":{},\"matches\":{},\"uniqueMatches\":{}",
                v.name,
                f(v.score as f64),
                f(v.unique_score as f64),
                f(v.matches as f64),
                f(v.unique_matches as f64)
            );
            if display_area {
                s.push_str(&format!(",\"area\":{},\"uniqueArea\":{}", f(v.area), f(v.unique_area)));
            }
            s.push('}');
            s
        },
    );
    let mut svg = svg_cell.into_inner();
    svg.close("svg");
    html.add(&svg);
    html.close("div");
    html.close("div");
    html.oac(
        "textarea",
        "class='graph-data hidden' aria-hidden='true'",
        &json,
    );
    html.close("div");
    html
}

/// `Math.Max(double, double)`: NaN propagates.
fn math_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}
