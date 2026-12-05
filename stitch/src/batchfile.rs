//! Minimal batchfile parser: port of the tokenizer (`ParseBatchfiles/Tokenize.cs`) and of the parts of
//! `ParseBatchfiles/Input.cs` / `ParseHelper.cs` used by `benchmark/*.txt` and `batchfiles/monoclonal.txt`.
//! Unsupported keys are reported as errors instead of being silently ignored.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use regex::Regex;

use crate::open_reads::{
    self, read_lines, CasanovoSettings, PeaksFileFormat, PeaksSettings, Result,
};
use crate::read::{FileIdent, NameFilter, Read, ReadKind};
use crate::scoring_matrix::{AsymmetricSets, ScoringMatrix, SymmetricSets};
use crate::template::ScoringParameter;

// ------------------------------------------------------------------------------------------------
// Tokenizer
// ------------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub enum Value {
    Single(String),
    Multi(Vec<Node>),
}

#[derive(Clone, Debug)]
pub struct Node {
    /// Lower cased name (`KeyValue.Name`)
    pub name: String,
    pub original_name: String,
    pub value: Value,
    /// Directory of the file this key was defined in (`KeyValue.Context`).
    pub context: PathBuf,
}

impl Node {
    pub fn single(&self) -> Result<&str> {
        match &self.value {
            Value::Single(s) => Ok(s),
            Value::Multi(_) => Err(format!(
                "Incorrect value type: '{}' should have a single value but has multiple values.",
                self.original_name
            )),
        }
    }

    pub fn multi(&self) -> Result<&Vec<Node>> {
        match &self.value {
            Value::Multi(v) => Ok(v),
            Value::Single(_) => Err(format!(
                "Incorrect value type: '{}' should have multiple values but has a single value.",
                self.original_name
            )),
        }
    }
}

struct Tokenizer<'a> {
    s: &'a [char],
    pos: usize,
    context: PathBuf,
    origin: Vec<PathBuf>,
    /// Included files in C# HashSet insertion order (nested includes first, then the file itself).
    files: Vec<SourceFile>,
}

/// A parsed file kept for the report: lines and identifier.
pub type SourceFile = (Vec<String>, Arc<FileIdent>);

impl<'a> Tokenizer<'a> {
    fn rest(&self) -> &[char] {
        &self.s[self.pos..]
    }
    fn at(&self, i: usize) -> Option<char> {
        self.s.get(self.pos + i).cloned()
    }
    fn starts_with(&self, p: &str) -> bool {
        let r = self.rest();
        p.chars().enumerate().all(|(i, c)| r.get(i) == Some(&c))
    }
    fn trim(&mut self) {
        while self.pos < self.s.len() && self.s[self.pos].is_whitespace() {
            self.pos += 1;
        }
    }
    fn skip_line(&mut self) {
        match self.rest().iter().position(|c| *c == '\n') {
            Some(n) if n > 0 => {
                self.pos += n;
                self.trim();
            }
            _ => self.pos = self.s.len(),
        }
    }
    fn name(&mut self) -> String {
        self.trim();
        let mut name = String::new();
        while let Some(c) = self.at(0) {
            if c.is_alphanumeric() || c == ' ' || c == '\t' {
                name.push(c);
                self.pos += 1;
            } else {
                break;
            }
        }
        self.trim();
        name.trim().to_string()
    }
    fn value(&mut self) -> String {
        let r = self.rest();
        let end = r.iter().position(|c| *c == '\n').unwrap_or(r.len());
        let v: String = r[..end].iter().collect();
        self.pos += end;
        self.trim();
        v.trim().to_string()
    }
    fn until(&mut self, seq: &str) -> Result<String> {
        let start = self.pos;
        while self.pos < self.s.len() {
            if self.starts_with(seq) {
                let v: String = self.s[start..self.pos].iter().collect();
                self.pos += seq.chars().count();
                return Ok(v);
            }
            self.pos += 1;
        }
        Err(format!("Could not find the end sequence '{}'", seq))
    }

    fn node(&self, name: String, value: Value) -> Node {
        Node {
            name: name.to_lowercase(),
            original_name: name,
            value,
            context: self.context.clone(),
        }
    }

    /// Parses the value after a name (`:`, `:>`, `->`).
    fn after_name(&mut self, name: String) -> Result<Option<Node>> {
        if self.at(0) == Some(':') && self.at(1) == Some('>') {
            self.pos += 2;
            self.trim();
            let v = self.until("<:")?;
            Ok(Some(self.node(name, Value::Single(v.trim().to_string()))))
        } else if self.at(0) == Some(':') {
            self.pos += 1;
            self.trim();
            let v = self.value();
            Ok(Some(self.node(name, Value::Single(v))))
        } else if self.at(0) == Some('-') && self.at(1) == Some('>') {
            self.pos += 2;
            self.trim();
            let values = self.multi(&name)?;
            Ok(Some(self.node(name, Value::Multi(values))))
        } else if self.at(0) == Some('<') && self.at(1) == Some('-') {
            Err(format!("Unmatched closing delimiter after '{}'", name))
        } else {
            Err(format!("Name not followed by delimiter: '{}'", name))
        }
    }

    fn multi(&mut self, name: &str) -> Result<Vec<Node>> {
        let mut values = Vec::new();
        loop {
            if self.pos >= self.s.len() {
                return Err(format!("Could not find the end of the multi parameter '{}', make sure to end the parameter with '<-'.", name));
            }
            if self.at(0) == Some('<') && self.at(1) == Some('-') {
                self.pos += 2;
                self.trim();
                return Ok(values);
            }
            self.trim();
            if self.at(0) == Some('-') && self.at(1) != Some('>') {
                self.skip_line();
                continue;
            } else if self.starts_with("include!(") {
                values.extend(self.include()?);
                continue;
            }
            let inner = self.name();
            if self.at(0) == Some('-') && self.at(1) != Some('>') {
                self.skip_line();
            } else if let Some(n) = self.after_name(inner)? {
                values.push(n);
            }
            self.trim();
        }
    }

    fn include(&mut self) -> Result<Vec<Node>> {
        let _ = self.until("(")?;
        let args = self.until(")")?;
        self.trim();
        let path = full_path(args.trim(), &self.context);
        if self.origin.contains(&path) {
            return Err(format!("Inclusion cycle detected: {}", path.display()));
        }
        let mut origin = self.origin.clone();
        origin.push(path.clone());
        let (nodes, files) = tokenize_file(&path, origin)?;
        self.files.extend(files);
        self.files.push(open_reads::parsed_file(&path, "Included")?);
        Ok(nodes)
    }

    fn main(&mut self) -> Result<Vec<Node>> {
        let mut out = Vec::new();
        loop {
            self.trim();
            if self.pos >= self.s.len() {
                return Ok(out);
            }
            if self.at(0) == Some('-') {
                self.skip_line();
            } else if self.starts_with("include!(") {
                out.extend(self.include()?);
            } else {
                let name = self.name();
                if let Some(n) = self.after_name(name)? {
                    out.push(n);
                }
            }
        }
    }
}

/// `Path.GetFullPath(path, context)` after `TrimPath`.
pub fn full_path(path: &str, context: &Path) -> PathBuf {
    let p = trim_path(path);
    let pb = PathBuf::from(&p);
    let joined = if pb.is_absolute() {
        pb
    } else {
        context.join(pb)
    };
    normalize(&joined)
}

fn normalize(p: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for c in p.components() {
        match c {
            std::path::Component::ParentDir => {
                out.pop();
            }
            std::path::Component::CurDir => {}
            other => out.push(other.as_os_str()),
        }
    }
    out
}

pub fn trim_path(path: &str) -> String {
    let mut p = path.to_string();
    if p.len() >= 2 && p.starts_with('"') && p.ends_with('"') {
        p = p[1..p.len() - 1].to_string();
    }
    if p.len() >= 2 && p.starts_with('\'') && p.ends_with('\'') {
        p = p[1..p.len() - 1].to_string();
    }
    p
}

fn tokenize_file(path: &Path, origin: Vec<PathBuf>) -> Result<(Vec<Node>, Vec<SourceFile>)> {
    let lines = read_lines(path)?;
    let content: Vec<char> = lines.join("\n").chars().collect();
    let context = path.parent().map(|p| p.to_path_buf()).unwrap_or_default();
    let mut t = Tokenizer {
        s: &content,
        pos: 0,
        context,
        origin,
        files: Vec::new(),
    };
    let nodes = t.main()?;
    Ok((nodes, t.files))
}

// ------------------------------------------------------------------------------------------------
// Parameters
// ------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputType {
    TemplateMatching,
    Recombine,
}

#[derive(Clone, Debug)]
pub enum ReportFile {
    Html(String),
    Fasta {
        path: String,
        minimal_score: i32,
        output_type: OutputType,
    },
    Csv {
        path: String,
        output_type: OutputType,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrderPiece {
    Gap,
    Template(usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Trilean {
    True,
    False,
    Unspecified,
}

pub struct SegmentValue {
    pub name: String,
    pub scoring: ScoringParameter,
    pub gap_head: u32,
    pub gap_tail: u32,
    pub templates: Vec<Read>,
}

pub struct TemplateMatchingParameter {
    pub alphabet: Option<Arc<ScoringMatrix>>,
    pub cutoff_score: f64,
    pub enforce_unique: f64,
    pub enforce_unique_localised: bool,
    pub force_germline_isoleucine: bool,
    pub build_tree: bool,
    pub ambiguity_threshold: f64,
    pub segments: Vec<(String, Vec<SegmentValue>)>,
}

pub struct RecombineParameter {
    pub cutoff_score: f64,
    pub enforce_unique: Option<f64>,
    pub enforce_unique_localised: bool,
    pub force_germline_isoleucine: Trilean,
    pub n: usize,
    pub order: Vec<Vec<OrderPiece>>,
    pub decoy: bool,
}

/// One input file of the `Input` block (in definition order).
#[derive(Clone, Debug)]
pub enum InputFile {
    Peaks(PeaksSettings),
    Casanovo(CasanovoSettings),
}

pub struct Run {
    pub runname: String,
    pub max_cores: usize,
    pub batchfile: PathBuf,
    pub input: Vec<InputFile>,
    pub template_matching: TemplateMatchingParameter,
    pub recombine: Option<RecombineParameter>,
    pub report_folder: PathBuf,
    pub report_files: Vec<ReportFile>,
    pub name_filter: NameFilter,
    pub batchfile_source: SourceFile,
    pub included_files: Vec<SourceFile>,
    /// `Input.Data.Cleaned`
    pub reads: Vec<Arc<Read>>,
}

fn parse_bool(s: &str) -> Option<bool> {
    match s.to_lowercase().as_str() {
        "true" => Some(true),
        "false" => Some(false),
        _ => None,
    }
}

fn parse_double(n: &Node) -> Result<f64> {
    let s = n.single()?;
    open_reads::parse_double(s)
        .ok_or_else(|| format!("Not a valid number: '{}' for '{}'", s, n.original_name))
}

fn parse_int(n: &Node) -> Result<i32> {
    let s = n.single()?;
    s.trim()
        .parse::<i32>()
        .map_err(|_| format!("Not a valid integer: '{}' for '{}'", s, n.original_name))
}

fn range<T: PartialOrd + std::fmt::Display>(v: T, min: T, max: Option<T>, name: &str) -> Result<T> {
    if v < min || max.as_ref().is_some_and(|m| v > *m) {
        return Err(format!("Value outside range for '{}'", name));
    }
    Ok(v)
}

/// `EnforceUnique`: boolean (1.0/0.0) or number in [0, 1].
fn parse_enforce_unique(n: &Node) -> Result<f64> {
    let s = n.single()?;
    if let Some(b) = parse_bool(s) {
        Ok(if b { 1.0 } else { 0.0 })
    } else {
        range(parse_double(n)?, 0.0, Some(1.0), "EnforceUnique")
    }
}

fn unsupported(n: &Node, scope: &str) -> String {
    format!(
        "Unknown or unsupported key '{}' in '{}' (minimal batchfile parser)",
        n.original_name, scope
    )
}

fn parse_alphabet(node: &Node) -> Result<Arc<ScoringMatrix>> {
    let mut characters = String::new();
    let (mut identity, mut mismatch) = (0i32, 0i32);
    let (mut gap_start, mut gap_extend, mut patch_length, mut swap) = (-12i8, -1i8, 1usize, 0i8);
    let mut symmetric: SymmetricSets = Vec::new();
    let mut asymmetric: AsymmetricSets = Vec::new();
    let sbyte = |n: &Node| -> Result<i8> {
        Ok(range(parse_int(n)?, -128, Some(127), &n.original_name)? as i8)
    };
    let chars = |s: &str| -> Vec<u8> { s.trim().bytes().collect() };
    for n in node.multi()? {
        match n.name.as_str() {
            "characters" => characters = n.single()?.to_string(),
            "identity" => identity = sbyte(n)? as i32,
            "mismatch" => mismatch = sbyte(n)? as i32,
            "gapstart" => gap_start = sbyte(n)?,
            "gapextend" => gap_extend = sbyte(n)?,
            "patchlength" => {
                patch_length = range(parse_int(n)?, 0, Some(10), "PatchLength")? as usize
            }
            "swap" => swap = sbyte(n)?,
            "name" => {}
            "symmetric sets" => {
                let (mut score, mut sets) = (0i8, Vec::new());
                for inner in n.multi()? {
                    match inner.name.as_str() {
                        "score" => score = sbyte(inner)?,
                        "sets" => {
                            sets = inner
                                .single()?
                                .split('\n')
                                .map(|s| {
                                    if s.trim().starts_with('-') {
                                        Vec::new()
                                    } else {
                                        s.split('-').next().unwrap().split(',').map(chars).collect()
                                    }
                                })
                                .collect()
                        }
                        _ => return Err(unsupported(inner, "Symmetric sets")),
                    }
                }
                if score == 0 || sets.is_empty() {
                    return Err("Symmetric sets need a Score and Sets".to_string());
                }
                symmetric.push((score, sets));
            }
            "asymmetric sets" => {
                let (mut score, mut sets) = (0i8, Vec::new());
                for inner in n.multi()? {
                    match inner.name.as_str() {
                        "score" => score = sbyte(inner)?,
                        "sets" => {
                            for s in inner.single()?.split('\n') {
                                if s.trim().starts_with('-') {
                                    sets.push((Vec::new(), Vec::new()));
                                    continue;
                                }
                                let temp: Vec<Vec<Vec<u8>>> = s
                                    .splitn(2, "->")
                                    .map(|s0| {
                                        s0.split('-')
                                            .next()
                                            .unwrap()
                                            .split(',')
                                            .map(chars)
                                            .collect()
                                    })
                                    .collect();
                                if temp.len() < 2 {
                                    return Err(format!("Invalid asymmetric set line '{}'", s));
                                }
                                sets.push((temp[0].clone(), temp[1].clone()));
                            }
                        }
                        _ => return Err(unsupported(inner, "Asymmetric sets")),
                    }
                }
                if score == 0 || sets.is_empty() {
                    return Err("Asymmetric sets need a Score and Sets".to_string());
                }
                asymmetric.push((score, sets));
            }
            _ => return Err(unsupported(n, "Alphabet")),
        }
    }
    if characters.is_empty() {
        return Err(
            "Alphabet: only 'Characters' (identity) alphabets are supported by the minimal parser"
                .to_string(),
        );
    }
    let alphabet: Vec<u8> = characters.bytes().collect();
    for (_, sets) in &symmetric {
        for set in sets {
            for seq in set {
                if seq.iter().any(|c| !alphabet.contains(c)) {
                    return Err(format!(
                        "AminoAcid not in Alphabet: {}",
                        String::from_utf8_lossy(seq)
                    ));
                }
            }
        }
    }
    for (_, sets) in &asymmetric {
        for (a, b) in sets {
            for seq in a.iter().chain(b.iter()) {
                if seq.iter().any(|c| !alphabet.contains(c)) {
                    return Err(format!(
                        "AminoAcid not in Alphabet: {}",
                        String::from_utf8_lossy(seq)
                    ));
                }
            }
        }
    }
    Ok(Arc::new(ScoringMatrix::identity_matrix(
        &alphabet,
        &symmetric,
        &asymmetric,
        identity as i8,
        mismatch as i8,
        gap_start,
        gap_extend,
        swap,
        patch_length,
        b'.',
    )))
}

fn parse_gap(n: &Node) -> Result<u32> {
    let s = n.single()?;
    if let Some(b) = parse_bool(s) {
        Ok(if b { 20 } else { 0 })
    } else {
        s.trim()
            .parse::<u32>()
            .map_err(|_| format!("Incorrect {} definition", n.original_name))
    }
}

fn parse_segment(
    filter: &mut NameFilter,
    node: &Node,
    alphabet: &Option<Arc<ScoringMatrix>>,
) -> Result<SegmentValue> {
    let mut path = String::new();
    let mut path_context = node.context.clone();
    let mut seg = SegmentValue {
        name: String::new(),
        scoring: ScoringParameter::Absolute,
        gap_head: 0,
        gap_tail: 0,
        templates: Vec::new(),
    };
    let mut name = None;
    let mut identifier = Regex::new("(.*)").unwrap();
    for n in node.multi()? {
        match n.name.as_str() {
            "path" => {
                path = trim_path(n.single()?);
                path_context = n.context.clone();
            }
            "name" => name = Some(n.single()?.to_string()),
            "identifier" => {
                identifier = Regex::new(n.single()?.trim())
                    .map_err(|e| format!("RegEx is invalid: {}", e))?;
                if identifier.captures_len() <= 1 {
                    return Err(
                        "RegEx is invalid: the given RegEx has no capturing groups.".to_string()
                    );
                }
            }
            "gaphead" => seg.gap_head = parse_gap(n)?,
            "gaptail" => seg.gap_tail = parse_gap(n)?,
            _ => return Err(unsupported(n, "Segment")),
        }
    }
    seg.name = name.ok_or("Segment: missing parameter 'Name'")?;
    if path.trim().is_empty() {
        return Err("Segment: missing parameter 'Path'".to_string());
    }
    let alphabet = alphabet
        .as_ref()
        .ok_or("Segment: missing parameter 'Alphabet'")?;
    let file = full_path(&path, &path_context);
    seg.templates = if path.ends_with(".fasta") {
        open_reads::fasta(filter, &file, &seg.name, &identifier, alphabet)?
    } else if path.ends_with(".txt") {
        open_reads::simple(filter, &file, &seg.name, alphabet)?
    } else {
        return Err(format!(
            "Invalid file format for segment '{}' (minimal parser: .fasta or .txt)",
            path
        ));
    };
    Ok(seg)
}

fn parse_template_matching(
    filter: &mut NameFilter,
    node: &Node,
) -> Result<TemplateMatchingParameter> {
    let mut tm = TemplateMatchingParameter {
        alphabet: None,
        cutoff_score: 10.0,
        enforce_unique: 1.0,
        enforce_unique_localised: true,
        force_germline_isoleucine: true,
        build_tree: true,
        ambiguity_threshold: 0.75,
        segments: Vec::new(),
    };
    for n in node.multi()? {
        match n.name.as_str() {
            "cutoffscore" => tm.cutoff_score = range(parse_double(n)?, 0.0, None, "CutoffScore")?,
            "alphabet" => tm.alphabet = Some(parse_alphabet(n)?),
            "ambiguitythreshold" => {
                tm.ambiguity_threshold =
                    range(parse_double(n)?, 0.0, Some(1.0), "AmbiguityThreshold")?
            }
            "enforceunique" => tm.enforce_unique = parse_enforce_unique(n)?,
            "enforceuniquelocalised" => {
                tm.enforce_unique_localised =
                    parse_bool(n.single()?).ok_or("Incorrect Boolean definition")?
            }
            "forcegermlineisoleucine" => {
                tm.force_germline_isoleucine =
                    parse_bool(n.single()?).ok_or("Incorrect Boolean definition")?
            }
            "buildtree" => {
                tm.build_tree = parse_bool(n.single()?).ok_or("Incorrect Boolean definition")?
            }
            "segments" => {
                let mut outer = Vec::new();
                for segment in n.multi()? {
                    if segment.name == "segment" {
                        outer.push(parse_segment(filter, segment, &tm.alphabet)?);
                    } else {
                        let mut children: Vec<SegmentValue> = Vec::new();
                        for sub in segment.multi()? {
                            let s = parse_segment(filter, sub, &tm.alphabet)?;
                            if children.iter().any(|c| c.name == s.name) || s.name.contains('*') {
                                return Err(format!("Invalid segment name '{}'", s.name));
                            }
                            children.push(s);
                        }
                        tm.segments.push((segment.original_name.clone(), children));
                    }
                }
                if !outer.is_empty() {
                    tm.segments.push((String::new(), outer));
                }
            }
            _ => return Err(unsupported(n, "TemplateMatching")),
        }
    }
    if tm.segments.len() > 1 && tm.segments.iter().any(|g| g.0.is_empty()) {
        return Err(
            "You cannot define a single segment when there are also segment groups defined."
                .to_string(),
        );
    }
    if tm.alphabet.is_none() {
        return Err("TemplateMatching: missing parameter 'Alphabet'".to_string());
    }
    if tm.segments.is_empty() {
        return Err("TemplateMatching: missing parameter 'Any segment'".to_string());
    }
    Ok(tm)
}

fn parse_recombine(node: &Node) -> Result<(RecombineParameter, Vec<Node>)> {
    let mut rec = RecombineParameter {
        cutoff_score: 10.0,
        enforce_unique: None,
        enforce_unique_localised: false,
        force_germline_isoleucine: Trilean::Unspecified,
        n: 1,
        order: Vec::new(),
        decoy: false,
    };
    let mut order = Vec::new();
    for n in node.multi()? {
        match n.name.as_str() {
            "n" => rec.n = range(parse_int(n)?, 1, None, "N")? as usize,
            "order" => match &n.value {
                Value::Single(_) => order.push(n.clone()),
                Value::Multi(v) => order.extend(v.iter().cloned()),
            },
            "cutoffscore" => rec.cutoff_score = range(parse_double(n)?, 0.0, None, "CutoffScore")?,
            "enforceunique" => rec.enforce_unique = Some(parse_enforce_unique(n)?),
            "enforceuniquelocalised" => {
                rec.enforce_unique_localised =
                    parse_bool(n.single()?).ok_or("Incorrect Boolean definition")?
            }
            "forcegermlineisoleucine" => {
                rec.force_germline_isoleucine =
                    if parse_bool(n.single()?).ok_or("Incorrect Boolean definition")? {
                        Trilean::True
                    } else {
                        Trilean::False
                    }
            }
            "decoy" => rec.decoy = parse_bool(n.single()?).ok_or("Incorrect Boolean definition")?,
            _ => return Err(unsupported(n, "Recombine")),
        }
    }
    Ok((rec, order))
}

/// `Enum.TryParse<HeckLib.masspec.Spectrum.FragmentationType>(value, ignoreCase: true)` then `ToString()`.
fn parse_fragmentation_type(value: &str) -> Result<String> {
    const NAMES: [&str; 11] = ["None", "PQD", "CID", "HCD", "ECD", "ETD", "UVPD", "UVPDplus", "EThcD", "ETciD", "All"];
    let mut combined: i64 = 0;
    for part in value.split(',') {
        let p = part.trim();
        let v = if let Ok(n) = p.parse::<i64>() {
            n
        } else {
            NAMES.iter().position(|n| n.eq_ignore_ascii_case(p)).ok_or_else(|| format!("Not a valid option for FragmentationMethod: '{}'. Valid options are: {}", value, NAMES.join(", ")))? as i64
        };
        combined |= v;
    }
    Ok(match usize::try_from(combined).ok().and_then(|i| NAMES.get(i)) {
        Some(n) => n.to_string(),
        None => combined.to_string(),
    })
}

fn parse_casanovo(n: &Node) -> Result<CasanovoSettings> {
    let mut c = CasanovoSettings {
        path: PathBuf::new(),
        name: String::new(),
        cutoff_score: 0.0,
        filter_ppm: -1,
        fragmentation_method: "All".to_string(),
    };
    for v in n.multi()? {
        match v.name.as_str() {
            "path" => {
                c.path = full_path(v.single()?, &v.context);
                if !c.path.exists() {
                    return Err(format!("Could not find file '{}'", c.path.display()));
                }
            }
            "name" => c.name = v.single()?.to_string(),
            "cutoffscore" => {
                c.cutoff_score = range(parse_double(v)?, -1.0, Some(1.0), "CutoffScore")?
            }
            "filterppm" => c.filter_ppm = range(parse_int(v)?, 0, None, "FilterPPM")?,
            // Only used to load raw data (out of scope); accepted without effect.
            // Only used for raw data in Stitch, but shown in the HTML report of each read.
            "fragmentationmethod" => c.fragmentation_method = parse_fragmentation_type(v.single()?)?,
            "rawdatadirectory" => {
                return Err("RawDataDirectory needs raw data (out of scope)".to_string())
            }
            "xledisambiguation" => {
                if parse_bool(v.single()?) == Some(true) {
                    return Err("XleDisambiguation needs raw data (out of scope)".to_string());
                }
            }
            _ => return Err(unsupported(v, "Casanovo")),
        }
    }
    if c.name.trim().is_empty() || c.path.as_os_str().is_empty() {
        return Err("Casanovo: missing Path or Name".to_string());
    }
    Ok(c)
}

fn parse_peaks(n: &Node) -> Result<PeaksSettings> {
    let mut p = PeaksSettings {
        path: PathBuf::new(),
        name: String::new(),
        format: PeaksFileFormat::x_plus(),
        cutoff_alc: 90,
        local_cutoff_alc: -1,
        min_length_patch: -1,
        separator: ',',
        decimal_separator: '.',
        raw_data_directory: None,
        xle_disambiguation: false,
    };
    let mut format_set = false;
    for v in n.multi()? {
        match v.name.as_str() {
            "path" => {
                p.path = full_path(v.single()?, &v.context);
                if !p.path.exists() {
                    return Err(format!("Could not find file '{}'", p.path.display()));
                }
            }
            "name" => p.name = v.single()?.to_string(),
            "format" => {
                if v.single()?.to_lowercase() != "x+" {
                    return Err(
                        "Only PEAKS format 'X+' is supported by the minimal parser".to_string()
                    );
                }
                format_set = true;
            }
            "cutoffalc" => p.cutoff_alc = range(parse_int(v)?, 0, Some(100), "CutoffALC")?,
            "separator" => p.separator = v.single()?.chars().next().ok_or("Invalid Character")?,
            "decimalseparator" => {
                p.decimal_separator = v.single()?.chars().next().ok_or("Invalid Character")?
            }
            "xledisambiguation" => {
                if parse_bool(v.single()?) == Some(true) {
                    return Err("XleDisambiguation needs raw data (out of scope)".to_string());
                }
            }
            _ => return Err(unsupported(v, "Peaks")),
        }
    }
    if !format_set {
        return Err(
            "Only PEAKS format 'X+' is supported by the minimal parser (default 'X' is not)"
                .to_string(),
        );
    }
    if p.name.trim().is_empty() || p.path.as_os_str().is_empty() {
        return Err("Peaks: missing Path or Name".to_string());
    }
    Ok(p)
}

fn parse_report(n: &Node, folder: &mut Option<PathBuf>, files: &mut Vec<ReportFile>) -> Result<()> {
    let output_type = |v: &Node| -> Result<OutputType> {
        match v.single()?.to_lowercase().as_str() {
            "templatematching" => Ok(OutputType::TemplateMatching),
            "recombine" => Ok(OutputType::Recombine),
            _ => Err("Not a valid option for OutputType".to_string()),
        }
    };
    for r in n.multi()? {
        match r.name.as_str() {
            "folder" => *folder = Some(full_path(r.single()?, &r.context)),
            "html" => {
                let mut path = String::new();
                for v in r.multi()? {
                    match v.name.as_str() {
                        "path" => path = trim_path(v.single()?),
                        _ => return Err(unsupported(v, "Html")),
                    }
                }
                files.push(ReportFile::Html(path));
            }
            "fasta" => {
                let (mut path, mut minimal_score, mut ot) =
                    (String::new(), 0, OutputType::TemplateMatching);
                for v in r.multi()? {
                    match v.name.as_str() {
                        "path" => path = trim_path(v.single()?),
                        "minimalscore" => {
                            minimal_score = range(parse_int(v)?, 0, None, "MinimalScore")?
                        }
                        "outputtype" => ot = output_type(v)?,
                        _ => return Err(unsupported(v, "Fasta")),
                    }
                }
                files.push(ReportFile::Fasta {
                    path,
                    minimal_score,
                    output_type: ot,
                });
            }
            "csv" => {
                let (mut path, mut ot) = (String::new(), OutputType::TemplateMatching);
                for v in r.multi()? {
                    match v.name.as_str() {
                        "path" => path = trim_path(v.single()?),
                        "outputtype" => ot = output_type(v)?,
                        _ => return Err(unsupported(v, "CSV")),
                    }
                }
                files.push(ReportFile::Csv {
                    path,
                    output_type: ot,
                });
            }
            _ => return Err(unsupported(r, "Report")),
        }
    }
    Ok(())
}

/// `ParseCommandFile.Batch`
pub fn parse(path: &Path) -> Result<Run> {
    let batchfile = std::path::absolute(path).map_err(|e| e.to_string())?;
    let (nodes, included_files) = tokenize_file(&batchfile, vec![batchfile.clone()])?;
    let batchfile_source = open_reads::parsed_file(&batchfile, "Batchfile")?;
    let mut name_filter = NameFilter::new();
    let mut runname = String::new();
    let mut max_cores = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let mut input = Vec::new();
    let mut tm = None;
    let mut rec = None;
    let mut order_groups = Vec::new();
    let mut folder = None;
    let mut files = Vec::new();
    let mut version = false;

    for n in &nodes {
        match n.name.as_str() {
            "runname" => runname = n.single()?.to_string(),
            "version" => {
                let v = parse_double(n)?;
                if !(1.0..2.0).contains(&v) {
                    return Err("Unsupported batchfile version".to_string());
                }
                version = true;
            }
            "maxcores" => max_cores = range(parse_int(n)?, 0, None, "MaxCores")? as usize,
            "input" => {
                for i in n.multi()? {
                    match i.name.as_str() {
                        "peaks" => input.push(InputFile::Peaks(parse_peaks(i)?)),
                        "casanovo" => input.push(InputFile::Casanovo(parse_casanovo(i)?)),
                        _ => return Err(unsupported(i, "Input")),
                    }
                }
            }
            "templatematching" => tm = Some(parse_template_matching(&mut name_filter, n)?),
            "recombine" => {
                let (r, o) = parse_recombine(n)?;
                rec = Some(r);
                order_groups = o;
            }
            "report" => parse_report(n, &mut folder, &mut files)?,
            _ => return Err(unsupported(n, "Batchfile")),
        }
    }
    if runname.trim().is_empty() {
        runname = batchfile.file_stem().unwrap().to_string_lossy().to_string();
    }
    let mut tm = tm.ok_or("Missing parameter 'TemplateMatching'")?;
    if files.is_empty() {
        return Err("Missing parameter 'Any report parameter'".to_string());
    }
    if rec.is_none()
        && files.iter().any(|f| {
            matches!(
                f,
                ReportFile::Fasta {
                    output_type: OutputType::Recombine,
                    ..
                } | ReportFile::Csv {
                    output_type: OutputType::Recombine,
                    ..
                }
            )
        })
    {
        return Err("Missing parameter 'Recombine'".to_string());
    }
    if !version {
        return Err("No version specified".to_string());
    }

    // Recombination order
    if let Some(rec) = &mut rec {
        for (group_name, segments) in &tm.segments {
            if group_name.to_lowercase() == "decoy" {
                continue;
            }
            let order = order_groups
                .iter()
                .find(|o| o.original_name == *group_name)
                .ok_or_else(|| {
                    format!(
                        "Missing order definition for template group \"{}\"",
                        group_name
                    )
                })?;
            let mut s: Vec<char> = order.single()?.chars().collect();
            let mut out = Vec::new();
            loop {
                while s.first().is_some_and(|c| c.is_whitespace()) {
                    s.remove(0);
                }
                if s.is_empty() {
                    break;
                }
                let mut matched = false;
                for (j, seg) in segments.iter().enumerate() {
                    let name: Vec<char> = seg.name.chars().collect();
                    let len = name.len();
                    if s.starts_with(&name)
                        && (s.len() == len || s[len].is_whitespace() || s[len] == '*')
                    {
                        s.drain(..len);
                        out.push(OrderPiece::Template(j));
                        matched = true;
                        break;
                    }
                }
                if matched {
                    continue;
                }
                if s[0] == '*' {
                    s.remove(0);
                    out.push(OrderPiece::Gap);
                } else {
                    return Err("Invalid order: valid options are a name of a template, a gap ('*') or whitespace.".to_string());
                }
            }
            rec.order.push(out);
        }
        if !rec.order.is_empty() {
            let expected = tm.segments.len()
                - usize::from(tm.segments.iter().any(|g| g.0.is_empty()))
                - usize::from(tm.segments.iter().any(|g| g.0.to_lowercase() == "decoy"));
            if expected != rec.order.len() {
                return Err("Invalid segment groups definition".to_string());
            }
            let mut offset = 0;
            for i in 0..tm.segments.len() {
                if tm.segments[i].0.to_lowercase() == "decoy" {
                    offset += 1;
                    continue;
                }
                let index = i - offset;
                let mut last: i64 = -2;
                for piece in &rec.order[index] {
                    match piece {
                        OrderPiece::Gap => {
                            if last < 0 {
                                return Err("Invalid order: gaps cannot start an order or follow each other".to_string());
                            }
                            tm.segments[i].1[last as usize].gap_tail = 20;
                            last = -1;
                        }
                        OrderPiece::Template(db) => {
                            if last == -1 {
                                tm.segments[i].1[*db].gap_head = 20;
                            }
                            last = *db as i64;
                        }
                    }
                }
                if last < 0 {
                    return Err(
                        "Invalid order: an order definition cannot be empty or end with a gap"
                            .to_string(),
                    );
                }
            }
        }
    }

    // Prepare the input (TemplateMatching alphabet)
    let alphabet = tm.alphabet.clone().unwrap();
    let mut raw = Vec::new();
    for f in &input {
        raw.push(match f {
            InputFile::Peaks(p) => open_reads::peaks(&mut name_filter, p, &alphabet)?,
            InputFile::Casanovo(c) => open_reads::casanovo(&mut name_filter, c, &alphabet)?,
        });
    }
    let reads = open_reads::clean_up_input(raw, &alphabet, &mut name_filter)?;

    // GapTail / GapHead
    if !alphabet.contains(b'X')
        && tm
            .segments
            .iter()
            .flat_map(|g| g.1.iter())
            .any(|s| s.gap_head > 0 || s.gap_tail > 0)
    {
        return Err("Invalid AminoAcid 'X' for GapHead/GapTail".to_string());
    }
    for db in tm.segments.iter_mut().flat_map(|g| g.1.iter_mut()) {
        for read in db.templates.iter_mut() {
            if db.gap_tail > 0 {
                let len = read.sequence.len();
                read.sequence
                    .update_sequence(len, 0, &vec![b'X'; db.gap_tail as usize], "GapTail");
                if let ReadKind::Fasta {
                    annotated: Some(a), ..
                } = &mut read.kind
                {
                    a.last_mut()
                        .expect("annotated sequence")
                        .1
                        .push_str(&"X".repeat(db.gap_tail as usize));
                }
            }
            if db.gap_head > 0 {
                read.sequence
                    .update_sequence(0, 0, &vec![b'X'; db.gap_head as usize], "GapHead");
                if let ReadKind::Fasta {
                    annotated: Some(a), ..
                } = &mut read.kind
                {
                    let first = a.first_mut().expect("annotated sequence");
                    first.1 = format!("{}{}", "X".repeat(db.gap_head as usize), first.1);
                }
            }
        }
    }

    let report_folder = folder.unwrap_or_else(|| batchfile.parent().unwrap().to_path_buf());
    Ok(Run {
        runname,
        max_cores,
        batchfile,
        input,
        template_matching: tm,
        recombine: rec,
        report_folder,
        report_files: files,
        name_filter,
        batchfile_source,
        included_files,
        reads,
    })
}
