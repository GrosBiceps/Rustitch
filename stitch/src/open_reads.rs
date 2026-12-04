//! Port of `OpenReads/OpenReads.cs` (Simple, Fasta, Peaks, CleanUpInput), `OpenReads/FileFormat.cs`
//! and `ReadFormat.Peaks.ParseLine`.

use std::path::Path;
use std::sync::Arc;

use indexmap::IndexMap;
use regex::Regex;

use crate::helper::{from_sloppy_pro_forma, Annotation};
use crate::read::{NameFilter, PeaksMeta, Read, ReadKind, ReadSequence};
use crate::scoring_matrix::ScoringMatrix;

pub type Result<T> = std::result::Result<T, String>;

/// `File.ReadAllText` (UTF-8, BOM stripped) + `ParseHelper.SplitInLines`.
pub fn read_lines(path: &Path) -> Result<Vec<String>> {
    let bytes = std::fs::read(path)
        .map_err(|e| format!("Could not open file '{}': {}", path.display(), e))?;
    let bytes = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(&bytes);
    let text = String::from_utf8_lossy(bytes).to_string();
    Ok(split_in_lines(&text))
}

pub fn split_in_lines(text: &str) -> Vec<String> {
    let n = text.find('\n');
    let r = text.find('\r');
    let split = |sep: &str| text.split(sep).map(|s| s.to_string()).collect::<Vec<_>>();
    match (n, r) {
        (None, None) => vec![text.to_string()],
        (Some(_), None) => split("\n"),
        (None, Some(_)) => split("\r"),
        (Some(n), Some(r)) => {
            let b = text.as_bytes();
            if n < r && b.get(n + 1) == Some(&b'\r') {
                split("\n\r")
            } else if r < n && b.get(r + 1) == Some(&b'\n') {
                split("\r\n")
            } else if n < r {
                split("\n")
            } else {
                split("\r")
            }
        }
    }
}

fn from_string(input: &str, alphabet: &ScoringMatrix, context: &str) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(input.len());
    for c in input.chars() {
        if !c.is_ascii() || !alphabet.contains(c as u8) {
            return Err(format!("AminoAcid not in alphabet: the aminoacid '{}' does not exist in the used alphabet ({})", c, context));
        }
        out.push(c as u8);
    }
    Ok(out)
}

/// `OpenReads.Simple`
pub fn simple(filter: &mut NameFilter, path: &Path, alphabet: &ScoringMatrix) -> Result<Vec<Read>> {
    let lines = read_lines(path)?;
    let mut reads = Vec::new();
    for (i, content) in lines.iter().enumerate() {
        if content.is_empty() || content.starts_with('#') {
            continue;
        }
        let mut r = Read::simple(
            from_string(content.trim(), alphabet, content)?,
            Some(filter),
            "R",
            None,
        );
        r.line = Some(i);
        reads.push(r);
    }
    Ok(reads)
}

/// `OpenReads.Fasta`
pub fn fasta(
    filter: &mut NameFilter,
    path: &Path,
    parse_identifier: &Regex,
    alphabet: &ScoringMatrix,
) -> Result<Vec<Read>> {
    let lines = read_lines(path)?;
    let mut reads = Vec::new();
    let mut identifier_line = String::new();
    let mut sequence = String::new();
    let mut finish = |identifier_line: &str, sequence: &str, reads: &mut Vec<Read>| -> Result<()> {
        let caps = parse_identifier.captures(identifier_line).ok_or_else(|| {
            format!(
                "Header line does not match RegEx: '{}' in {}",
                identifier_line,
                path.display()
            )
        })?;
        let groups = parse_identifier.captures_len();
        let meta = if groups == 3 {
            Read::fasta(
                caps.get(1).map_or("", |m| m.as_str()),
                identifier_line,
                filter,
                Some(caps.get(2).map_or("", |m| m.as_str())),
            )
        } else if groups == 2 {
            Read::fasta(
                caps.get(1).map_or("", |m| m.as_str()),
                identifier_line,
                filter,
                None,
            )
        } else {
            return Err("Identifier Regex has invalid number of capturing groups".to_string());
        };
        reads.push(parse_annotated_fasta(sequence, meta, alphabet)?);
        Ok(())
    };
    for line in &lines {
        if line.is_empty() {
            continue;
        }
        if line.starts_with('>') {
            if !identifier_line.is_empty() {
                finish(&identifier_line, &sequence, &mut reads)?;
            }
            identifier_line = line.strip_prefix('>').unwrap_or(line).trim().to_string();
            sequence = String::new();
        } else {
            sequence.push_str(line);
        }
    }
    if !identifier_line.is_empty() {
        finish(&identifier_line, &sequence, &mut reads)?;
    }
    Ok(reads)
}

/// `OpenReads.ParseAnnotatedFasta`
pub fn parse_annotated_fasta(line: &str, mut meta: Read, alphabet: &ScoringMatrix) -> Result<Read> {
    let chars: Vec<char> = line.chars().collect();
    let mut plain = String::new();
    let mut annotated: Vec<(Annotation, String)> = Vec::new();
    let mut current = String::new();
    let mut cdr = [0usize; 3];
    let remove_ws = |s: &[char]| -> String { s.iter().filter(|c| !c.is_whitespace()).collect() };
    let find = |c: char, from: usize| -> usize {
        (from..chars.len())
            .find(|i| chars[*i] == c)
            .expect("unclosed annotation")
    };
    let mut i = 0;
    while i < chars.len() {
        if chars[i] == '(' {
            if !current.is_empty() {
                annotated.push((Annotation::None, std::mem::take(&mut current)));
            }
            i += 1;
            let space = find(' ', i);
            let close = find(')', i);
            let seq = remove_ws(&chars[space + 1..close]);
            let annotation = Annotation::parse(&remove_ws(&chars[i..space]));
            annotated.push((annotation, seq.clone()));
            plain.push_str(&seq);
            i = close;
            let n = annotated.len();
            if annotation.is_any_cdr()
                && !(n >= 3
                    && annotated[n - 3].0 == annotation
                    && annotated[n - 2].0 == Annotation::PossibleGlycan)
            {
                match annotation {
                    Annotation::Cdr1 => cdr[0] += 1,
                    Annotation::Cdr2 => cdr[1] += 1,
                    Annotation::Cdr3 => cdr[2] += 1,
                    _ => {}
                }
            }
        } else if !chars[i].is_whitespace() {
            current.push(chars[i]);
            plain.push(chars[i]);
        }
        i += 1;
    }
    if !current.trim().is_empty() {
        annotated.push((Annotation::None, current));
    }
    let invalid: String = plain
        .chars()
        .filter(|c| !"ACDEFGHIKLMNOPQRSTUVWY".contains(c.to_ascii_uppercase()))
        .collect();
    if !invalid.is_empty() {
        return Err(format!(
            "Sequence contains invalid characters: \"{}\" ({})",
            invalid, meta.identifier
        ));
    }
    // Multiple copies of a CDR is only a warning in C#.
    if let ReadKind::Fasta { annotated: a, .. } = &mut meta.kind {
        *a = Some(annotated);
    }
    let seq = from_string(&plain, alphabet, &meta.identifier)?;
    let n = seq.len();
    meta.sequence = ReadSequence::new(seq, vec![1.0; n]);
    Ok(meta)
}

/// `PeaksFileFormat`: column indices, -1 = absent.
#[derive(Clone, Debug)]
pub struct PeaksFileFormat {
    pub fraction: i32,
    pub source_file: i32,
    pub feature: i32,
    pub scan: i32,
    pub peptide: i32,
    pub tag_length: i32,
    pub de_novo_score: i32,
    pub alc: i32,
    pub length: i32,
    pub mz: i32,
    pub z: i32,
    pub rt: i32,
    pub predicted_rt: i32,
    pub area: i32,
    pub mass: i32,
    pub ppm: i32,
    pub ptm: i32,
    pub local_confidence: i32,
    pub tag: i32,
    pub mode: i32,
}

impl PeaksFileFormat {
    pub fn x_plus() -> PeaksFileFormat {
        PeaksFileFormat {
            fraction: 0,
            source_file: 1,
            feature: 2,
            peptide: 3,
            scan: 4,
            tag_length: 5,
            de_novo_score: 6,
            alc: 7,
            length: 8,
            mz: 9,
            z: 10,
            rt: 11,
            predicted_rt: 12,
            area: 13,
            mass: 14,
            ppm: 15,
            ptm: 16,
            local_confidence: 17,
            tag: 18,
            mode: 19,
        }
    }
}

#[derive(Clone, Debug)]
pub struct PeaksSettings {
    pub path: std::path::PathBuf,
    pub name: String,
    pub format: PeaksFileFormat,
    pub cutoff_alc: i32,
    pub local_cutoff_alc: i32,
    pub min_length_patch: i32,
    pub separator: char,
    pub decimal_separator: char,
    pub raw_data_directory: Option<String>,
    pub xle_disambiguation: bool,
}

/// `int.TryParse` (NumberStyles.Integer: whitespace + leading sign).
fn parse_int(s: &str) -> Option<i32> {
    let t = s.trim();
    let t = t.strip_prefix('+').unwrap_or(t);
    t.parse::<i32>().ok()
}

/// `double.TryParse` with en-GB culture (NumberStyles.Float | AllowThousands).
pub fn parse_double(s: &str) -> Option<f64> {
    let t: String = s.trim().chars().filter(|c| *c != ',').collect();
    let t = t.strip_prefix('+').unwrap_or(&t).to_string();
    if t.is_empty()
        || t.chars()
            .any(|c| !(c.is_ascii_digit() || matches!(c, '.' | '-' | 'e' | 'E' | '+')))
    {
        return None;
    }
    t.parse::<f64>().ok()
}

/// `ParseHelper.SplitLine`: trimmed fields.
fn split_line(line: &str, sep: char) -> Vec<String> {
    line.split(sep).map(|s| s.trim().to_string()).collect()
}

/// `ReadFormat.Peaks.ParseLine`. Returns Ok(None) for an empty line.
fn peaks_parse_line(
    line: &str,
    linenumber: usize,
    settings: &PeaksSettings,
    filter: &mut NameFilter,
    alphabet: &ScoringMatrix,
) -> Result<Option<Read>> {
    let pf = &settings.format;
    let fields = split_line(line, settings.separator);
    if line.trim().is_empty() {
        return Ok(None);
    }
    let err = |msg: &str| {
        Err(format!(
            "{} (line {} of {})",
            msg,
            linenumber + 1,
            settings.path.display()
        ))
    };
    if fields.len() < 5 {
        return err(&format!(
            "Line has too low amount of fields ({})",
            fields.len()
        ));
    }
    let exists = |pos: i32| pos >= 0 && (pos as usize) < fields.len();
    let field = |pos: i32| fields[pos as usize].replace(settings.decimal_separator, ".");
    if !(pf.scan >= 0 && exists(pf.scan)) {
        return err("Each Peaks line needs a ScanID to use as an identifier");
    }
    if !(pf.peptide >= 0 && exists(pf.peptide)) {
        return err("Each Peaks line needs a Peptide to use as an identifier");
    }
    let original_peptide = fields[pf.peptide as usize].clone();
    let bare: String = original_peptide
        .chars()
        .filter(|c| c.is_uppercase() && c.is_alphabetic())
        .collect();
    let sequence = from_string(&bare, alphabet, &original_peptide)?;
    let mut read = Read::peaks(sequence, &fields[pf.scan as usize], filter);
    read.line = Some(linenumber);
    let mut meta = PeaksMeta {
        de_novo_score: -1,
        confidence: -1.0,
        mass_over_charge: -1.0,
        charge: -1,
        retention_time: -1.0,
        area: -1.0,
        mass: -1.0,
        parts_per_million: -1.0,
        ..Default::default()
    };
    let tag = from_sloppy_pro_forma(&original_peptide).ok_or_else(|| {
        "The given sequence could not be made into a valid ProForma sequence.".to_string()
    })?;
    meta.original_tag = Some(tag.0);
    meta.xle_disambiguation = settings.xle_disambiguation;
    let int = |pos: i32| {
        parse_int(&field(pos)).ok_or_else(|| {
            format!(
                "Not a valid integer: '{}' (line {})",
                fields[pos as usize],
                linenumber + 1
            )
        })
    };
    let dbl = |pos: i32| {
        parse_double(&field(pos)).ok_or_else(|| {
            format!(
                "Not a valid number: '{}' (line {})",
                fields[pos as usize],
                linenumber + 1
            )
        })
    };
    let missing = |pos: i32| {
        format!(
            "Line misses field {} while this is necessary in this peaks format.",
            pos
        )
    };
    macro_rules! opt {
        ($pos:expr, $body:expr) => {
            if $pos >= 0 {
                if !exists($pos) {
                    return Err(missing($pos));
                }
                $body
            }
        };
    }
    opt!(
        pf.fraction,
        meta.fraction = Some(fields[pf.fraction as usize].clone())
    );
    opt!(pf.source_file, {
        let dir = settings.raw_data_directory.clone().unwrap_or_default();
        let prefix = if dir.trim().is_empty() {
            String::new()
        } else if dir.ends_with('\\') {
            dir.clone()
        } else {
            format!("{}\\", dir)
        };
        meta.source_file = Some(prefix + fields[pf.source_file as usize].trim_matches('"'));
    });
    if settings.raw_data_directory.is_some() {
        meta.raw_data_directory_set = true;
    }
    opt!(
        pf.feature,
        meta.feature = Some(fields[pf.feature as usize].clone())
    );
    opt!(
        pf.scan,
        meta.scan_id = Some(
            fields[pf.scan as usize]
                .split(';')
                .next()
                .unwrap()
                .to_string()
        )
    );
    opt!(
        pf.de_novo_score,
        meta.de_novo_score = int(pf.de_novo_score)?
    );
    opt!(pf.alc, meta.confidence = dbl(pf.alc)?);
    opt!(pf.mz, meta.mass_over_charge = dbl(pf.mz)?);
    opt!(pf.z, meta.charge = int(pf.z)?);
    opt!(pf.rt, meta.retention_time = dbl(pf.rt)?);
    opt!(
        pf.predicted_rt,
        meta.predicted_retention_time = Some(fields[pf.predicted_rt as usize].clone())
    );
    opt!(
        pf.area,
        meta.area = parse_double(&field(pf.area)).unwrap_or(0.0)
    );
    opt!(pf.mass, meta.mass = dbl(pf.mass)?);
    opt!(pf.ppm, meta.parts_per_million = dbl(pf.ppm)?);
    opt!(pf.ptm, meta.ptm = Some(fields[pf.ptm as usize].clone()));
    opt!(pf.local_confidence, {
        let text = &fields[pf.local_confidence as usize];
        let mut lc = Vec::new();
        for x in text.split(' ') {
            let v = parse_int(x).ok_or_else(|| {
                "Local confidence invalid: one of the confidences is not a number".to_string()
            })?;
            lc.push(v as f64 / 100.0);
        }
        if !read.sequence.set_positional_score(lc) {
            return err("Local confidence invalid: the length of the local confidence is not equal to the length of the sequence");
        }
    });
    opt!(
        pf.mode,
        meta.fragmentation_mode = Some(fields[pf.mode as usize].clone())
    );
    if meta.area != 0.0 {
        let p_area = meta.area.log10();
        if p_area < filter.minimal_peaks_area {
            filter.minimal_peaks_area = p_area;
        }
        if p_area > filter.maximal_peaks_area {
            filter.maximal_peaks_area = p_area;
        }
    }
    read.total_area = meta.area;
    read.kind = ReadKind::Peaks(Box::new(meta));
    Ok(Some(read))
}

/// `OpenReads.Peaks` (no DeNovoMatchIons, no local parameters).
pub fn peaks(
    filter: &mut NameFilter,
    settings: &PeaksSettings,
    alphabet: &ScoringMatrix,
) -> Result<Vec<Read>> {
    let lines = read_lines(&settings.path)?;
    let mut reads = Vec::new();
    for linenumber in 1..lines.len() {
        let Some(read) =
            peaks_parse_line(&lines[linenumber], linenumber, settings, filter, alphabet)?
        else {
            continue;
        };
        let confidence = if let ReadKind::Peaks(p) = &read.kind {
            p.confidence
        } else {
            unreachable!()
        };
        if confidence >= settings.cutoff_alc as f64 {
            reads.push(read);
        }
        // Local patches (LocalCutoffALC/MinLengthPatch) are not supported by the minimal batchfile parser.
    }
    Ok(reads)
}

/// `OpenReads.CleanUpInput`: merge identical sequences into `Combined` reads, keep first-seen order.
pub fn clean_up_input(
    reads: Vec<Vec<Read>>,
    alphabet: &ScoringMatrix,
    filter: &mut NameFilter,
) -> Result<Vec<Arc<Read>>> {
    let mut filtered: IndexMap<Vec<u8>, Read> = IndexMap::new();
    for read in reads.into_iter().flatten() {
        let key = read.seq().to_vec();
        match filtered.get_mut(&key) {
            Some(existing) if matches!(existing.kind, ReadKind::Combined { .. }) => {
                existing.add_child(Arc::new(read))
            }
            Some(existing) => {
                let first = Arc::new(existing.clone());
                *existing =
                    Read::combined(read.seq().to_vec(), filter, vec![first, Arc::new(read)]);
            }
            None => {
                if read.seq().iter().any(|a| !alphabet.contains(*a)) {
                    return Err(
                        "Invalid sequence: This sequence contains an invalid aminoacid."
                            .to_string(),
                    );
                }
                filtered.insert(key, read);
            }
        }
    }
    Ok(filtered.into_values().map(Arc::new).collect())
}
