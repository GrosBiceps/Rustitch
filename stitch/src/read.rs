//! Port of `OpenReads/Read.cs` (General, Simple, Fasta, Peaks, Combined), `Structs/ReadSequence.cs`
//! and `OpenReads/NameFilter.cs`.

use std::collections::HashMap;
use std::sync::Arc;

use crate::helper::Annotation;

/// `ReadSequence`: amino acids (ASCII chars) + positional score.
#[derive(Clone, Debug)]
pub struct ReadSequence {
    pub amino_acids: Vec<u8>,
    pub positional_score: Vec<f64>,
    /// (Offset, Old, New, Reason)
    pub changes: Vec<(usize, Vec<u8>, Vec<u8>, String)>,
}

impl ReadSequence {
    pub fn new(seq: Vec<u8>, positional_score: Vec<f64>) -> ReadSequence {
        assert_eq!(
            seq.len(),
            positional_score.len(),
            "Unequal length of arguments when generating local sequence."
        );
        ReadSequence {
            amino_acids: seq,
            positional_score,
            changes: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.amino_acids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.amino_acids.is_empty()
    }

    pub fn update_sequence(&mut self, offset: usize, delete: usize, change: &[u8], reason: &str) {
        let old: Vec<u8> = self
            .amino_acids
            .iter()
            .skip(offset)
            .take(delete)
            .cloned()
            .collect();
        self.changes
            .push((offset, old, change.to_vec(), reason.to_string()));
        let mut aa: Vec<u8> = self.amino_acids.iter().take(offset).cloned().collect();
        aa.extend_from_slice(change);
        aa.extend(self.amino_acids.iter().skip(offset + delete));
        self.amino_acids = aa;
        if !self.positional_score.is_empty() {
            let to_delete: Vec<f64> = self
                .positional_score
                .iter()
                .skip(offset)
                .take(delete)
                .cloned()
                .collect();
            let average = if to_delete.is_empty() {
                0.0
            } else {
                average(&to_delete)
            };
            let mut ps: Vec<f64> = self.positional_score.iter().take(offset).cloned().collect();
            ps.extend(std::iter::repeat_n(average, change.len()));
            ps.extend(self.positional_score.iter().skip(offset + delete));
            self.positional_score = ps;
        }
    }

    pub fn set_positional_score(&mut self, ps: Vec<f64>) -> bool {
        if ps.len() != self.amino_acids.len() {
            false
        } else {
            self.positional_score = ps;
            true
        }
    }

    pub fn update_positional_score(&mut self, ps: &[f64], original_weight: usize) -> bool {
        if ps.len() != self.positional_score.len() {
            return false;
        }
        let w = original_weight as f64;
        for i in 0..self.positional_score.len() {
            self.positional_score[i] = (self.positional_score[i] * w + ps[i]) / (w + 1.0);
        }
        true
    }
}

/// LINQ `Average()` on doubles: sum in order then divide (uses `double` accumulation).
pub fn average(data: &[f64]) -> f64 {
    let mut sum = 0.0;
    for d in data {
        sum += *d;
    }
    sum / data.len() as f64
}

#[derive(Clone, Debug, Default)]
pub struct PeaksMeta {
    pub fraction: Option<String>,
    pub source_file: Option<String>,
    pub feature: Option<String>,
    pub scan_id: Option<String>,
    pub original_tag: Option<String>,
    pub de_novo_score: i32,
    pub confidence: f64,
    pub mass_over_charge: f64,
    pub charge: i32,
    pub retention_time: f64,
    pub predicted_retention_time: Option<String>,
    pub area: f64,
    pub mass: f64,
    pub parts_per_million: f64,
    pub ptm: Option<String>,
    pub fragmentation_mode: Option<String>,
    pub xle_disambiguation: bool,
    pub raw_data_directory_set: bool,
}

/// `ReadFormat.Casanovo` fields.
#[derive(Clone, Debug, Default)]
pub struct CasanovoMeta {
    pub original_sequence: String,
    pub psm_id: i32,
    pub search_engine: String,
    pub score: f64,
    pub charge: i32,
    pub experimental_mz: f64,
    pub theoretical_mz: f64,
    pub source_file: String,
    pub scan_id: i32,
    /// `Intensity = 0.5 + score / 2` (set in the constructor)
    pub intensity: f64,
    pub fragmentation_method: String,
}

#[derive(Clone, Debug)]
pub enum ReadKind {
    Simple,
    Fasta {
        header: String,
        annotated: Option<Vec<(Annotation, String)>>,
    },
    Peaks(Box<PeaksMeta>),
    Casanovo(Box<CasanovoMeta>),
    Combined {
        children: Vec<Arc<Read>>,
    },
}

/// `ReadFormat.General` and subclasses.
#[derive(Clone, Debug)]
pub struct Read {
    pub sequence: ReadSequence,
    pub identifier: String,
    pub class_identifier: String,
    pub escaped_identifier: String,
    pub total_area: f64,
    pub kind: ReadKind,
    /// Line in the originating file (FileRange), used for error messages only.
    pub line: Option<usize>,
    /// `FileRange.File.Identifier` (originating file), None for generated reads.
    pub file: Option<Arc<FileIdent>>,
}

impl Read {
    /// `General` constructor: applies the NameFilter.
    fn general(
        seq: Vec<u8>,
        positional_score: Vec<f64>,
        id: &str,
        filter: Option<&mut NameFilter>,
        class_id: Option<&str>,
        kind: ReadKind,
    ) -> Read {
        let mut identifier = id.to_string();
        let class_identifier = class_id
            .map(|s| s.to_string())
            .unwrap_or_else(|| identifier.clone());
        let mut escaped_identifier = String::new();
        if let Some(filter) = filter {
            let (escaped, count) = filter.escape_identifier(&identifier);
            if count <= 1 {
                escaped_identifier = escaped;
            } else {
                identifier = format!("{}_{:03}", identifier, count);
                escaped_identifier = format!("{}_{:03}", escaped, count);
            }
        }
        Read {
            sequence: ReadSequence::new(seq, positional_score),
            identifier,
            class_identifier,
            escaped_identifier,
            total_area: 0.0,
            kind,
            line: None,
            file: None,
        }
    }

    /// `ReadFormat.Simple(sequence, file, filter, identifier, doc)`; positional score defaults to 1.0.
    pub fn simple(
        seq: Vec<u8>,
        filter: Option<&mut NameFilter>,
        identifier: &str,
        doc: Option<Vec<f64>>,
    ) -> Read {
        let ps = vec![1.0; seq.len()];
        let mut r = Read::general(seq, ps, identifier, filter, None, ReadKind::Simple);
        if let Some(doc) = doc {
            r.sequence.set_positional_score(doc);
        }
        r
    }

    /// `ReadFormat.Fasta(null, identifier, header, file, filter, classIdentifier)`: empty sequence, set later.
    pub fn fasta(
        identifier: &str,
        header: &str,
        filter: &mut NameFilter,
        class_identifier: Option<&str>,
    ) -> Read {
        Read::general(
            Vec::new(),
            Vec::new(),
            identifier,
            Some(filter),
            class_identifier,
            ReadKind::Fasta {
                header: header.to_string(),
                annotated: None,
            },
        )
    }

    /// `Peaks` private constructor: positional score is the Intensity at construction time, which is 1
    /// (nameFilter not yet assigned in the base constructor).
    /// `ReadFormat.Casanovo`: id `C{psm_id}`, positional score = aa confidences when the length fits
    /// (otherwise the default 1.0 of the base constructor stays).
    pub fn casanovo(
        seq: Vec<u8>,
        confidence: Vec<f64>,
        filter: &mut NameFilter,
        meta: CasanovoMeta,
    ) -> Read {
        let ps = vec![1.0; seq.len()];
        let id = format!("C{}", meta.psm_id);
        let mut r = Read::general(
            seq,
            ps,
            &id,
            Some(filter),
            None,
            ReadKind::Casanovo(Box::new(meta)),
        );
        r.sequence.set_positional_score(confidence);
        r
    }

    pub fn peaks(seq: Vec<u8>, identifier: &str, filter: &mut NameFilter) -> Read {
        let ps = vec![1.0; seq.len()];
        Read::general(
            seq,
            ps,
            identifier,
            Some(filter),
            None,
            ReadKind::Peaks(Box::default()),
        )
    }

    /// `Combined(sequence, filter, children)`: the base constructor runs while `Children` is still the
    /// empty field-initialised list, so the positional score is all zeros (Intensity = 0.0).
    pub fn combined(seq: Vec<u8>, filter: &mut NameFilter, children: Vec<Arc<Read>>) -> Read {
        let ps = vec![0.0; seq.len()];
        Read::general(
            seq,
            ps,
            "Combined",
            Some(filter),
            None,
            ReadKind::Combined { children },
        )
    }

    pub fn add_child(&mut self, read: Arc<Read>) {
        let ps = read.sequence.positional_score.clone();
        if let ReadKind::Combined { children } = &mut self.kind {
            children.push(read);
            let w = children.len() - 1;
            self.sequence.update_positional_score(&ps, w);
        }
    }

    pub fn seq(&self) -> &[u8] {
        &self.sequence.amino_acids
    }

    pub fn is_peaks(&self) -> bool {
        matches!(self.kind, ReadKind::Peaks(_))
    }

    /// `Intensity` (virtual). `area_range` = (MinimalPeaksArea, MaximalPeaksArea) of the NameFilter.
    pub fn intensity(&self, area_range: (f64, f64)) -> f64 {
        match &self.kind {
            ReadKind::Peaks(p) => {
                if p.area != 0.0 && area_range.0 != f64::MAX && area_range.1 != f64::MIN {
                    (p.area.log10() - area_range.0) / (area_range.1 - area_range.0)
                } else {
                    1.0
                }
            }
            ReadKind::Combined { children } => {
                if children.is_empty() {
                    0.0
                } else {
                    let v: Vec<f64> = children.iter().map(|c| c.intensity(area_range)).collect();
                    average(&v)
                }
            }
            ReadKind::Casanovo(c) => c.intensity,
            _ => 1.0,
        }
    }
}

/// `ReadFormat.FileIdentifier` of a parsed file: full path, given name and SHA256 checksum.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FileIdent {
    pub path: String,
    pub name: String,
    pub checksum: String,
}

/// `NameFilter`: enforces unique identifiers. The C# BST only counts identical escaped names, a map is
/// equivalent.
#[derive(Debug)]
pub struct NameFilter {
    names: HashMap<String, usize>,
    pub minimal_peaks_area: f64,
    pub maximal_peaks_area: f64,
}

impl Default for NameFilter {
    fn default() -> Self {
        NameFilter::new()
    }
}

impl NameFilter {
    pub fn new() -> NameFilter {
        NameFilter {
            names: HashMap::new(),
            minimal_peaks_area: f64::MAX,
            maximal_peaks_area: f64::MIN,
        }
    }

    /// Windows `Path.GetInvalidFileNameChars()` + `* < > ! % . space` (the golden data was made on Windows).
    fn invalid(c: char) -> bool {
        (c as u32) < 32
            || matches!(
                c,
                '"' | '<' | '>' | '|' | ':' | '*' | '?' | '\\' | '/' | '!' | '%' | '.' | ' '
            )
    }

    pub fn escape_identifier(&mut self, identifier: &str) -> (String, usize) {
        // ToCharArray works on UTF-16 code units; non-BMP chars are not invalid so a char map is equivalent.
        let name: String = identifier
            .chars()
            .map(|c| if NameFilter::invalid(c) { '_' } else { c })
            .collect();
        let count = self.names.entry(name.clone()).or_insert(0);
        *count += 1;
        (name, *count)
    }
}
