//! Port of `TemplateMatching/Template.cs` and `TemplateMatching/Segment.cs`.

use std::sync::{Arc, OnceLock};

use indexmap::IndexMap;

use crate::alignment::{Alignment, AlignmentType};
use crate::helper::Annotation;
use crate::read::{average, Read, ReadKind};
use crate::scoring_matrix::ScoringMatrix;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScoringParameter {
    Absolute,
    Relative,
}

/// `TemplateLocation` / `RecombinedTemplateLocation`.
#[derive(Clone, Copy, Debug)]
pub struct TemplateLocation {
    pub segment_index: i32,
    pub template_index: i32,
}

/// Settings of the parent `Segment` a template needs (C# keeps a reference to the segment).
#[derive(Clone, Debug)]
pub struct ParentInfo {
    pub cutoff_score: f64,
    pub scoring: ScoringParameter,
    pub alphabet: Arc<ScoringMatrix>,
}

/// Reference to a TemplateMatching template (group, segment, template index after the Recombine sort).
#[derive(Clone, Copy, Debug)]
pub struct TemplateRef {
    pub group: usize,
    pub segment: usize,
    pub template: usize,
}

/// `Template.SequenceOption`
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SequenceOption {
    pub sequence: Vec<u8>,
    pub length: usize,
}

/// `Template.IGap`: `None` or a `Gap` with its sequence.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum GapKey {
    None,
    Gap(Vec<u8>),
}

pub struct CombinedPosition {
    pub template: u8,
    pub amino_acids: IndexMap<SequenceOption, f64>,
    pub gaps: IndexMap<GapKey, (i32, Vec<f64>)>,
}

pub struct Template {
    pub name: String,
    pub sequence: Vec<u8>,
    pub meta: Arc<Read>,
    score: i32,
    unique_score: i32,
    pub forced_on_single_template: bool,
    pub force_germline_isoleucine: bool,
    pub total_area: f64,
    pub total_unique_area: f64,
    pub unique_matches: i32,
    pub matches: Vec<Alignment>,
    pub recombination: Option<Vec<TemplateRef>>,
    /// MetaData of the recombination templates (for the HTML report).
    pub recombination_meta: Option<Vec<Arc<Read>>>,
    pub location: TemplateLocation,
    pub parent: ParentInfo,
    pub overlap: usize,
    combined_cache: OnceLock<Vec<CombinedPosition>>,
    consensus_cache: OnceLock<(Vec<SequenceOption>, Vec<f64>)>,
    residue_doc_cache: OnceLock<Vec<f64>>,
    annotation_cache: OnceLock<Vec<Annotation>>,
}

impl Template {
    pub fn new(
        name: &str,
        seq: Vec<u8>,
        meta: Arc<Read>,
        parent: ParentInfo,
        force_germline_isoleucine: bool,
        location: TemplateLocation,
        recombination: Option<Vec<TemplateRef>>,
    ) -> Template {
        Template {
            name: name.to_string(),
            sequence: seq,
            meta,
            score: 0,
            unique_score: 0,
            forced_on_single_template: false,
            force_germline_isoleucine,
            total_area: 0.0,
            total_unique_area: 0.0,
            unique_matches: 0,
            matches: Vec::new(),
            recombination,
            recombination_meta: None,
            location,
            parent,
            overlap: 0,
            combined_cache: OnceLock::new(),
            consensus_cache: OnceLock::new(),
            residue_doc_cache: OnceLock::new(),
            annotation_cache: OnceLock::new(),
        }
    }

    pub fn score(&self) -> i32 {
        match self.parent.scoring {
            ScoringParameter::Absolute => self.score,
            ScoringParameter::Relative => {
                round_half_even(self.score as f64 / self.sequence.len() as f64) as i32
            }
        }
    }

    pub fn unique_score(&self) -> i32 {
        match self.parent.scoring {
            ScoringParameter::Absolute => self.unique_score,
            ScoringParameter::Relative => {
                round_half_even(self.unique_score as f64 / self.sequence.len() as f64) as i32
            }
        }
    }

    /// `AddMatch`: keeps the match if its score is above the cutoff.
    pub fn add_match(&mut self, mut m: Alignment, unique: bool) {
        let min_len = m.read_a.seq().len().min(m.read_b.seq().len()) as f64;
        if m.score as f64 >= self.parent.cutoff_score * min_len.sqrt() {
            self.score += m.score;
            self.total_area += m.read_b.total_area;
            if unique {
                self.forced_on_single_template = true;
                m.unique = true;
                self.unique_score += m.score;
                self.total_unique_area += m.read_b.total_area;
                self.unique_matches += 1;
            }
            self.matches.push(m);
        }
    }

    pub fn combined_sequence(&self) -> &Vec<CombinedPosition> {
        self.combined_cache.get_or_init(|| {
            let mut output: Vec<CombinedPosition> = self
                .sequence
                .iter()
                .map(|a| CombinedPosition {
                    template: *a,
                    amino_acids: IndexMap::new(),
                    gaps: IndexMap::new(),
                })
                .collect();
            let last = output.len().saturating_sub(1);
            for alignment in &self.matches {
                let mut pos_a = alignment.start_a;
                let mut pos_b = alignment.start_b;
                let mut insertion: Vec<u8> = Vec::new();
                let b = alignment.read_b.seq();
                let ps = &alignment.read_b.sequence.positional_score;
                for piece in &alignment.path {
                    if piece.step_a == 0 {
                        insertion.push(b[pos_b]);
                    } else {
                        if pos_b > ps.len() {
                            println!(
                                "Too big {} {} {} {}",
                                pos_b,
                                ps.len(),
                                alignment.read_a.identifier,
                                alignment.read_b.identifier
                            );
                        }
                        let mut gap = GapKey::None;
                        let mut gap_cov = vec![if pos_b == ps.len() {
                            *ps.last().unwrap()
                        } else {
                            ps[pos_b]
                        }];
                        if !insertion.is_empty() {
                            gap = GapKey::Gap(insertion.clone());
                            gap_cov = ps[pos_b - insertion.len()..pos_b].to_vec();
                        }
                        let position = &mut output[pos_a.min(last)].gaps;
                        if let Some(entry) = position.get_mut(&gap) {
                            // CoverageDepth is never null here
                            let added: Vec<f64> = elementwise_add(&entry.1, &gap_cov);
                            *entry = (entry.0 + 1, added);
                        } else {
                            position.insert(gap, (1, gap_cov));
                        }
                        insertion.clear();

                        let option = SequenceOption {
                            sequence: b[pos_b..pos_b + piece.step_b as usize].to_vec(),
                            length: piece.step_a as usize,
                        };
                        let cov = if piece.step_b == 0 {
                            0.0
                        } else {
                            average(&ps[pos_b..pos_b + piece.step_b as usize])
                        };
                        let aas = &mut output[pos_a.min(last)].amino_acids;
                        if let Some(v) = aas.get_mut(&option) {
                            *v += cov;
                        } else {
                            aas.insert(option, cov);
                        }
                    }
                    pos_a += piece.step_a as usize;
                    pos_b += piece.step_b as usize;
                }
                if !insertion.is_empty() {
                    println!(
                        "WARNING: gap left after full alignment: {} {} on {}",
                        String::from_utf8_lossy(&insertion),
                        alignment.read_b.identifier,
                        alignment.read_a.identifier
                    );
                }
            }
            output
        })
    }

    pub fn consensus_sequence(&self) -> &(Vec<SequenceOption>, Vec<f64>) {
        self.consensus_cache.get_or_init(|| {
            let mut consensus: Vec<SequenceOption> = Vec::new();
            let mut doc: Vec<f64> = Vec::new();
            // Coverage of every residue of the flattened consensus (aligned 1:1, used by --fix-join-doc).
            let mut residue_doc: Vec<f64> = Vec::new();
            let combined = self.combined_sequence();
            let mut options: Vec<&SequenceOption> = Vec::new();
            let single = |c: u8| SequenceOption {
                sequence: vec![c],
                length: 1,
            };
            let l = single(b'L');
            let i_opt = single(b'I');
            let gap_char = self.parent.alphabet.gap_char;
            let mut i = 0usize;
            let mut step;
            while i < combined.len() {
                options.clear();
                let mut max = 0.0f64;
                let mut coverage = 0.0f64;
                step = 1usize;
                for (key, value) in &combined[i].amino_acids {
                    coverage += *value;
                    if *value > max {
                        options.clear();
                        options.push(key);
                        max = *value;
                    } else if *value == max {
                        options.push(key);
                    }
                }
                let template = single(combined[i].template);
                let support_i = combined[i].amino_acids.get(&i_opt).cloned().unwrap_or(0.0);
                let support_l = combined[i].amino_acids.get(&l).cloned().unwrap_or(0.0);
                let before = consensus.len();
                if !options.is_empty() {
                    let o0 = options[0];
                    let is_j = o0.sequence == b"J";
                    if options.len() == 1
                        && o0.length == 1
                        && o0.sequence.len() == 1
                        && o0.sequence[0] == gap_char
                    {
                        // gaps are not part of the final sequence
                    } else if is_j && support_l > 0.0 && support_l >= 2.0 * support_i {
                        consensus.push(l.clone());
                    } else if is_j && support_i > 0.0 && support_i >= 2.0 * support_l {
                        consensus.push(i_opt.clone());
                    } else if self.force_germline_isoleucine
                        && is_j
                        && (template == l || template == i_opt)
                    {
                        consensus.push(template.clone());
                    } else if self.force_germline_isoleucine && *o0 == l && template == i_opt {
                        consensus.push(template.clone());
                    } else {
                        consensus.push(o0.clone());
                        step = o0.length.max(1);
                    }
                } else {
                    consensus.push(template.clone());
                }
                doc.extend(std::iter::repeat_n(coverage, step));
                if consensus.len() > before {
                    let n = consensus[before].sequence.len();
                    residue_doc.extend(std::iter::repeat_n(coverage, n));
                }

                // Highest gap
                let mut max_gap: Option<&GapKey> = None;
                let mut gmax = 0.0f64;
                let mut gap_coverage: &[f64] = &[];
                for (key, value) in &combined[i].gaps {
                    if value.0 as f64 > gmax {
                        max_gap = Some(key);
                        gmax = value.0 as f64;
                        gap_coverage = &value.1;
                    }
                }
                if let Some(GapKey::Gap(seq)) = max_gap {
                    consensus.extend(seq.iter().map(|s| single(*s)));
                    doc.extend_from_slice(gap_coverage);
                    residue_doc.extend_from_slice(gap_coverage);
                }
                i += step;
            }
            let _ = self.residue_doc_cache.set(residue_doc);
            (consensus, doc)
        })
    }

    /// `Template.Gaps()`: longest insertion before every template position.
    pub fn gaps(&self) -> Vec<usize> {
        let mut gaps = vec![0usize; self.sequence.len() + 1];
        for m in &self.matches {
            let mut pos_a = m.start_a;
            let mut gap = 0usize;
            for piece in &m.path {
                if piece.step_a == 0 {
                    gap += if pos_a == m.start_a || pos_a == m.start_a + m.len_a {
                        0
                    } else {
                        piece.step_b as usize
                    };
                } else if gap > 0 {
                    gaps[pos_a] = gaps[pos_a].max(gap);
                    gap = 0;
                }
                pos_a += piece.step_a as usize;
            }
            if gap > 0 {
                gaps[pos_a] = gaps[pos_a].max(gap);
            }
        }
        gaps
    }

    /// Depth of coverage of every residue of `consensus_flat()` (not part of Stitch, for `--fix-join-doc`).
    pub fn residue_doc(&self) -> &Vec<f64> {
        self.consensus_sequence();
        self.residue_doc_cache.get().unwrap()
    }

    /// Flattened consensus sequence (`ConsensusSequence().Item1.SelectMany(i => i.Sequence)`).
    pub fn consensus_flat(&self) -> Vec<u8> {
        self.consensus_sequence()
            .0
            .iter()
            .flat_map(|o| o.sequence.iter().cloned())
            .collect()
    }
}

/// `Math.Round` (banker's rounding).
pub fn round_half_even(x: f64) -> f64 {
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 {
        2.0 * (x / 2.0).round()
    } else {
        r
    }
}

pub fn elementwise_add(a: &[f64], b: &[f64]) -> Vec<f64> {
    assert_eq!(
        a.len(),
        b.len(),
        "To do an elementwiseAdd the two arrays should be the same length."
    );
    let mut r = a.to_vec();
    for i in 0..b.len() {
        r[i] += b[i];
    }
    r
}

/// `AlignConsensusWithTemplate` and `ConsensusSequenceAnnotation` need the other templates (for
/// recombined templates), so they live on the run structure: see `run::Groups`.
pub fn align_consensus_with_template(
    t: &Template,
    recombination_seq: Option<Vec<u8>>,
) -> Alignment {
    let consensus = Arc::new(Read::simple(
        t.consensus_flat(),
        None,
        &format!("Consensus-{}", t.meta.identifier),
        None,
    ));
    match recombination_seq {
        Some(seq) => Alignment::new(
            Arc::new(Read::simple(seq, None, "R", None)),
            consensus,
            &t.parent.alphabet,
            AlignmentType::Global,
            0,
        ),
        None => Alignment::new(
            t.meta.clone(),
            consensus,
            &t.parent.alphabet,
            AlignmentType::Global,
            0,
        ),
    }
}

/// Annotated pieces of a template read (FASTA templates only).
pub fn fasta_annotation(t: &Template) -> Option<Vec<(Annotation, String)>> {
    match &t.meta.kind {
        ReadKind::Fasta { annotated, .. } => annotated.clone(),
        _ => None,
    }
}

/// Builds the annotation array from an alignment and annotated pieces (inner part of
/// `ConsensusSequenceAnnotation`).
pub fn annotate(m: &Alignment, annotated: Option<&Vec<(Annotation, String)>>) -> Vec<Annotation> {
    let get_classes = |position: usize| -> Annotation {
        let Some(annotated) = annotated else {
            return Annotation::None;
        };
        let mut pos: i64 = -1;
        for (ty, s) in annotated {
            pos += s.chars().count() as i64;
            if pos >= (position + m.start_a) as i64 {
                return *ty;
            }
        }
        Annotation::None
    };
    let mut annotation = Vec::new();
    let mut pos_a = 0usize;
    for piece in &m.path {
        if piece.step_b != 0 {
            let c = get_classes(pos_a);
            annotation.extend(std::iter::repeat_n(c, piece.step_b as usize));
        }
        pos_a += piece.step_a as usize;
    }
    annotation
}

impl Template {
    pub fn cached_annotation(&self, f: impl FnOnce() -> Vec<Annotation>) -> &Vec<Annotation> {
        self.annotation_cache.get_or_init(f)
    }
}

/// `Segment`
/// `Segment.SegmentJoiningScores` entry: (Group, Index, EndAlignment, SeqA, SeqB, Result, Overlap).
pub struct JoinScore {
    pub group: usize,
    pub index: usize,
    pub end_alignment: Alignment,
    pub seq_a: Arc<Read>,
    pub seq_b: Arc<Read>,
    pub result: Arc<Read>,
    pub overlap: usize,
}

pub struct Segment {
    pub index: usize,
    pub name: String,
    pub alphabet: Arc<ScoringMatrix>,
    pub templates: Vec<Template>,
    pub cutoff_score: f64,
    pub scoring: ScoringParameter,
    pub joining: Vec<JoinScore>,
}

impl Segment {
    pub fn parent_info(&self) -> ParentInfo {
        ParentInfo {
            cutoff_score: self.cutoff_score,
            scoring: self.scoring,
            alphabet: self.alphabet.clone(),
        }
    }

    /// `Segment(List<General> sequences, alphabet, name, cutoffScore, index, forceGermlineIsoleucine, scoring)`
    pub fn from_reads(
        sequences: &[Arc<Read>],
        alphabet: Arc<ScoringMatrix>,
        name: &str,
        cutoff_score: f64,
        index: usize,
        force_germline_isoleucine: bool,
        scoring: ScoringParameter,
    ) -> Segment {
        let mut s = Segment {
            joining: Vec::new(),
            index,
            name: name.to_string(),
            alphabet,
            templates: Vec::new(),
            cutoff_score,
            scoring,
        };
        let parent = s.parent_info();
        for (i, meta) in sequences.iter().enumerate() {
            s.templates.push(Template::new(
                name,
                meta.seq().to_vec(),
                meta.clone(),
                parent.clone(),
                force_germline_isoleucine,
                TemplateLocation {
                    segment_index: index as i32,
                    template_index: i as i32,
                },
                None,
            ));
        }
        s
    }

    /// Aligns one read against all templates (one row of `Segment.Match`).
    pub fn match_read(&self, read: &Arc<Read>) -> Vec<(usize, Alignment)> {
        self.templates
            .iter()
            .enumerate()
            .map(|(i, t)| {
                (
                    i,
                    Alignment::new(
                        t.meta.clone(),
                        read.clone(),
                        &self.alphabet,
                        AlignmentType::ReadAlign,
                        i as i32,
                    ),
                )
            })
            .collect()
    }
}
