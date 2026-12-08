//! Port of `RunParameters/Run.cs` (`Calculate`, `RunTemplateMatching`, `RunRecombine`,
//! `CreateRecombinationTemplates`). Matching is parallelised per read; results are merged in job order.

use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;

use crate::alignment::{Alignment, AlignmentType};
use crate::batchfile::{OrderPiece, Run, Trilean};
use crate::enforce_unique::{enforce_read, Match};
use crate::fast_match;
use crate::helper::{dotnet_sort, Annotation};
use crate::read::{average, NameFilter, Read};
use crate::scoring_matrix::ScoringMatrix;
use crate::template::{
    align_consensus_with_template, annotate, fasta_annotation, JoinScore, ParentInfo,
    ScoringParameter, Segment, Template, TemplateLocation, TemplateRef,
};

/// Result of a run: TemplateMatching groups (after the in-place Recombine sort) and recombined segments.
pub struct Assembly {
    pub groups: Vec<(String, Vec<Segment>)>,
    pub recombined: Vec<Segment>,
}

/// Timings of the steps in seconds.
#[derive(Default, Debug)]
pub struct Timings {
    pub template_matching: f64,
    pub recombine: f64,
}

fn evaluate_trilean(t: Trilean, base: bool) -> bool {
    match t {
        Trilean::True => true,
        Trilean::False => false,
        Trilean::Unspecified => base,
    }
}

/// Aligns every read against all templates of the given segments (in order) and applies EnforceUnique,
/// per read in parallel. `group_of(k)` is the GroupIndex stored for segment k.
fn match_all(
    reads: &[Arc<Read>],
    segments: &[(&Segment, usize, usize)],
    threshold: f64,
    localised: bool,
    label: &'static str,
) -> Vec<Vec<Match>> {
    let counter = crate::progress::Counter::new(label, reads.len());
    // Fast path (identical results): all segments share one alphabet, so score lookups can use
    // prepared tables (see `fast_match`). Otherwise the plain `Segment.Match` transcription is used.
    let same_alphabet = segments
        .windows(2)
        .all(|w| Arc::ptr_eq(&w[0].0.alphabet, &w[1].0.alphabet));
    if segments.is_empty() || !same_alphabet {
        return reads
            .par_iter()
            .map(|read| {
                let mut row: Vec<Match> = Vec::new();
                for (segment, gi, si) in segments {
                    for (ti, aln) in segment.match_read(read) {
                        row.push((*gi, *si, ti, aln));
                    }
                }
                counter.tick();
                enforce_read(row, threshold, localised)
            })
            .collect();
    }
    let sm = segments[0].0.alphabet.clone();
    let sequences: Vec<&[u8]> = segments
        .iter()
        .flat_map(|(s, _, _)| s.templates.iter().map(|t| t.meta.seq()))
        .collect();
    let (set, prepared) = fast_match::TemplateSet::new(&sm, &sequences);
    reads
        .par_iter()
        .map(|read| {
            let table = fast_match::ReadTable::new(&sm, &set, read.seq());
            let mut row: Vec<Match> = Vec::new();
            let mut k = 0;
            for (segment, gi, si) in segments {
                for (ti, t) in segment.templates.iter().enumerate() {
                    let aln = fast_match::align(
                        t.meta.clone(),
                        &prepared[k],
                        read.clone(),
                        &table,
                        &sm,
                        AlignmentType::ReadAlign,
                        ti as i32,
                    );
                    row.push((*gi, *si, ti, aln));
                    k += 1;
                }
            }
            counter.tick();
            enforce_read(row, threshold, localised)
        })
        .collect()
}

pub fn template_matching(run: &Run) -> Vec<(String, Vec<Segment>)> {
    let tm = &run.template_matching;
    let alphabet = tm.alphabet.clone().unwrap();
    let mut groups: Vec<(String, Vec<Segment>)> = Vec::new();
    for (name, segs) in &tm.segments {
        let mut current = Vec::new();
        for (j, s) in segs.iter().enumerate() {
            let templates: Vec<Arc<Read>> =
                s.templates.iter().map(|r| Arc::new(r.clone())).collect();
            current.push(Segment::from_reads(
                &templates,
                alphabet.clone(),
                &s.name,
                tm.cutoff_score,
                j,
                tm.force_germline_isoleucine,
                s.scoring,
            ));
        }
        groups.push((name.clone(), current));
    }

    let rows = {
        let jobs: Vec<(&Segment, usize, usize)> = groups
            .iter()
            .enumerate()
            .flat_map(|(i, g)| g.1.iter().enumerate().map(move |(j, s)| (s, i, j)))
            .collect();
        match_all(
            &run.reads,
            &jobs,
            tm.enforce_unique,
            tm.enforce_unique_localised,
            "Template matching",
        )
    };

    for row in rows {
        let unique = row.len() == 1;
        for (g, s, t, m) in row {
            groups[g].1[s].templates[t].add_match(m, unique);
        }
    }
    groups
}

pub fn recombine(run: &Run, groups: &mut [(String, Vec<Segment>)]) -> Vec<Segment> {
    let rec = run.recombine.as_ref().unwrap();
    let tm = &run.template_matching;
    let alph = tm.alphabet.clone().unwrap();
    let mut name_filter = NameFilter::new();
    let force_germline =
        evaluate_trilean(rec.force_germline_isoleucine, tm.force_germline_isoleucine);
    let mut recombined: Vec<Segment> = Vec::new();
    // GroupIndex used for the matches of each recombined segment (C# uses the TemplateMatching group index).
    let mut group_index_of: Vec<usize> = Vec::new();

    let mut offset = 0;
    for gi in 0..groups.len() {
        if groups[gi].0.to_lowercase() == "decoy" {
            offset += 1;
            continue;
        }
        let mut top: Vec<Vec<usize>> = Vec::new();
        let mut decoy: Vec<Template> = Vec::new();
        for db in groups[gi].1.iter_mut() {
            // In place unstable sort: `db.Templates.Sort((a, b) => b.Score.CompareTo(a.Score))`
            sort_templates_by_score(db);

            top.push((0..db.templates.len().min(rec.n)).collect());
            if rec.decoy {
                let parent = db.parent_info();
                for t in db.templates.iter().skip(rec.n) {
                    let loc = TemplateLocation {
                        segment_index: -1,
                        template_index: decoy.len() as i32,
                    };
                    decoy.push(Template::new(
                        &t.name,
                        t.sequence.clone(),
                        t.meta.clone(),
                        parent.clone(),
                        force_germline,
                        loc,
                        None,
                    ));
                }
            }
        }

        // Cartesian product, first segment varies slowest.
        let mut combinations: Vec<Vec<usize>> = vec![Vec::new()];
        for seq in &top {
            let mut next = Vec::new();
            for acc in &combinations {
                for item in seq {
                    let mut c = acc.clone();
                    c.push(*item);
                    next.push(c);
                }
            }
            combinations = next;
        }

        let mut seg = Segment {
            joining: Vec::new(),
            index: 0,
            name: "Recombined Segment".to_string(),
            alphabet: alph.clone(),
            templates: Vec::new(),
            cutoff_score: rec.cutoff_score,
            scoring: ScoringParameter::Absolute,
        };
        let parent = seg.parent_info();
        (seg.templates, seg.joining) = create_recombination_templates(
            groups,
            gi,
            &combinations,
            &rec.order[gi - offset],
            &alph,
            &parent,
            &mut name_filter,
            force_germline,
        );
        if rec.decoy {
            seg.templates.extend(decoy);
        }
        recombined.push(seg);
        group_index_of.push(gi);
    }

    // General decoy
    let mut general_decoy: Vec<Template> = Vec::new();
    for (name, segs) in groups.iter() {
        let all = name.to_lowercase() == "decoy";
        for segment in segs {
            if all || (name.is_empty() && segment.name.to_lowercase() == "decoy") {
                let parent = segment.parent_info();
                for t in &segment.templates {
                    let loc = TemplateLocation {
                        segment_index: -1,
                        template_index: general_decoy.len() as i32,
                    };
                    general_decoy.push(Template::new(
                        &t.name,
                        t.sequence.clone(),
                        t.meta.clone(),
                        parent.clone(),
                        force_germline,
                        loc,
                        None,
                    ));
                }
            }
        }
    }
    if !general_decoy.is_empty() {
        group_index_of.push(recombined.len());
        recombined.push(Segment {
            joining: Vec::new(),
            index: 0,
            name: "General Decoy Segment".to_string(),
            alphabet: alph.clone(),
            templates: general_decoy,
            cutoff_score: rec.cutoff_score,
            scoring: ScoringParameter::Absolute,
        });
    }

    let threshold = rec.enforce_unique.unwrap_or(tm.enforce_unique);
    let rows = {
        let jobs: Vec<(&Segment, usize, usize)> = recombined
            .iter()
            .zip(&group_index_of)
            .map(|(s, gi)| (s, *gi, 0))
            .collect();
        match_all(
            &run.reads,
            &jobs,
            threshold,
            rec.enforce_unique_localised,
            "Recombination",
        )
    };
    for row in rows {
        let unique = row.len() == 1;
        for (g, _, t, m) in row {
            recombined[g].templates[t].add_match(m, unique);
        }
    }
    recombined
}

/// `templates.Sort((a, b) => b.Score.CompareTo(a.Score))` on a segment (in place, .NET introsort).
pub fn sort_templates_by_score(db: &mut Segment) {
    let mut templates = std::mem::take(&mut db.templates);
    let mut order: Vec<usize> = (0..templates.len()).collect();
    dotnet_sort(&mut order, |a, b| {
        templates[*b].score().cmp(&templates[*a].score())
    });
    let mut slots: Vec<Option<Template>> = templates.drain(..).map(Some).collect();
    db.templates = order.iter().map(|i| slots[*i].take().unwrap()).collect();
}

/// Side effect of the C# HTML report (`HTMLReport.CreateMain` → `CreateTemplateTables` →
/// `CreateSegmentTable`): the TemplateMatching template lists are sorted in place by score. The HTML report
/// is generated before the reports that follow it in the batchfile, which therefore see this order.
pub fn html_report_side_effects(asm: &mut Assembly) {
    let n_rec = asm.recombined.len();
    let n_groups = asm.groups.len();
    for (name, segments) in asm.groups.iter_mut() {
        let id = name.to_lowercase().replace(' ', "-");
        if n_rec != 0 && id == "decoy" && n_groups > n_rec {
            continue;
        }
        for db in segments.iter_mut() {
            sort_templates_by_score(db);
        }
    }
}

fn take_last<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    if n <= 0 {
        Vec::new()
    } else {
        v[v.len().saturating_sub(n as usize)..].to_vec()
    }
}
fn take<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    if n <= 0 {
        Vec::new()
    } else {
        v[..(n as usize).min(v.len())].to_vec()
    }
}
fn skip_last<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    if n <= 0 {
        v.to_vec()
    } else {
        v[..v.len().saturating_sub(n as usize)].to_vec()
    }
}
fn skip<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    if n <= 0 {
        v.to_vec()
    } else {
        v[(n as usize).min(v.len())..].to_vec()
    }
}
fn min_f64(v: &[f64]) -> f64 {
    v.iter().cloned().fold(
        f64::INFINITY,
        |a, b| if b < a || b.is_nan() { b } else { a },
    )
}

/// `CreateRecombinationTemplates` (CDR joining).
#[allow(clippy::too_many_arguments)]
fn create_recombination_templates(
    groups: &mut [(String, Vec<Segment>)],
    gi: usize,
    combinations: &[Vec<usize>],
    order: &[OrderPiece],
    alphabet: &Arc<ScoringMatrix>,
    parent: &ParentInfo,
    name_filter: &mut NameFilter,
    force_germline: bool,
) -> (Vec<Template>, Vec<JoinScore>) {
    let fix_join = crate::fixes::JOIN_DOC.load(std::sync::atomic::Ordering::Relaxed);
    let mut out = Vec::new();
    let mut joining = Vec::new();
    for (i, combo) in combinations.iter().enumerate() {
        let mut s: Vec<u8> = Vec::new();
        let mut s_doc: Vec<f64> = Vec::new();
        let mut t: Vec<TemplateRef> = Vec::new();
        let mut join = false;
        for element in order {
            let index = match element {
                OrderPiece::Gap => {
                    join = true;
                    continue;
                }
                OrderPiece::Template(index) => *index,
            };
            let tidx = combo[index];
            let (mut seq, mut seq_doc) = {
                let templ = &groups[gi].1[index].templates[tidx];
                let (cons, doc) = templ.consensus_sequence();
                let seq: Vec<u8> = cons
                    .iter()
                    .zip(doc.iter())
                    .flat_map(|(o, _)| o.sequence.iter().cloned())
                    .collect();
                let seq_doc: Vec<f64> = if fix_join {
                    templ.residue_doc().clone()
                } else {
                    cons.iter()
                        .zip(doc.iter())
                        .flat_map(|(o, d)| std::iter::repeat_n(*d, o.length))
                        .collect()
                };
                (seq, seq_doc)
            };
            if join {
                const PADDING: i64 = 5;
                join = false;
                let mut inserted_cdr_s = s.len() as i64;
                let mut inserted_cdr_seq = seq.len() as i64;
                s = s.iter().cloned().take_while(|a| *a != b'X').collect();
                seq = seq.iter().cloned().skip_while(|a| *a == b'X').collect();
                inserted_cdr_s -= s.len() as i64;
                inserted_cdr_seq -= seq.len() as i64;
                inserted_cdr_s = 20 - inserted_cdr_s;
                inserted_cdr_seq = 20 - inserted_cdr_seq;
                if fix_join {
                    // Remove exactly the X residues removed from the sequences (C#: SkipLast/Skip(20 - removed)).
                    s_doc.truncate(s.len());
                    seq_doc = skip(&seq_doc, seq_doc.len() as i64 - seq.len() as i64);
                } else {
                    s_doc = skip_last(&s_doc, inserted_cdr_s);
                    seq_doc = skip(&seq_doc, inserted_cdr_seq);
                }
                let a = Arc::new(Read::simple(
                    take_last(&s, inserted_cdr_s + PADDING),
                    None,
                    "R",
                    Some(take_last(&s_doc, inserted_cdr_s + PADDING)),
                ));
                let b = Arc::new(Read::simple(
                    take(&seq, inserted_cdr_seq + PADDING),
                    None,
                    "R",
                    Some(take(&seq_doc, inserted_cdr_seq + PADDING)),
                ));
                let aligned = Alignment::new(
                    a.clone(),
                    b.clone(),
                    alphabet,
                    AlignmentType::EndAlignment,
                    0,
                );
                let original_s = Arc::new(Read::simple(s.clone(), None, "R", Some(s_doc.clone())));
                let original_seq =
                    Arc::new(Read::simple(seq.clone(), None, "R", Some(seq_doc.clone())));
                let mut overlap = 0usize;
                let s_len_before = s.len();
                if aligned.score > 0 {
                    s = skip_last(&s, aligned.len_a as i64);
                    let (sa, pa) = (a.seq(), &a.sequence.positional_score);
                    let (sb, pb) = (b.seq(), &b.sequence.positional_score);
                    let (mut pos_a, mut pos_b) = (aligned.start_a, aligned.start_b);
                    for step in &aligned.path {
                        let (st_a, st_b) = (step.step_a as usize, step.step_b as usize);
                        if st_a == 0 {
                            let la = pa.len() as i64 - pos_a as i64 - 1;
                            let doc_a = if la <= 0 {
                                0.0
                            } else {
                                min_f64(&pa[pos_a..pos_a + la.min(2) as usize])
                            };
                            let doc_b = pb[pos_b];
                            if doc_b >= doc_a {
                                s.push(sb[pos_b]);
                                overlap += 1;
                            }
                        } else if st_b == 0 {
                            let doc_a = pa[pos_a];
                            let lb = pb.len() as i64 - pos_b as i64 - 1;
                            let doc_b = if lb <= 0 {
                                0.0
                            } else {
                                min_f64(&pb[pos_b..pos_b + lb.min(2) as usize])
                            };
                            if doc_a >= doc_b {
                                s.push(sa[pos_a]);
                                overlap += 1;
                            }
                        } else if st_a == 1 && st_b == 1 {
                            if sa[pos_a] == sb[pos_b] {
                                s.push(sa[pos_a]);
                            } else {
                                let (doc_a, doc_b) = (pa[pos_a], pb[pos_b]);
                                if doc_a == doc_b {
                                    s.push(if alphabet.contains(b'X') {
                                        b'X'
                                    } else {
                                        sa[pos_a]
                                    });
                                } else if doc_a > doc_b {
                                    s.push(sa[pos_a]);
                                } else {
                                    s.push(sb[pos_b]);
                                }
                            }
                            overlap += 1;
                        } else {
                            let doc_a = average(&pa[pos_a..pos_a + st_a]);
                            let doc_b = average(&pb[pos_b..pos_b + st_b]);
                            if doc_a >= doc_b {
                                s.extend_from_slice(&sa[pos_a..pos_a + st_a]);
                                overlap += st_a;
                            } else {
                                s.extend_from_slice(&sb[pos_b..pos_b + st_b]);
                                overlap += st_b;
                            }
                        }
                        pos_a += st_a;
                        pos_b += st_b;
                    }
                    let merged_end = s.len();
                    s.extend(skip(&seq, aligned.len_b as i64));
                    if fix_join {
                        // Merged residues get the larger coverage of both sides at their place.
                        let kept = s_len_before - aligned.len_a;
                        let mut new_doc = s_doc[..kept.min(s_doc.len())].to_vec();
                        let merged = merged_end - kept;
                        let (pa, pb) = (&a.sequence.positional_score, &b.sequence.positional_score);
                        for k in 0..merged {
                            let da = pa.get(aligned.start_a + k).cloned().unwrap_or(0.0);
                            let dbv = pb.get(aligned.start_b + k).cloned().unwrap_or(0.0);
                            new_doc.push(da.max(dbv));
                        }
                        new_doc.extend(skip(&seq_doc, aligned.len_b as i64));
                        s_doc = new_doc;
                    }
                } else {
                    assert!(alphabet.contains(alphabet.gap_char), "Invalid AminoAcid");
                    s.push(alphabet.gap_char);
                    s.extend_from_slice(&seq);
                    if fix_join {
                        s_doc.push(0.0);
                        s_doc.extend_from_slice(&seq_doc);
                    }
                }
                groups[gi].1[index].templates[tidx].overlap = overlap;
                let result = Arc::new(Read::simple(s.clone(), None, "R", Some(s_doc.clone())));
                joining.push(JoinScore {
                    group: i,
                    index,
                    end_alignment: aligned,
                    seq_a: original_s,
                    seq_b: original_seq,
                    result,
                    overlap,
                });
            } else {
                s.extend_from_slice(&seq);
                s_doc.extend_from_slice(&seq_doc);
            }
            t.push(TemplateRef {
                group: gi,
                segment: index,
                template: tidx,
            });
        }
        let meta = Arc::new(Read::simple(
            s.clone(),
            Some(name_filter),
            &format!("REC-{}-{}", 0, i + 1),
            None,
        ));
        let rec_meta: Vec<Arc<Read>> = t
            .iter()
            .map(|r| {
                groups[r.group].1[r.segment].templates[r.template]
                    .meta
                    .clone()
            })
            .collect();
        let mut rt = Template::new(
            "recombined",
            s,
            meta,
            parent.clone(),
            force_germline,
            TemplateLocation {
                segment_index: -1,
                template_index: i as i32,
            },
            Some(t),
        );
        rt.recombination_meta = Some(rec_meta);
        out.push(rt);
    }
    (out, joining)
}

impl Assembly {
    pub fn template(&self, r: &TemplateRef) -> &Template {
        &self.groups[r.group].1[r.segment].templates[r.template]
    }

    /// `Template.ConsensusSequenceAnnotation`
    pub fn annotation<'a>(&'a self, t: &'a Template) -> &'a Vec<Annotation> {
        t.cached_annotation(|| match &t.recombination {
            Some(rec) => {
                // Build `seq` and `annotated` strictly 1:1 from each segment's template sequence
                // and FASTA annotations (including any GapHead/GapTail `X` padding added in
                // `batchfile.rs`) so IGHJ CDR3 / Conserved WGxG and IGHC glycosylation sites stay
                // aligned across `*` gaps and segment overlaps.
                let mut seq: Vec<u8> = Vec::new();
                let mut annotated: Vec<(Annotation, String)> = Vec::new();
                for r in rec {
                    let item = self.template(r);
                    seq.extend_from_slice(&item.sequence);
                    if let Some(pieces) = fasta_annotation(item) {
                        let ann_len: usize = pieces.iter().map(|(_, s)| s.chars().count()).sum();
                        if ann_len == item.sequence.len() {
                            annotated.extend(pieces);
                        } else {
                            annotated.push((
                                Annotation::None,
                                String::from_utf8_lossy(&item.sequence).into_owned(),
                            ));
                        }
                    } else {
                        annotated.push((
                            Annotation::None,
                            String::from_utf8_lossy(&item.sequence).into_owned(),
                        ));
                    }
                }
                let m = align_consensus_with_template(t, Some(seq));
                annotate(&m, Some(&annotated))
            }
            None => {
                let m = align_consensus_with_template(t, None);
                annotate(&m, fasta_annotation(t).as_ref())
            }
        })
    }
}

/// `Run.Calculate` without the reports.
pub fn calculate(run: &Run, timings: &mut Timings) -> Assembly {
    let start = Instant::now();
    let mut groups = template_matching(run);
    timings.template_matching = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let recombined = if run.recombine.is_some() {
        recombine(run, &mut groups)
    } else {
        Vec::new()
    };
    timings.recombine = start.elapsed().as_secs_f64();
    Assembly { groups, recombined }
}
