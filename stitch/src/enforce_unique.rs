//! Port of `RunParameters/EnforceUnique.cs`. Works on the matches of a single read (all C# loops are
//! per read), which allows applying it directly in the per-read parallel matching.

use std::collections::HashSet;

use crate::alignment::Alignment;

/// (GroupIndex, SegmentIndex, TemplateIndex, Match)
pub type Match = (usize, usize, usize, Alignment);

/// `EnforceUnique.Enforce` for one read.
pub fn enforce_read(
    read_matches: Vec<Match>,
    unique_threshold: f64,
    localised: bool,
) -> Vec<Match> {
    if unique_threshold == 0.0 {
        return read_matches;
    }
    if localised {
        // `read_matches[0]` throws in C# when a read has no matches.
        let len = read_matches[0].3.read_b.seq().len();
        let mut items: Vec<(Match, (i64, i64))> = read_matches
            .into_iter()
            .map(|m| {
                let span = get_span(&m.3);
                (m, span)
            })
            .collect();
        let mut placed_segments = HashSet::new();
        let mut open_parts: Vec<(i64, i64)> = vec![(0, len as i64)];
        let mut placed = Vec::new();
        // Iterative form of the tail recursive `Localised`.
        while !items.is_empty() {
            let mut best: Vec<usize> = Vec::new();
            let mut best_score = 0i32;
            for (i, (m, _)) in items.iter().enumerate() {
                let s = m.3.score;
                if s > best_score {
                    best_score = s;
                    best.retain(|b| {
                        items[*b].0 .3.score as f64 >= best_score as f64 * unique_threshold
                    });
                    best.push(i);
                } else if s as f64 >= best_score as f64 * unique_threshold {
                    best.push(i);
                }
            }
            if best.len() == 1 {
                items[best[0]].0 .3.unique = true;
            }
            for b in &best {
                let (m, span) = &items[*b];
                placed_segments.insert((m.0, m.1));
                update_open_parts(*span, &mut open_parts);
            }
            // Move the best ones to `placed` (in best order), keep the others that still fit.
            let best_set: HashSet<usize> = best.iter().cloned().collect();
            let mut taken: Vec<Option<(Match, (i64, i64))>> = items.into_iter().map(Some).collect();
            for b in &best {
                placed.push(taken[*b].take().unwrap().0);
            }
            items = taken
                .into_iter()
                .enumerate()
                .filter(|(i, _)| !best_set.contains(i))
                .map(|(_, v)| v.unwrap())
                .filter(|(m, span)| {
                    !placed_segments.contains(&(m.0, m.1)) && fits(*span, &open_parts)
                })
                .collect();
        }
        placed
    } else {
        general(read_matches, unique_threshold)
    }
}

fn general(row: Vec<Match>, unique_threshold: f64) -> Vec<Match> {
    let mut best: Vec<Match> = Vec::new();
    let mut best_score = 0i32;
    for m in row {
        let s = m.3.score;
        if s > best_score {
            best.retain(|b| b.3.score as f64 >= s as f64 * unique_threshold);
            best.push(m);
            best_score = s;
        } else if s as f64 >= best_score as f64 * unique_threshold {
            best.push(m);
        }
    }
    if best.len() == 1 {
        best[0].3.unique = true;
    }
    best
}

pub fn fits(span: (i64, i64), open_parts: &[(i64, i64)]) -> bool {
    open_parts.iter().any(|p| p.0 <= span.0 && p.1 >= span.1)
}

pub fn update_open_parts(span: (i64, i64), open_parts: &mut Vec<(i64, i64)>) {
    let mut output = Vec::with_capacity(open_parts.len());
    for place in open_parts.iter() {
        if place.1 > span.0 && place.0 < span.1 {
            if span.0 - place.0 >= 5 {
                output.push((place.0, span.0));
            }
            if place.1 - span.1 >= 5 {
                output.push((span.1, place.1));
            }
        } else {
            output.push(*place);
        }
    }
    *open_parts = output;
}

fn get_span(m: &Alignment) -> (i64, i64) {
    let mut start = m.start_b as i64;
    let a = m.read_a.seq();
    if m.start_a == 0 {
        let count_x = a.iter().take_while(|c| **c == b'X').count() as i64;
        let ins: i64 = m
            .path
            .iter()
            .take_while(|p| p.step_b == 0)
            .map(|p| p.step_a as i64)
            .sum();
        let insertions = count_x.min(ins);
        start = start + count_x - insertions;
    }
    let mut end = (m.start_b + m.len_b) as i64;
    if m.start_a + m.len_a == a.len() {
        let count_x = a.iter().rev().take_while(|c| **c == b'X').count() as i64;
        if crate::fixes::SPAN_END.load(std::sync::atomic::Ordering::Relaxed) {
            // Symmetric to the start: template X's deleted from the read were never part of the read.
            let ins: i64 = m
                .path
                .iter()
                .rev()
                .take_while(|p| p.step_b == 0)
                .map(|p| p.step_a as i64)
                .sum();
            end = end - count_x + count_x.min(ins);
        } else {
            end -= count_x;
        }
    }
    (start, end)
}
