//! Port of `Structs/Alignment.cs`.

use std::sync::Arc;

use crate::read::Read;
use crate::scoring_matrix::ScoringMatrix;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignmentType {
    Global,
    GlobalForB,
    Local,
    EndAlignment,
    ReadAlign,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AlignmentPiece {
    pub score: i32,
    pub local_score: i8,
    pub step_a: u8,
    pub step_b: u8,
}

impl AlignmentPiece {
    pub fn new(score: i32, local_score: i8, step_a: u8, step_b: u8) -> AlignmentPiece {
        AlignmentPiece {
            score,
            local_score,
            step_a,
            step_b,
        }
    }

    pub fn short_path(&self) -> String {
        match (self.step_a, self.step_b) {
            (0, 0) => "*".to_string(),
            (0, 1) => "I".to_string(),
            (1, 0) => "D".to_string(),
            (1, 1) => "M".to_string(),
            (a, b) => format!("S[{},{}]", a, b),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Alignment {
    pub score: i32,
    pub path: Vec<AlignmentPiece>,
    pub start_a: usize,
    pub start_b: usize,
    pub read_a: Arc<Read>,
    pub read_a_index: i32,
    pub read_b: Arc<Read>,
    pub unique: bool,
    pub len_a: usize,
    pub len_b: usize,
    pub identical: i32,
    pub mismatches: i32,
    pub similar: i32,
    pub gap_in_a: i32,
    pub gap_in_b: i32,
}

/// `MaxBy` over (index, score): first maximum.
fn max_by_first(iter: impl Iterator<Item = (usize, i32)>) -> (usize, i32) {
    let mut best: Option<(usize, i32)> = None;
    for v in iter {
        match best {
            None => best = Some(v),
            Some(b) if v.1 > b.1 => best = Some(v),
            _ => {}
        }
    }
    best.unwrap()
}

thread_local! {
    static DP_BUFFER: std::cell::RefCell<Vec<AlignmentPiece>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// `ScoringMatrix.Index` of every patch ending at each position: `out[end * (p + 1) + len]`.
pub fn patch_indices(sm: &ScoringMatrix, seq: &[u8]) -> Vec<usize> {
    let p = sm.patch_size;
    let mut out = vec![0usize; (seq.len() + 1) * (p + 1)];
    for end in 1..=seq.len() {
        for len in 1..=p.min(end) {
            out[end * (p + 1) + len] = sm.index(&seq[end - len..end]);
        }
    }
    out
}

impl Alignment {
    pub fn new(
        read_a: Arc<Read>,
        read_b: Arc<Read>,
        sm: &ScoringMatrix,
        ty: AlignmentType,
        read_a_index: i32,
    ) -> Alignment {
        // Precompute the scoring matrix index of every patch ending at each position (same values as
        // ScoringMatrix.Index(SubSpan(index - len, len))).
        let p = sm.patch_size;
        let idx_a = patch_indices(sm, read_a.seq());
        let idx_b = patch_indices(sm, read_b.seq());
        let scorer = |ia: usize, la: usize, ib: usize, lb: usize| {
            sm.score_idx(idx_a[ia * (p + 1) + la], idx_b[ib * (p + 1) + lb])
        };
        Alignment::compute(read_a, read_b, sm, ty, read_a_index, scorer)
    }

    /// The alignment itself. `scorer(index_a, len_a, index_b, len_b)` must return
    /// `ScoringMatrix.Score(seq_a[index_a - len_a..index_a], seq_b[index_b - len_b..index_b])`.
    pub fn compute<F: Fn(usize, usize, usize, usize) -> i8>(
        read_a: Arc<Read>,
        read_b: Arc<Read>,
        sm: &ScoringMatrix,
        ty: AlignmentType,
        read_a_index: i32,
        scorer: F,
    ) -> Alignment {
        let seq_a = read_a.seq();
        let seq_b = read_b.seq();
        let (la, lb) = (seq_a.len(), seq_b.len());
        let w = lb + 1;
        // DP matrix buffer reused per thread (fully reset to the default value, as a new C# array).
        let mut matrix = DP_BUFFER.with(|b| std::mem::take(&mut *b.borrow_mut()));
        matrix.clear();
        matrix.resize((la + 1) * w, AlignmentPiece::default());
        let mut high: (i32, usize, usize) = (0, 0, 0);
        let gs = sm.gap_start_penalty;
        let ge = sm.gap_extend_penalty;

        if matches!(
            ty,
            AlignmentType::Global | AlignmentType::GlobalForB | AlignmentType::EndAlignment
        ) {
            for b in 0..=lb {
                matrix[b] = AlignmentPiece::new(
                    if b == 0 {
                        0
                    } else if b == 1 {
                        gs as i32
                    } else {
                        gs as i32 + (b as i32 - 1) * ge as i32
                    },
                    if b == 0 {
                        0
                    } else if b == 1 {
                        gs
                    } else {
                        ge
                    },
                    0,
                    if b == 0 { 0 } else { 1 },
                );
            }
        }
        if ty == AlignmentType::Global {
            for a in 0..=la {
                matrix[a * w] = AlignmentPiece::new(
                    if a == 0 {
                        0
                    } else if a == 1 {
                        gs as i32
                    } else {
                        gs as i32 + (a as i32 - 1) * ge as i32
                    },
                    if a == 0 {
                        0
                    } else if a == 1 {
                        gs
                    } else {
                        ge
                    },
                    if a == 0 { 0 } else { 1 },
                    0,
                );
            }
        }

        let p = sm.patch_size;
        let local = ty == AlignmentType::Local;
        let fix_gap = crate::fixes::GAP_EXTEND.load(std::sync::atomic::Ordering::Relaxed);
        let mut moves: Vec<(usize, usize)> = Vec::new();
        for len_a in 0..=p {
            for len_b in 0..=p {
                if !((len_a == 0 && len_b != 1) || (len_b == 0 && len_a != 1)) {
                    moves.push((len_a, len_b));
                }
            }
        }

        for index_a in 1..=la {
            for index_b in 1..=lb {
                let mut value = AlignmentPiece::default();
                let mut first = true;
                // Same moves in the same order as the C# `for len_a { for len_b { continue if ... } }`.
                for &(len_a, len_b) in &moves {
                    if len_a > index_a || len_b > index_b {
                        continue;
                    }
                    // SAFETY: len_a <= index_a <= la and len_b <= index_b <= lb (checked just above), so the
                    // index is < (la + 1) * (lb + 1) = matrix.len().
                    let previous =
                        unsafe { *matrix.get_unchecked((index_a - len_a) * w + index_b - len_b) };
                    let local_score: i8 = if len_a == 0 || len_b == 0 {
                        // `seq[i] == GapChar` compares AminoAcid with a boxed char: always false in C#.
                        if (len_a == 0 && previous.step_a == 0)
                            || (len_b == 0 && previous.step_b == 0)
                            || (fix_gap && len_a == 0 && seq_a[index_a - 1] == sm.gap_char)
                            || (fix_gap && len_b == 0 && seq_b[index_b - 1] == sm.gap_char)
                        {
                            ge
                        } else {
                            gs
                        }
                    } else {
                        scorer(index_a, len_a, index_b, len_b)
                    };
                    if local_score == 0 {
                        continue;
                    }
                    let step_score = previous.score + local_score as i32;
                    if step_score > value.score || (first && !local) {
                        value =
                            AlignmentPiece::new(step_score, local_score, len_a as u8, len_b as u8);
                        first = false;
                    }
                }
                if value.score > high.0 {
                    high = (value.score, index_a, index_b);
                }
                if value.score < 0 && local {
                    value = AlignmentPiece::new(0, 0, 0, 0);
                }
                matrix[index_a * w + index_b] = value;
            }
        }

        match ty {
            AlignmentType::Global => high = (matrix[la * w + lb].score, la, lb),
            AlignmentType::GlobalForB => {
                let v = max_by_first((0..=la).map(|i| (i, matrix[i * w + lb].score)));
                high = (v.1, v.0, lb);
            }
            AlignmentType::EndAlignment => {
                let v = max_by_first((0..=lb).map(|i| (i, matrix[la * w + i].score)));
                high = (v.1, la, v.0);
            }
            AlignmentType::ReadAlign => {
                let axis_a = max_by_first((0..=la).map(|i| (i, matrix[i * w + lb].score)));
                let axis_b = max_by_first((0..=lb).map(|i| (i, matrix[la * w + i].score)));
                if axis_a.1 > axis_b.1 {
                    high = (axis_a.1, axis_a.0, lb);
                } else {
                    high = (axis_b.1, la, axis_b.0);
                }
            }
            AlignmentType::Local => {}
        }
        let score = high.0;

        let mut path = Vec::new();
        let (mut ia, mut ib) = (high.1, high.2);
        while !(ia == 0 && ib == 0) {
            let value = matrix[ia * w + ib];
            if value.step_a == 0 && value.step_b == 0 {
                break;
            }
            ia -= value.step_a as usize;
            ib -= value.step_b as usize;
            path.push(value);
        }
        path.reverse();
        DP_BUFFER.with(|b| *b.borrow_mut() = matrix);
        Alignment::from_parts(read_a, read_b, path, ia, ib, score, read_a_index)
    }

    /// Shared statistics computation of both C# constructors.
    fn from_parts(
        read_a: Arc<Read>,
        read_b: Arc<Read>,
        path: Vec<AlignmentPiece>,
        start_a: usize,
        start_b: usize,
        score: i32,
        read_a_index: i32,
    ) -> Alignment {
        let (
            mut len_a,
            mut len_b,
            mut identical,
            mut mismatches,
            mut similar,
            mut gap_in_a,
            mut gap_in_b,
        ) = (0usize, 0usize, 0, 0, 0, 0, 0);
        for piece in &path {
            if piece.step_a == 1 && piece.step_b == 1 {
                if read_a.seq()[len_a + start_a] == read_b.seq()[len_b + start_b] {
                    identical += 1;
                } else {
                    mismatches += 1;
                }
            }
            if piece.step_a != 0 && piece.step_b != 0 {
                similar += 1;
            }
            if piece.step_a == 0 {
                gap_in_a += 1;
            }
            if piece.step_b == 0 {
                gap_in_b += 1;
            }
            len_a += piece.step_a as usize;
            len_b += piece.step_b as usize;
        }
        Alignment {
            score,
            path,
            start_a,
            start_b,
            read_a,
            read_a_index,
            read_b,
            unique: false,
            len_a,
            len_b,
            identical,
            mismatches,
            similar,
            gap_in_a,
            gap_in_b,
        }
    }

    /// Constructor from a path string (`Alignment(readA, readB, path, startA, startB, score)`).
    pub fn from_path(
        read_a: Arc<Read>,
        read_b: Arc<Read>,
        path: &str,
        start_a: usize,
        start_b: usize,
        score: i32,
    ) -> Alignment {
        let chars: Vec<char> = path.chars().collect();
        let mut pieces = Vec::new();
        let mut i = 0;
        while i < chars.len() {
            match chars[i] {
                'M' => pieces.push(AlignmentPiece::new(0, 0, 1, 1)),
                'I' => pieces.push(AlignmentPiece::new(0, 0, 0, 1)),
                'D' => pieces.push(AlignmentPiece::new(0, 0, 1, 0)),
                '*' => pieces.push(AlignmentPiece::new(0, 0, 0, 0)),
                'S' => {
                    let end = (i..chars.len()).find(|j| chars[*j] == ']').unwrap();
                    let inner: String = chars[i + 2..end].iter().collect();
                    let nums: Vec<u8> = inner
                        .split(',')
                        .map(|n| n.trim().parse().unwrap())
                        .collect();
                    pieces.push(AlignmentPiece::new(0, 0, nums[0], nums[1]));
                }
                _ => {}
            }
            i += 1;
        }
        Alignment::from_parts(read_a, read_b, pieces, start_a, start_b, score, -1)
    }

    pub fn short_path(&self) -> String {
        self.path.iter().map(|p| p.short_path()).collect()
    }

    pub fn very_short_path(&self) -> String {
        let items: Vec<String> = self.path.iter().map(|p| p.short_path()).collect();
        let mut out = String::new();
        let mut i = 0;
        while i < items.len() {
            let mut j = i;
            while j < items.len() && items[j] == items[i] {
                j += 1;
            }
            out.push_str(&format!("{}{}", j - i, items[i]));
            i = j;
        }
        out
    }

    pub fn percent_identity(&self) -> f64 {
        self.identical as f64 / self.len_a as f64
    }

    /// `GetQuerySubMatch`
    pub fn get_query_sub_match(&self, start_position: usize, length: usize) -> Vec<u8> {
        let mut out = Vec::new();
        let (mut pos_a, mut pos_b) = (self.start_a, self.start_b);
        for piece in &self.path {
            if pos_a > start_position && pos_a <= start_position + length {
                out.extend_from_slice(&self.read_b.seq()[pos_b..pos_b + piece.step_b as usize]);
            }
            pos_a += piece.step_a as usize;
            pos_b += piece.step_b as usize;
        }
        out
    }

    /// `Distance()`: (self score A + self score B) / 2 - Score
    pub fn distance(&self, sm: &ScoringMatrix) -> f64 {
        let self_score = |seq: &[u8]| -> f64 {
            let mut sum = 0.0;
            for a in seq {
                sum += sm.score(&[*a], &[*a]) as f64;
            }
            sum
        };
        (self_score(self.read_a.seq()) + self_score(self.read_b.seq())) / 2.0 - self.score as f64
    }

    /// `GetAtTemplateIndex`
    pub fn get_at_template_index(&self, position: usize) -> Option<u8> {
        if position < self.start_a || position > self.start_a + self.len_a {
            return None;
        }
        let mut pos_a = self.start_a;
        let mut pos_b = self.start_b;
        let b = self.read_b.seq();
        if position == self.start_a {
            return Some(b[pos_b]);
        }
        for piece in &self.path {
            pos_a += piece.step_a as usize;
            pos_b += piece.step_b as usize;
            if pos_a >= position {
                return Some(b[pos_b.min(b.len() - 1)]);
            }
        }
        None
    }

    /// `(Aligned, Scores)` as in C# `Aligned()`, used by tests/summary.
    pub fn aligned(&self) -> (String, String) {
        let blocks: Vec<char> = " ▁▂▃▄▅▆▇█".chars().collect();
        let blocks_neg: Vec<char> = " ▔▔▔▀▀▀▀█".chars().collect();
        let (mut sa, mut sb, mut sbl, mut sbn) =
            (String::new(), String::new(), String::new(), String::new());
        let (mut loc_a, mut loc_b) = (self.start_a, self.start_b);
        let pad = |s: String, l: usize| -> String {
            let n = s.chars().count();
            if n >= l {
                s
            } else {
                format!("{}{}", "·".repeat(l - n), s)
            }
        };
        for piece in &self.path {
            let l = piece.step_a.max(piece.step_b) as usize;
            if piece.step_a == 0 {
                sa.push_str(&"-".repeat(l));
            } else {
                let s = String::from_utf8_lossy(
                    &self.read_a.seq()[loc_a..loc_a + piece.step_a as usize],
                )
                .to_string();
                sa.push_str(&pad(s, l));
            }
            if piece.step_b == 0 {
                sb.push_str(&"-".repeat(l));
            } else {
                let s = String::from_utf8_lossy(
                    &self.read_b.seq()[loc_b..loc_b + piece.step_b as usize],
                )
                .to_string();
                sb.push_str(&pad(s, l));
            }
            let ls = piece.local_score as i32;
            sbl.push_str(&if ls < 0 || ls >= blocks.len() as i32 {
                " ".repeat(l)
            } else {
                blocks[ls as usize].to_string().repeat(l)
            });
            sbn.push_str(&if ls >= 0 || -ls >= blocks_neg.len() as i32 {
                " ".repeat(l)
            } else {
                blocks_neg[(-ls) as usize].to_string().repeat(l)
            });
            loc_a += piece.step_a as usize;
            loc_b += piece.step_b as usize;
        }
        (format!("{}\n{}", sa, sb), format!("{}\n{}", sbl, sbn))
    }
}
