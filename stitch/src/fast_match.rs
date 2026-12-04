//! Faster evaluation of `ScoringMatrix.Score` lookups during matching, with identical values.
//!
//! Many reads are aligned against the same set of templates. The patches (1..=PatchLength residues) of all
//! templates get a compact id once; for every read a small dense table `template patch × read patch` is
//! filled from the non zero entries of the scoring matrix. The DP then reads scores with a direct index
//! instead of a sparse lookup. The DP itself (`Alignment::compute`) is unchanged.

use std::sync::Arc;

use crate::alignment::{patch_indices, Alignment, AlignmentType};
use crate::read::Read;
use crate::scoring_matrix::ScoringMatrix;

const NONE: u32 = u32::MAX;

/// Template patch indices and their compact ids.
pub struct PreparedTemplate {
    idx: Vec<usize>,
    rows: Vec<u32>,
}

pub struct TemplateSet {
    /// patch index → compact id
    compact: Vec<u32>,
    n_rows: usize,
}

impl TemplateSet {
    pub fn new(sm: &ScoringMatrix, sequences: &[&[u8]]) -> (TemplateSet, Vec<PreparedTemplate>) {
        let mut set = TemplateSet {
            compact: Vec::new(),
            n_rows: 0,
        };
        let mut prepared = Vec::with_capacity(sequences.len());
        for seq in sequences {
            let idx = patch_indices(sm, seq);
            let rows = idx
                .iter()
                .map(|&a| {
                    if a == 0 {
                        return NONE;
                    }
                    if set.compact.len() <= a {
                        set.compact.resize(a + 1, NONE);
                    }
                    if set.compact[a] == NONE {
                        set.compact[a] = set.n_rows as u32;
                        set.n_rows += 1;
                    }
                    set.compact[a]
                })
                .collect();
            prepared.push(PreparedTemplate { idx, rows });
        }
        (set, prepared)
    }
}

/// Per read lookup table for one `TemplateSet`.
pub struct ReadTable {
    idx_b: Vec<usize>,
    n_slots: usize,
    table: Vec<i8>,
}

impl ReadTable {
    pub fn new(sm: &ScoringMatrix, set: &TemplateSet, seq_b: &[u8]) -> ReadTable {
        let idx_b = patch_indices(sm, seq_b);
        let n_slots = idx_b.len();
        let mut table = vec![0i8; set.n_rows * n_slots];
        let n1 = sm.n1();
        for (slot, &c) in idx_b.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let (rows, vals) = sm.column(c);
            for (a, v) in rows.iter().zip(vals) {
                let a = *a as usize;
                // Single × single entries are read from the dense table directly.
                if a < n1 && c < n1 {
                    continue;
                }
                if let Some(&k) = set.compact.get(a) {
                    if k != NONE {
                        table[k as usize * n_slots + slot] = *v;
                    }
                }
            }
        }
        ReadTable {
            idx_b,
            n_slots,
            table,
        }
    }
}

/// `new Alignment(template, read, alphabet, type)` using the prepared lookup tables.
pub fn align(
    template: Arc<Read>,
    prepared: &PreparedTemplate,
    read: Arc<Read>,
    table: &ReadTable,
    sm: &ScoringMatrix,
    ty: AlignmentType,
    read_a_index: i32,
) -> Alignment {
    let p1 = sm.patch_size + 1;
    let n1 = sm.n1();
    assert_eq!(prepared.idx.len(), (template.seq().len() + 1) * p1);
    assert_eq!(table.idx_b.len(), (read.seq().len() + 1) * p1);
    let scorer = |ia: usize, la: usize, ib: usize, lb: usize| {
        // SAFETY: the DP only calls the scorer with 1 <= la <= min(ia, p), 1 <= lb <= min(ib, p),
        // ia <= template length, ib <= read length, so both slots are inside the arrays (asserted above);
        // a patch whose index is >= n1 has a compact row id (TemplateSet::new) inside the table.
        unsafe {
            let a = *prepared.idx.get_unchecked(ia * p1 + la);
            let b = *table.idx_b.get_unchecked(ib * p1 + lb);
            if a < n1 && b < n1 {
                sm.dense_score(a, b)
            } else {
                *table.table.get_unchecked(
                    *prepared.rows.get_unchecked(ia * p1 + la) as usize * table.n_slots
                        + ib * p1
                        + lb,
                )
            }
        }
    };
    Alignment::compute(template, read, sm, ty, read_a_index, scorer)
}
