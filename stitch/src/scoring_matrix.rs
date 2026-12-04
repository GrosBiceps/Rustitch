//! Port of `Structs/ScoringMatrix.cs`.

use crate::helper::{combinations, int_pow, permutations, variations_pairs};

pub const STOP_CODON: u8 = b'*';

/// Symmetric sets: (score, list of sets, each set a list of sequences).
pub type SymmetricSets = Vec<(i8, Vec<Vec<Vec<u8>>>)>;
/// Asymmetric sets: (score, list of (from sequences, to sequences)).
pub type AsymmetricSets = Vec<(i8, Vec<(Vec<Vec<u8>>, Vec<Vec<u8>>)>)>;

#[derive(Debug)]
pub struct ScoringMatrix {
    /// The C# `sbyte[matrix_size, matrix_size]` (≈387 MB for patch size 3) stored sparsely with the exact
    /// same values: `dense` for single residue indices (0..=n), CSR rows for the rest. Absent = 0.
    dense: Vec<i8>,
    csr_start: Vec<u32>,
    csr_cols: Vec<u32>,
    csr_vals: Vec<i8>,
    /// Same multi residue entries by column (used to build per read lookup tables).
    csc_start: Vec<u32>,
    csc_rows: Vec<u32>,
    csc_vals: Vec<i8>,
    /// Writes during construction (later writes overwrite, as in C#).
    building: std::collections::HashMap<(usize, usize), i8>,
    /// Position of every char in the alphabet (`PositionInScoringMatrix`), -1 when absent.
    position: [i32; 256],
    /// Alphabet in definition order (keys of `PositionInScoringMatrix`).
    pub alphabet: Vec<u8>,
    pub gap_start_penalty: i8,
    pub gap_extend_penalty: i8,
    pub patch_size: usize,
    pub gap_char: u8,
    alphabet_size: usize,
    pub swap: i32,
}

impl ScoringMatrix {
    #[allow(clippy::too_many_arguments)]
    pub fn identity_matrix(
        alphabet: &[u8],
        symmetric: &SymmetricSets,
        asymmetric: &AsymmetricSets,
        identity: i8,
        mismatch: i8,
        gap_start: i8,
        gap_extend: i8,
        swap: i8,
        size: usize,
        gap_char: u8,
    ) -> ScoringMatrix {
        let n = alphabet.len();
        let mut m = vec![0i8; n * n];
        for x in 0..n {
            for y in 0..n {
                m[x * n + y] = if x == y { identity } else { mismatch };
            }
        }
        ScoringMatrix::new(
            &m, alphabet, symmetric, asymmetric, gap_start, gap_extend, swap, size, gap_char,
        )
    }

    /// `matrix` is a row-major `alphabet.len()` × `alphabet.len()` matrix.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        matrix: &[i8],
        alphabet: &[u8],
        symmetric: &SymmetricSets,
        asymmetric: &AsymmetricSets,
        gap_start: i8,
        gap_extend: i8,
        swap: i8,
        size: usize,
        gap_char: u8,
    ) -> ScoringMatrix {
        let n = alphabet.len();
        assert_eq!(
            matrix.len(),
            n * n,
            "Matrix size not fitting for given alphabet size"
        );
        let matrix_size = (int_pow(n as i32 + 1, size as u32) + 1) as usize;
        let mut position = [-1i32; 256];
        // ToDictionary: duplicate characters would throw in C#.
        for (i, c) in alphabet.iter().enumerate() {
            assert!(
                position[*c as usize] == -1,
                "An item with the same key has already been added"
            );
            position[*c as usize] = i as i32;
        }
        let mut sm = ScoringMatrix {
            dense: Vec::new(),
            csr_start: Vec::new(),
            csr_cols: Vec::new(),
            csr_vals: Vec::new(),
            csc_start: Vec::new(),
            csc_rows: Vec::new(),
            csc_vals: Vec::new(),
            building: std::collections::HashMap::new(),
            position,
            alphabet: alphabet.to_vec(),
            gap_start_penalty: gap_start,
            gap_extend_penalty: gap_extend,
            patch_size: size,
            gap_char,
            alphabet_size: n,
            swap: swap as i32,
        };
        for x in 0..n {
            for y in 0..n {
                sm.building.insert((x + 1, y + 1), matrix[x * n + y]);
            }
        }

        for (score, sets) in symmetric {
            for set in sets {
                let filtered: Vec<Vec<u8>> =
                    set.iter().filter(|s| s.len() <= size).cloned().collect();
                for (a, b) in variations_pairs(&filtered) {
                    let perms_a = permutations(&a);
                    let perms_b = permutations(&b);
                    for pa in &perms_a {
                        for pb in &perms_b {
                            sm.set_score(pa, pb, *score);
                        }
                    }
                }
            }
        }

        for (score, sets) in asymmetric {
            for (from, to) in sets {
                for a in from.iter().filter(|s| s.len() <= size) {
                    for b in to.iter().filter(|s| s.len() <= size) {
                        let perms_a = permutations(a);
                        let perms_b = permutations(b);
                        for pa in &perms_a {
                            for pb in &perms_b {
                                sm.set_score(pa, pb, *score);
                            }
                        }
                    }
                }
            }
        }

        if swap != 0 {
            let mut len = size;
            while len >= 2 {
                for set in combinations(alphabet, len) {
                    if !set.iter().any(|i| *i != set[0]) {
                        continue;
                    }
                    for perm in permutations(&set) {
                        let v = (len as i32 * swap as i32) as i8;
                        sm.set_score(&set, &perm, v);
                        sm.set_score(&perm, &set, v);
                    }
                }
                len -= 1;
            }
        }
        sm.finalize(matrix_size);
        sm
    }

    /// Builds the lookup structures from the construction writes.
    fn finalize(&mut self, matrix_size: usize) {
        let n1 = self.alphabet_size + 1;
        self.dense = vec![0i8; n1 * n1];
        let mut rows: Vec<Vec<(u32, i8)>> = Vec::new();
        for (&(a, b), &v) in &self.building {
            assert!(
                a < matrix_size && b < matrix_size,
                "Index was outside the bounds of the array."
            );
            if v == 0 {
                continue;
            }
            if a < n1 && b < n1 {
                self.dense[a * n1 + b] = v;
            } else {
                if rows.len() <= a {
                    rows.resize(a + 1, Vec::new());
                }
                rows[a].push((b as u32, v));
            }
        }
        self.building = std::collections::HashMap::new();
        self.csr_start = Vec::with_capacity(rows.len() + 1);
        self.csr_start.push(0);
        for row in rows.iter_mut() {
            row.sort_unstable_by_key(|e| e.0);
            for (c, v) in row.iter() {
                self.csr_cols.push(*c);
                self.csr_vals.push(*v);
            }
            self.csr_start.push(self.csr_cols.len() as u32);
        }
        let mut cols: Vec<Vec<(u32, i8)>> = Vec::new();
        for (a, row) in rows.iter().enumerate() {
            for (b, v) in row {
                if cols.len() <= *b as usize {
                    cols.resize(*b as usize + 1, Vec::new());
                }
                cols[*b as usize].push((a as u32, *v));
            }
        }
        self.csc_start = vec![0];
        for col in &cols {
            for (a, v) in col {
                self.csc_rows.push(*a);
                self.csc_vals.push(*v);
            }
            self.csc_start.push(self.csc_rows.len() as u32);
        }
    }

    /// Size of the single residue index range (indices `0..n1` are empty or single residues).
    #[inline]
    pub fn n1(&self) -> usize {
        self.alphabet_size + 1
    }

    /// Score of two single residue indices (`a, b < n1`).
    #[inline]
    pub fn dense_score(&self, a: usize, b: usize) -> i8 {
        self.dense[a * self.n1() + b]
    }

    /// Non zero entries `(row, score)` of column `b` that involve at least one multi residue patch.
    pub fn column(&self, b: usize) -> (&[u32], &[i8]) {
        if b + 1 >= self.csc_start.len() {
            return (&[], &[]);
        }
        let (s, e) = (self.csc_start[b] as usize, self.csc_start[b + 1] as usize);
        (&self.csc_rows[s..e], &self.csc_vals[s..e])
    }

    /// `ScoringMatrix.Default()`
    pub fn default_matrix() -> ScoringMatrix {
        let s = |x: &str| x.bytes().collect::<Vec<u8>>();
        let symmetric: SymmetricSets = vec![(
            5,
            vec![
                vec![s("I"), s("L"), s("J")],
                vec![s("GG"), s("N")],
                vec![s("EV"), s("DL"), s("DI"), s("DJ")],
            ],
        )];
        let asymmetric: AsymmetricSets = vec![(3, vec![(vec![s("Q")], vec![s("E")])])];
        ScoringMatrix::identity_matrix(
            b"ARNDCQEGHILJKMFPSTWYVBZX.*",
            &symmetric,
            &asymmetric,
            8,
            -1,
            -5,
            -5,
            2,
            3,
            b'.',
        )
    }

    /// `ScoringMatrix.Blosum62()`
    pub fn blosum62() -> ScoringMatrix {
        #[rustfmt::skip]
        let m: [[i8; 24]; 24] = [
[4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 1, -4],
[-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, 1, -4],
[-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, 1, -4],
[-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, 1, -4],
[0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, 1, -4],
[-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, 1, -4],
[-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, 1, -4],
[0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, 1, -4],
[-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, 1, -4],
[-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, 1, -4],
[-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, 1, -4],
[-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, 1, -4],
[-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, 1, -4],
[-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, 1, -4],
[-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, 1, -4],
[1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 1, -4],
[0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 1, -4],
[-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, 1, -4],
[-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, 1, -4],
[0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, 1, -4],
[-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, 1, -4],
[-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, 1, -4],
[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -4],
[-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1],
        ];
        let flat: Vec<i8> = m.iter().flatten().cloned().collect();
        ScoringMatrix::new(
            &flat,
            b"ARNDCQEGHILKMFPSTWYVBZX.",
            &Vec::new(),
            &Vec::new(),
            -12,
            -1,
            -1,
            1,
            b'.',
        )
    }

    /// `ScoringMatrix.TestMatrix()`
    pub fn test_matrix() -> ScoringMatrix {
        ScoringMatrix::identity_matrix(
            b"ABC.*",
            &vec![(5, vec![])],
            &vec![(3, vec![])],
            1,
            0,
            -12,
            -1,
            0,
            1,
            b'.',
        )
    }

    #[inline]
    pub fn index(&self, data: &[u8]) -> usize {
        let mut index: usize = 0;
        for d in data {
            index *= self.alphabet_size;
            index += self.pos(*d) as usize + 1;
        }
        index
    }

    /// Position in the alphabet; panics like the C# dictionary lookup for unknown characters.
    #[inline]
    pub fn pos(&self, c: u8) -> i32 {
        let p = self.position[c as usize];
        if p < 0 {
            panic!(
                "The given key '{}' was not present in the dictionary.",
                c as char
            );
        }
        p
    }

    #[inline]
    pub fn score(&self, a: &[u8], b: &[u8]) -> i8 {
        self.score_idx(self.index(a), self.index(b))
    }

    /// Score by precomputed indices (see `index`).
    #[inline]
    pub fn score_idx(&self, a: usize, b: usize) -> i8 {
        let n1 = self.alphabet_size + 1;
        if a < n1 && b < n1 {
            return self.dense[a * n1 + b];
        }
        if a + 1 >= self.csr_start.len() {
            return 0;
        }
        let (s, e) = (self.csr_start[a] as usize, self.csr_start[a + 1] as usize);
        let cols = &self.csr_cols[s..e];
        match cols.binary_search(&(b as u32)) {
            Ok(i) => self.csr_vals[s + i],
            Err(_) => 0,
        }
    }

    fn set_score(&mut self, a: &[u8], b: &[u8], score: i8) {
        let (ia, ib) = (self.index(a), self.index(b));
        self.building.insert((ia, ib), score);
    }

    pub fn contains(&self, c: u8) -> bool {
        self.position[c as usize] >= 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of tests/ScoringMatrixTest.cs is in tests/core.rs
    #[test]
    fn default_scores() {
        let m = ScoringMatrix::default_matrix();
        assert_eq!(m.score(b"A", b"A"), 8);
        assert_eq!(m.score(b"A", b"R"), -1);
        assert_eq!(m.score(b"I", b"L"), 5);
        assert_eq!(m.score(b"Q", b"E"), 3);
        assert_eq!(m.score(b"E", b"Q"), -1);
    }
}
