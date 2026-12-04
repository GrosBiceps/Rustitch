//! Port of `Structs/ScoringMatrix.cs`.

use crate::helper::{combinations, int_pow, permutations, variations_pairs};

pub const STOP_CODON: u8 = b'*';

/// Symmetric sets: (score, list of sets, each set a list of sequences).
pub type SymmetricSets = Vec<(i8, Vec<Vec<Vec<u8>>>)>;
/// Asymmetric sets: (score, list of (from sequences, to sequences)).
pub type AsymmetricSets = Vec<(i8, Vec<(Vec<Vec<u8>>, Vec<Vec<u8>>)>)>;

#[derive(Debug)]
pub struct ScoringMatrix {
    /// Flattened `sbyte[matrix_size, matrix_size]`.
    matrix: Vec<i8>,
    matrix_size: usize,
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
            matrix: vec![0i8; matrix_size * matrix_size],
            matrix_size,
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
                sm.matrix[(x + 1) * matrix_size + y + 1] = matrix[x * n + y];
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
        sm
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
        self.matrix[self.index(a) * self.matrix_size + self.index(b)]
    }

    /// Score by precomputed indices (see `index`).
    #[inline]
    pub fn score_idx(&self, a: usize, b: usize) -> i8 {
        self.matrix[a * self.matrix_size + b]
    }

    fn set_score(&mut self, a: &[u8], b: &[u8], score: i8) {
        let (ia, ib) = (self.index(a), self.index(b));
        self.matrix[ia * self.matrix_size + ib] = score;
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
