//! Port of `Structs/PhylogeneticTree.cs` (used by the HTML report): neighbour joining tree of the templates
//! of a segment, rooted on a random outgroup, and the score hierarchy (`ProteinHierarchyTree`).

use std::sync::Arc;

use indexmap::IndexMap;
use rayon::prelude::*;

use crate::alignment::{Alignment, AlignmentType};
use crate::helper::DotnetRandom;
use crate::read::Read;
use crate::scoring_matrix::ScoringMatrix;
use crate::template::round_half_even;

/// `Tree<TValue>`: leaves carry their index in the original list; branches carry a value too.
#[derive(Clone, Debug)]
pub enum Tree<T> {
    Leaf {
        index: usize,
        value: T,
    },
    Node {
        index: usize,
        value: T,
        left: (f64, Box<Tree<T>>),
        right: (f64, Box<Tree<T>>),
    },
}

impl<T: Clone> Tree<T> {
    pub fn value(&self) -> &T {
        match self {
            Tree::Leaf { value, .. } | Tree::Node { value, .. } => value,
        }
    }

    fn index(&self) -> usize {
        match self {
            Tree::Leaf { index, .. } | Tree::Node { index, .. } => *index,
        }
    }

    /// `Remodel(f)`: pre-order (the node before its children).
    pub fn remodel<U, F: FnMut(&Tree<T>) -> U>(&self, f: &mut F) -> Tree<U> {
        let v = f(self);
        match self {
            Tree::Leaf { index, .. } => Tree::Leaf {
                index: *index,
                value: v,
            },
            Tree::Node {
                index, left, right, ..
            } => {
                let l = (left.0, Box::new(left.1.remodel(f)));
                let r = (right.0, Box::new(right.1.remodel(f)));
                Tree::Node {
                    index: *index,
                    value: v,
                    left: l,
                    right: r,
                }
            }
        }
    }

    /// `Remodel((t, depth) => ...)`: pre-order with depth.
    pub fn remodel_depth<U, F: FnMut(&Tree<T>, usize) -> U>(
        &self,
        f: &mut F,
        depth: usize,
    ) -> Tree<U> {
        let v = f(self, depth);
        match self {
            Tree::Leaf { index, .. } => Tree::Leaf {
                index: *index,
                value: v,
            },
            Tree::Node {
                index, left, right, ..
            } => {
                let l = (left.0, Box::new(left.1.remodel_depth(f, depth + 1)));
                let r = (right.0, Box::new(right.1.remodel_depth(f, depth + 1)));
                Tree::Node {
                    index: *index,
                    value: v,
                    left: l,
                    right: r,
                }
            }
        }
    }

    /// `ReverseRemodel(tree, leaf)`: post-order (children first, left then right).
    pub fn reverse_remodel<U: Clone, FT: FnMut(&U, &U, &T) -> U, FL: FnMut(&T) -> U>(
        &self,
        ft: &mut FT,
        fl: &mut FL,
    ) -> Tree<U> {
        match self {
            Tree::Leaf { index, value } => Tree::Leaf {
                index: *index,
                value: fl(value),
            },
            Tree::Node {
                index,
                value,
                left,
                right,
            } => {
                let l = left.1.reverse_remodel(ft, fl);
                let r = right.1.reverse_remodel(ft, fl);
                let v = ft(l.value(), r.value(), value);
                Tree::Node {
                    index: *index,
                    value: v,
                    left: (left.0, Box::new(l)),
                    right: (right.0, Box::new(r)),
                }
            }
        }
    }

    /// `Fold(seed, f)`: pre-order over every value.
    pub fn fold_values<A, F: FnMut(A, &T) -> A>(&self, seed: A, f: &mut F) -> A {
        match self {
            Tree::Leaf { value, .. } => f(seed, value),
            Tree::Node {
                value, left, right, ..
            } => {
                let a = f(seed, value);
                let a = left.1.fold_values(a, f);
                right.1.fold_values(a, f)
            }
        }
    }

    /// `Fold((value, ad, a, bd, b) => ..., leaf)`: post-order with distances.
    pub fn fold_branches<A, FT: FnMut(&T, f64, A, f64, A) -> A, FL: FnMut(&T) -> A>(
        &self,
        ft: &mut FT,
        fl: &mut FL,
    ) -> A {
        match self {
            Tree::Leaf { value, .. } => fl(value),
            Tree::Node {
                value, left, right, ..
            } => {
                let a = left.1.fold_branches(ft, fl);
                let b = right.1.fold_branches(ft, fl);
                ft(value, left.0, a, right.0, b)
            }
        }
    }

    /// `Fold((left, right) => ..., (index, value) => ...)`.
    pub fn fold_leaves<A, FT: FnMut(A, A) -> A + Copy, FL: FnMut(usize, &T) -> A + Copy>(
        &self,
        ft: FT,
        fl: FL,
    ) -> A {
        match self {
            Tree::Leaf { index, value } => {
                let mut fl = fl;
                fl(*index, value)
            }
            Tree::Node { left, right, .. } => {
                let a = left.1.fold_leaves(ft, fl);
                let b = right.1.fold_leaves(ft, fl);
                let mut ft = ft;
                ft(a, b)
            }
        }
    }

    /// `Apply(tree, leaf)`: pre-order.
    pub fn apply<FT: FnMut(&Tree<T>), FL: FnMut(&T)>(&self, ft: &mut FT, fl: &mut FL) {
        match self {
            Tree::Leaf { value, .. } => fl(value),
            Tree::Node { left, right, .. } => {
                ft(self);
                left.1.apply(ft, fl);
                right.1.apply(ft, fl);
            }
        }
    }
}

/// `PhylogeneticTree.CreateTree(sequences, addOutGroup: true)`. Leaf values are the names.
pub fn create_tree(sequences: &[(String, Arc<Read>)]) -> Tree<Option<String>> {
    let alphabet = ScoringMatrix::blosum62();
    let mut seqs: Vec<(String, Arc<Read>)> = sequences.to_vec();
    // Average length, then the outgroup from `new Random(42)` over the alphabet keys
    let mut sum = 0.0;
    for (_, r) in &seqs {
        sum += r.seq().len() as f64;
    }
    let avg = sum / seqs.len() as f64;
    let mut random = DotnetRandom::new(42);
    let keys = alphabet.alphabet.clone();
    let out_len = round_half_even(avg) as usize;
    let out_seq: Vec<u8> = (0..out_len)
        .map(|_| keys[random.next(keys.len() as i32) as usize])
        .collect();
    seqs.push((
        "OutGroup".to_string(),
        Arc::new(Read::simple(out_seq, None, "R", None)),
    ));

    let mut length = seqs.len();
    let mut distance: Vec<Vec<f64>> = (0..length)
        .into_par_iter()
        .map(|i| {
            (0..length)
                .map(|j| {
                    Alignment::new(
                        seqs[i].1.clone(),
                        seqs[j].1.clone(),
                        &alphabet,
                        AlignmentType::Global,
                        0,
                    )
                    .distance(&alphabet)
                })
                .collect()
        })
        .collect();

    let mut leaves: Vec<Tree<Option<String>>> = (0..length)
        .map(|i| Tree::Leaf {
            index: i,
            value: Some(seqs[i].0.clone()),
        })
        .collect();

    while length > 2 {
        let mut rows = vec![0.0f64; length];
        for i in 0..length {
            for j in 0..length {
                rows[i] += distance[i][j];
            }
        }
        let n2 = (length - 2) as f64;
        let mut min = (f64::MAX, 0usize, 0usize);
        for i in 0..length {
            for j in 0..length {
                let q = n2 * distance[i][j] - rows[i] - rows[j];
                if i != j && q < min.0 {
                    min = (q, i.min(j), i.max(j));
                }
            }
        }
        let (a, b) = (min.1, min.2);
        let d = distance[a][b] / 2.0 + (rows[a] - rows[b]) / (2.0 * (length as f64 - 2.0));
        let node = Tree::Node {
            index: 0,
            value: None,
            left: (d, Box::new(leaves[a].clone())),
            right: (distance[a][b] - d, Box::new(leaves[b].clone())),
        };
        length -= 1;
        let mut new_distance = vec![vec![0.0f64; length]; length];
        let mut new_leaves: Vec<Option<Tree<Option<String>>>> = vec![None; length];
        let mut skip_row = 0;
        for i in 0..length + 1 {
            if i == b {
                skip_row = 1;
                continue;
            } else if i == a {
                new_leaves[i - skip_row] = Some(node.clone());
            } else {
                new_leaves[i - skip_row] = Some(leaves[i].clone());
            }
            let mut skip_column = 0;
            for j in 0..length + 1 {
                if j == b {
                    skip_column = 1;
                } else if i == a {
                    new_distance[i - skip_row][j - skip_column] =
                        (distance[a][j] + distance[b][j] + distance[a][b]) / 2.0;
                } else if j == a {
                    new_distance[i - skip_row][j - skip_column] =
                        (distance[a][i] + distance[b][i] + distance[a][b]) / 2.0;
                } else {
                    new_distance[i - skip_row][j - skip_column] = distance[i][j];
                }
            }
        }
        distance = new_distance;
        leaves = new_leaves.into_iter().map(|l| l.unwrap()).collect();
    }

    let output = Tree::Node {
        index: 0,
        value: None,
        left: (distance[0][1] / 2.0, Box::new(leaves[0].clone())),
        right: (distance[0][1] / 2.0, Box::new(leaves[1].clone())),
    };

    // Path (as left/right steps) to the last node named "OutGroup" in pre-order.
    fn find(t: &Tree<Option<String>>, current: &mut Vec<bool>, path: &mut Option<Vec<bool>>) {
        if t.value().as_deref() == Some("OutGroup") {
            *path = Some(current.clone());
        }
        if let Tree::Node { left, right, .. } = t {
            current.push(true);
            find(&left.1, current, path);
            current.pop();
            current.push(false);
            find(&right.1, current, path);
            current.pop();
        }
    }
    let mut path = None;
    find(&output, &mut Vec::new(), &mut path);
    let path = path.expect("OutGroup not found in tree");

    let mut new_branch: (f64, Tree<Option<String>>) = (
        -1.0,
        Tree::Leaf {
            index: 0,
            value: Some(String::new()),
        },
    );
    let mut output = output;
    for (k, &go_left) in path.iter().enumerate() {
        let Tree::Node { left, right, .. } = output else {
            unreachable!()
        };
        let (ld, lt) = (left.0, *left.1);
        let (rd, rt) = (right.0, *right.1);
        if go_left {
            new_branch = if k == 0 {
                (rd + ld, rt)
            } else {
                (
                    ld,
                    Tree::Node {
                        index: 0,
                        value: None,
                        left: (new_branch.0, Box::new(new_branch.1)),
                        right: (rd, Box::new(rt)),
                    },
                )
            };
            output = lt;
        } else {
            new_branch = if k == 0 {
                (rd + ld, lt)
            } else {
                (
                    rd,
                    Tree::Node {
                        index: 0,
                        value: None,
                        left: (new_branch.0, Box::new(new_branch.1)),
                        right: (ld, Box::new(lt)),
                    },
                )
            };
            output = rt;
        }
    }
    new_branch.1
}

/// Node data of the `ProteinHierarchyTree.DataTree`.
#[derive(Clone, Debug, Default)]
pub struct NodeData {
    pub score: i32,
    pub unique_score: i32,
    pub matches: i32,
    pub unique_matches: i32,
    pub area: f64,
    pub unique_area: f64,
    pub name: String,
}

/// `ProteinHierarchyTree(tree, matches)`. `matches` = (ReadB identifier, ReadAIndex, Unique, Score, Similar,
/// ReadA.TotalArea) of all matches of the segment, in template then match order.
pub fn protein_hierarchy_tree(
    tree: &Tree<Option<String>>,
    matches: &[(String, usize, bool, i32, i32, f64)],
) -> Tree<NodeData> {
    let set_tree: Tree<(Vec<usize>, String)> = tree.remodel(&mut |branch| match branch {
        Tree::Leaf { index, value } => (vec![*index], value.clone().unwrap_or_default()),
        Tree::Node { .. } => {
            let all = branch.fold_leaves(
                |mut a: Vec<usize>, b: Vec<usize>| {
                    for x in b {
                        if !a.contains(&x) {
                            a.push(x);
                        }
                    }
                    a
                },
                |i, _| vec![i],
            );
            (all, String::new())
        }
    });

    // GroupBy ReadB identifier (first occurrence order)
    let mut groups: IndexMap<&str, (Vec<usize>, bool, i32, i32, f64)> = IndexMap::new();
    for (id, a_index, unique, score, similar, area) in matches {
        groups
            .entry(id.as_str())
            .and_modify(|g| {
                if !g.0.contains(a_index) {
                    g.0.push(*a_index);
                }
            })
            .or_insert((vec![*a_index], *unique, *score, *similar, *area));
    }
    let mut match_sets: Vec<(Vec<usize>, bool, i32, i32, f64)> = groups.into_values().collect();

    set_tree.remodel(&mut |branch| {
        let (members, name) = branch.value();
        let mut d = NodeData {
            name: name.clone(),
            ..Default::default()
        };
        let mut i = 0;
        while i < match_sets.len() {
            let superset = members.iter().all(|m| match_sets[i].0.contains(m));
            if superset {
                if match_sets[i].1 {
                    d.unique_score += match_sets[i].2;
                    d.unique_matches += match_sets[i].3;
                    d.unique_area += match_sets[i].4;
                } else {
                    d.score += match_sets[i].2;
                    d.matches += match_sets[i].3;
                    d.area += match_sets[i].4;
                }
                match_sets[i].0.retain(|x| !members.contains(x));
                if match_sets[i].0.is_empty() {
                    match_sets.remove(i);
                    continue;
                }
            }
            i += 1;
        }
        d
    })
}

impl<T: Clone> Tree<T> {
    pub fn leaf_index(&self) -> usize {
        self.index()
    }
}
