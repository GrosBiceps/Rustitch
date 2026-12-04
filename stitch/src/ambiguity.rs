//! Port of `TemplateMatching/Ambiguity.cs` and `Template.SequenceAmbiguityAnalysis` (used by the HTML
//! report). The C# `AmbiguityTreeNode` is a struct holding a reference to a shared `List`, nodes get
//! shared by `Simplify`, so nodes are `Rc<RefCell<..>>` here and identity is pointer identity.

use std::cell::RefCell;
use std::collections::HashSet;
use std::rc::Rc;

use indexmap::{IndexMap, IndexSet};

use crate::helper::dotnet_sort;
use crate::template::Template;

pub type NodeRef = Rc<RefCell<TreeNode>>;

#[derive(Debug)]
pub struct TreeNode {
    pub variant: u8,
    pub connections: Vec<(f64, NodeRef)>,
}

pub fn new_node(variant: u8) -> NodeRef {
    Rc::new(RefCell::new(TreeNode {
        variant,
        connections: Vec::new(),
    }))
}

fn variant(n: &NodeRef) -> u8 {
    n.borrow().variant
}

pub fn add_path(node: &NodeRef, path: &[u8], intensity: f64, perfect: bool) {
    if path.is_empty() {
        return;
    }
    if node.borrow().connections.is_empty() {
        let next = new_node(path[0]);
        add_path(&next, &path[1..], intensity, perfect);
        node.borrow_mut().connections.push((intensity, next));
        return;
    }
    if let Some(tail) = tail(node) {
        if path.iter().zip(tail.iter()).all(|(a, b)| a == b) {
            let next = node.borrow().connections[0].1.clone();
            add_path(&next, &path[1..], intensity, perfect);
            node.borrow_mut().connections[0].0 += intensity;
            return;
        }
    }
    let existing = node
        .borrow()
        .connections
        .iter()
        .position(|c| variant(&c.1) == path[0]);
    if let (true, Some(i)) = (perfect, existing) {
        node.borrow_mut().connections[i].0 += intensity;
        let next = node.borrow().connections[i].1.clone();
        add_path(&next, &path[1..], intensity, true);
    } else {
        let next = new_node(path[0]);
        add_path(&next, &path[1..], intensity, false);
        node.borrow_mut().connections.push((intensity, next));
    }
}

fn reverse_tail(node: &NodeRef) -> Option<Vec<u8>> {
    let n = node.borrow();
    if n.connections.len() > 1 {
        None
    } else if n.connections.is_empty() {
        Some(vec![n.variant])
    } else {
        let mut t = reverse_tail(&n.connections[0].1)?;
        t.push(n.variant);
        Some(t)
    }
}

fn tail(node: &NodeRef) -> Option<Vec<u8>> {
    reverse_tail(node).map(|mut t| {
        t.reverse();
        t
    })
}

pub fn simplify(root: &NodeRef) {
    let mut levels: Vec<Vec<(NodeRef, NodeRef)>> = vec![vec![(root.clone(), root.clone())]];
    let mut to_scan: Vec<(usize, NodeRef)> = vec![(0, root.clone())];
    while let Some((level, node)) = to_scan.pop() {
        let children: Vec<NodeRef> = node
            .borrow()
            .connections
            .iter()
            .map(|c| c.1.clone())
            .collect();
        for child in children {
            while levels.len() < level + 2 {
                levels.push(Vec::new());
            }
            to_scan.push((level + 1, child.clone()));
            levels[level + 1].push((node.clone(), child));
        }
    }
    levels.reverse();
    let n_levels = levels.len();
    for level in levels.iter().take(n_levels - 1) {
        // GroupBy keeps the order of first occurrence
        let mut groups: IndexMap<u8, Vec<(NodeRef, NodeRef)>> = IndexMap::new();
        for (p, n) in level {
            groups
                .entry(variant(n))
                .or_default()
                .push((p.clone(), n.clone()));
        }
        for (key, group) in groups {
            if group.len() == 1 {
                continue;
            }
            let mut seen_before: Vec<(NodeRef, Vec<u8>)> = Vec::new();
            let mut sorted: Vec<(NodeRef, NodeRef, usize)> = group
                .into_iter()
                .map(|(p, n)| {
                    let c = reverse_tail(&n).map_or(0, |t| t.len());
                    (p, n, c)
                })
                .collect();
            dotnet_sort(&mut sorted, |a, b| b.2.cmp(&a.2));
            for (parent, node, _) in sorted {
                let Some(tail_list) = tail(&node) else {
                    continue;
                };
                let mut placed = false;
                for (other, other_tail) in &seen_before {
                    if tail_list.iter().zip(other_tail.iter()).all(|(a, b)| a == b) {
                        if node.borrow().connections.len() == 1
                            && other.borrow().connections.len() == 1
                        {
                            let add = node.borrow().connections[0].0;
                            other.borrow_mut().connections[0].0 += add;
                        }
                        let index = parent
                            .borrow()
                            .connections
                            .iter()
                            .position(|c| variant(&c.1) == key)
                            .expect("FindIndex");
                        parent.borrow_mut().connections[index].1 = other.clone();
                        placed = true;
                        break;
                    }
                }
                if !placed {
                    seen_before.push((node.clone(), tail_list));
                }
            }
        }
    }
}

pub fn topology(root: &NodeRef) -> String {
    let mut levels = vec![0usize];
    let mut to_scan: Vec<(usize, NodeRef)> = vec![(0, root.clone())];
    let mut scanned: HashSet<(*const RefCell<TreeNode>, *const RefCell<TreeNode>)> = HashSet::new();
    while let Some((level, node)) = to_scan.pop() {
        let children: Vec<NodeRef> = node
            .borrow()
            .connections
            .iter()
            .map(|c| c.1.clone())
            .collect();
        for child in children {
            let key = (Rc::as_ptr(&node), Rc::as_ptr(&child));
            if scanned.contains(&key) {
                continue;
            }
            scanned.insert(key);
            while levels.len() < level + 2 {
                levels.push(0);
            }
            to_scan.push((level + 1, child));
            levels[level + 1] += 1;
        }
    }
    levels
        .iter()
        .skip(1)
        .map(|l| l.to_string())
        .collect::<Vec<_>>()
        .join("-")
}

pub fn total_intensity(root: &NodeRef) -> f64 {
    let code = |level: usize, a: u8, b: u8| -> i64 {
        level as i64 * i32::MAX as i64 + a as i64 * i16::MAX as i64 + b as i64
    };
    let mut total = 0.0;
    let mut to_scan: Vec<(usize, NodeRef)> = vec![(0, root.clone())];
    let mut scanned = HashSet::new();
    while let Some((level, node)) = to_scan.pop() {
        let n = node.borrow();
        for (intensity, child) in &n.connections {
            let c = code(level, n.variant, variant(child));
            if scanned.contains(&c) {
                continue;
            }
            scanned.insert(c);
            to_scan.push((level + 1, child.clone()));
            total += *intensity;
        }
    }
    total
}

/// `AmbiguityNode`
pub struct AmbiguityNode {
    pub position: usize,
    pub support: IndexMap<(u8, u8), f64>,
    pub support_trees: IndexMap<u8, (NodeRef, NodeRef)>,
    pub supporting_reads: IndexSet<String>,
}

impl AmbiguityNode {
    pub fn new(position: usize) -> AmbiguityNode {
        AmbiguityNode {
            position,
            support: IndexMap::new(),
            support_trees: IndexMap::new(),
            supporting_reads: IndexSet::new(),
        }
    }

    pub fn update_forward(&mut self, here: u8, intensity: f64, identifier: &str, path: &[u8]) {
        if let Some((_, fore)) = self.support_trees.get(&here) {
            add_path(fore, path, intensity, true);
        } else {
            let (back, fore) = (new_node(here), new_node(here));
            add_path(&fore, path, intensity, true);
            self.support_trees.insert(here, (back, fore));
        }
        self.supporting_reads.insert(identifier.to_string());
        *self.support.entry((here, path[0])).or_insert(0.0) += intensity;
    }

    pub fn update_backward(&mut self, here: u8, intensity: f64, identifier: &str, path: &[u8]) {
        if let Some((back, _)) = self.support_trees.get(&here) {
            add_path(back, path, intensity, true);
        } else {
            let (back, fore) = (new_node(here), new_node(here));
            add_path(&back, path, intensity, true);
            self.support_trees.insert(here, (back, fore));
        }
        self.supporting_reads.insert(identifier.to_string());
    }
}

/// `Template.SequenceAmbiguityAnalysis` (`threshold` = `Template.AmbiguityThreshold`,
/// `area_range` = NameFilter peaks area range for the read intensities).
pub fn sequence_ambiguity_analysis(
    t: &Template,
    threshold: f64,
    area_range: (f64, f64),
) -> Vec<AmbiguityNode> {
    let consensus = t.combined_sequence();
    let mut ambiguous: Vec<AmbiguityNode> = Vec::new();
    for (index, position) in consensus.iter().enumerate() {
        if position.amino_acids.is_empty() {
            continue;
        }
        let values: Vec<f64> = position.amino_acids.values().cloned().collect();
        let max = values.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let sum: f64 = values.iter().sum();
        if max < threshold * sum {
            ambiguous.push(AmbiguityNode::new(index));
        }
    }
    if ambiguous.is_empty() {
        return ambiguous;
    }
    for i in 0..ambiguous.len() - 1 {
        for peptide in &t.matches {
            let Some(this_aa) = peptide.get_at_template_index(ambiguous[i].position) else {
                continue;
            };
            let mut path = Vec::new();
            for offset in 1..ambiguous.len() - i {
                if let Some(next) = peptide.get_at_template_index(ambiguous[i + offset].position) {
                    path.push(next);
                }
            }
            if !path.is_empty() {
                let intensity = peptide.read_b.intensity(area_range);
                let mut reverse_path = path.clone();
                reverse_path.reverse();
                reverse_path.push(this_aa);
                for j in 0..reverse_path.len() - 1 {
                    let target = i + reverse_path.len() - 1 - j;
                    ambiguous[target].update_backward(
                        reverse_path[j],
                        intensity,
                        &peptide.read_b.identifier,
                        &reverse_path[j + 1..],
                    );
                }
                ambiguous[i].update_forward(this_aa, intensity, &peptide.read_b.identifier, &path);
            }
        }
    }
    for position in &ambiguous {
        for (back, fore) in position.support_trees.values() {
            simplify(back);
            simplify(fore);
        }
    }
    ambiguous
}
