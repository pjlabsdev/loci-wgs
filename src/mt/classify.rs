//! Haplogroup from a profile of polymorphisms: Kulczynski measure with phylogenetic weights, the
//! principle of Haplogrep 2 and 3 (Weissensteiner et al. 2016). For every node the weights of the
//! expected polymorphisms on the path from the root are summed; found = expected and present in the
//! sample. score = (found / sample + found / expected) / 2. Polymorphisms unknown to the tree weigh
//! nothing. Back mutations (`X!`) take the polymorphism off the path again. Ties keep the node that
//! comes first in the tree file (depth first), as Haplogrep does.

use super::tree::Tree;
use std::collections::HashSet;

#[derive(Clone, Debug, serde::Serialize)]
pub struct Hit {
    pub haplogroup: String,
    pub score: f64,
    pub found_weight: f64,
    pub expected_weight: f64,
    pub sample_weight: f64,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct Classification {
    pub tree: String,
    pub best: Hit,
    pub runners_up: Vec<Hit>,
    /// polymorphisms of the best haplogroup that the sample does not show
    pub missing: Vec<String>,
    /// polymorphisms of the sample that the best haplogroup does not expect (private or unknown)
    pub extra: Vec<String>,
    /// the nodes from the root to the best haplogroup with their polymorphisms and whether the
    /// sample shows them
    pub path: Vec<PathNode>,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct PathNode {
    pub haplogroup: String,
    pub polys: Vec<PathPoly>,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct PathPoly {
    pub poly: String,
    pub weight: f64,
    /// in the sample (for a back mutation `X!`: X is absent)
    pub found: bool,
    /// a hotspot or a position not covered: left out of the score
    pub not_scored: bool,
}

pub fn position(poly: &str) -> Option<usize> {
    let d: String = poly.chars().take_while(|c| c.is_ascii_digit()).collect();
    d.parse().ok()
}

pub struct Profile {
    pub polys: HashSet<String>,
    /// positions (1-based) the sample does not cover; polymorphisms there count as out of range
    pub not_covered: HashSet<usize>,
}

impl Profile {
    fn in_range(&self, p: &str) -> bool {
        position(p).is_some_and(|x| !self.not_covered.contains(&x))
    }
}

pub fn classify(tree: &Tree, prof: &Profile, keep: usize) -> Classification {
    let usable = |p: &str| !tree.hotspots.contains(p) && prof.in_range(p);
    // summed in a fixed order: the set's own order changes from run to run, and with it the
    // last digits of the sum (1000G HG01049: 661.7000000000002 vs 661.6999999999999)
    let mut used: Vec<&String> = prof.polys.iter().filter(|p| usable(p)).collect();
    used.sort();
    let sample_w: f64 = used.iter().map(|p| tree.weight(p)).sum();
    let mut hits: Vec<(usize, Hit)> = Vec::new();
    // depth-first over the tree, carrying the sums of the parent (root excluded, as in Haplogrep)
    let root = 0usize;
    let mut stack: Vec<(usize, f64, f64)> = tree.nodes[root].children.iter().rev().map(|&c| (c, 0.0, 0.0)).collect();
    let mut order = 0usize;
    while let Some((n, mut exp, mut found)) = stack.pop() {
        for p in &tree.nodes[n].polys {
            if let Some(b) = p.strip_suffix('!') {
                if tree.hotspots.contains(b) || !prof.in_range(b) {
                    continue;
                }
                exp -= tree.weight(p);
                if prof.polys.contains(b) {
                    found -= tree.weight(b);
                }
            } else {
                if !usable(p) {
                    continue;
                }
                exp += tree.weight(p);
                if prof.polys.contains(p.as_str()) {
                    found += tree.weight(p);
                }
            }
        }
        let a = if sample_w > 0.0 { found / sample_w } else { 0.0 };
        let b = if exp != 0.0 { found / exp } else { 1.0 };
        let score = if a > 0.0 && b > 0.0 {
            0.5 * a + 0.5 * b
        } else if a > 0.0 {
            0.5 * a
        } else if b > 0.0 {
            0.5 * b
        } else {
            0.0
        };
        hits.push((order, Hit { haplogroup: tree.nodes[n].name.clone(), score, found_weight: found, expected_weight: exp, sample_weight: sample_w }));
        order += 1;
        for &c in tree.nodes[n].children.iter().rev() {
            stack.push((c, exp, found));
        }
    }
    // the same order as Haplogrep: descending score, ties in tree order
    hits.sort_by(|x, y| y.1.score.partial_cmp(&x.1.score).unwrap_or(std::cmp::Ordering::Equal).then(x.0.cmp(&y.0)));
    let best = hits.first().map(|h| h.1.clone()).unwrap_or(Hit { haplogroup: tree.nodes[root].name.clone(), score: 0.0, found_weight: 0.0, expected_weight: 0.0, sample_weight: sample_w });
    let bi = tree.find(&best.haplogroup).unwrap_or(root);
    let exp: Vec<String> = tree.expected(bi).into_iter().filter(|p| usable(p)).collect();
    let mut missing: Vec<String> = exp.iter().filter(|p| !prof.polys.contains(*p)).cloned().collect();
    let mut extra: Vec<String> = prof.polys.iter().filter(|p| !tree.hotspots.contains(*p) && !exp.contains(p)).cloned().collect();
    let key = |p: &String| (position(p).unwrap_or(0), p.clone());
    missing.sort_by_key(key);
    extra.sort_by_key(key);
    let path = tree
        .path(bi)
        .into_iter()
        .skip(1)
        .map(|n| PathNode {
            haplogroup: tree.nodes[n].name.clone(),
            polys: tree.nodes[n]
                .polys
                .iter()
                .map(|p| {
                    let b = p.trim_end_matches('!');
                    let back = b.len() != p.len();
                    PathPoly { poly: p.clone(), weight: tree.weight(p), found: prof.polys.contains(b) != back, not_scored: !usable(b) }
                })
                .collect(),
        })
        .collect();
    Classification { tree: tree.id.clone(), best, runners_up: hits.iter().skip(1).take(keep).map(|h| h.1.clone()).collect(), missing, extra, path }
}
