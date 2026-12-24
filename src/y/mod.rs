//! Y haplogroup (replaces Yleaf): the state of every known Y-SNP (ancestral or derived) from the
//! reads, then the place in the tree that explains the derived markers best.
//!
//! Scoring (own design, same measure as the mtDNA part): for a node n with path P from the root,
//! support = derived markers on P, against = ancestral markers on P, all = derived markers anywhere.
//! score = (support / (support + against) + support / all) / 2. The best node is the one with the
//! highest score; ties go to the deeper node. Markers of a node are its equivalent SNPs; a site
//! listed under several names counts once.

use crate::errors::Fail;
use crate::input;
use crate::runlog;
use serde_json::json;
use crate::pileup::{base_index, Filters};
use crate::sites::SitePileup;
use std::collections::HashMap;

pub struct Marker {
    pub name: String,
    pub node: usize,
    /// 0-based on GRCh38 chrY
    pub pos: u32,
    pub anc: u8,
    pub der: u8,
}

pub struct YTree {
    pub names: Vec<String>,
    pub parent: Vec<Option<usize>>,
    pub depth: Vec<u32>,
    pub markers: Vec<Marker>,
}

fn parse_json_tree(s: &str) -> Result<Vec<(String, Vec<String>)>, String> {
    let v: serde_json::Value = serde_json::from_str(s).map_err(|e| e.to_string())?;
    let o = v.as_object().ok_or("tree.json: not an object")?;
    Ok(o.iter().map(|(k, c)| (k.clone(), c.as_array().map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect()).unwrap_or_default())).collect())
}

impl YTree {
    /// tree.json (parent -> children) and the marker table (chry, name, haplogroup, pos, mut, anc, der)
    pub fn load(tree_json: &str, positions: &str) -> Result<YTree, String> {
        let t = parse_json_tree(&std::fs::read_to_string(tree_json).map_err(|e| format!("{tree_json}: {e}"))?)?;
        let mut idx: HashMap<String, usize> = HashMap::new();
        let mut names = Vec::new();
        let mut parent: Vec<Option<usize>> = Vec::new();
        let mut get = |n: &str, names: &mut Vec<String>, parent: &mut Vec<Option<usize>>| -> usize {
            if let Some(&i) = idx.get(n) {
                return i;
            }
            let i = names.len();
            names.push(n.to_string());
            parent.push(None);
            idx.insert(n.to_string(), i);
            i
        };
        for (p, cs) in &t {
            let pi = get(p, &mut names, &mut parent);
            for c in cs {
                let ci = get(c, &mut names, &mut parent);
                parent[ci] = Some(pi);
            }
        }
        let mut depth = vec![0u32; names.len()];
        for (i, dep) in depth.iter_mut().enumerate() {
            let mut j = i;
            while let Some(p) = parent[j] {
                *dep += 1;
                j = p;
            }
        }
        let mut markers = Vec::new();
        let mut seen = std::collections::HashSet::new();
        let text = std::fs::read_to_string(positions).map_err(|e| format!("{positions}: {e}"))?;
        for l in text.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 7 {
                continue;
            }
            let Some(&node) = idx.get(f[2]) else { continue };
            let Ok(pos) = f[3].parse::<u32>() else { continue };
            let (a, d) = (f[5].as_bytes(), f[6].as_bytes());
            if a.len() != 1 || d.len() != 1 || base_index(a[0]).is_none() || base_index(d[0]).is_none() || pos == 0 {
                continue;
            }
            if !seen.insert((node, pos, d[0])) {
                continue;
            }
            markers.push(Marker { name: f[1].to_string(), node, pos: pos - 1, anc: a[0], der: d[0] });
        }
        Ok(YTree { names, parent, depth, markers })
    }

    pub fn path(&self, mut i: usize) -> Vec<usize> {
        let mut v = vec![i];
        while let Some(p) = self.parent[i] {
            v.push(p);
            i = p;
        }
        v.reverse();
        v
    }
}

#[derive(Clone, Copy, Debug)]
pub struct YParams {
    pub min_reads: u32,
    /// fraction of reads with the derived (or ancestral) base for a clear state
    pub min_fraction: f64,
}

impl Default for YParams {
    fn default() -> Self {
        YParams { min_reads: 2, min_fraction: 0.9 }
    }
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct YHit {
    pub haplogroup: String,
    pub score: f64,
    pub derived_on_path: u32,
    pub ancestral_on_path: u32,
    pub derived_all: u32,
    pub depth: u32,
}

#[derive(serde::Serialize)]
pub struct YResult {
    pub schema: &'static str,
    pub tool: String,
    pub contig: String,
    pub reads: crate::pileup::ReadCounts,
    pub markers_total: usize,
    pub markers_covered: usize,
    pub markers_derived: usize,
    pub markers_ancestral: usize,
    pub markers_unclear: usize,
    /// derived markers of the best node and its ancestors, from the root down
    pub path_markers: Vec<(String, String, u32, u32)>,
    /// ancestral markers on the path (conflicts), node and marker
    pub path_conflicts: Vec<(String, String, u32, u32)>,
    pub best: Option<YHit>,
    pub runners_up: Vec<YHit>,
}

pub fn find_contig(h: &input::Header) -> Result<String, Fail> {
    for c in &h.contigs {
        let n = c.name.to_ascii_lowercase();
        if n == "chry" || n == "y" {
            if c.len == 57_227_415 {
                return Ok(c.name.clone());
            }
            return Err(("LO-E019", format!("{} has length {} (GRCh38 chrY: 57227415); only GRCh38 is supported", c.name, c.len)));
        }
    }
    Err(("LO-E019", "no chrY contig in the header".into()))
}

/// share of the markers with enough reads below which the sample counts as having no Y chromosome
pub const MIN_COVERED: f64 = 0.1;

/// LOCI_Y_ABSENT=0: a haplogroup from any derived marker, as before
fn y_absent() -> bool {
    std::env::var("LOCI_Y_ABSENT").map(|v| v != "0").unwrap_or(true)
}

pub fn run(input: &str, reference: Option<&str>, tree: &YTree, filters: &Filters, par: &YParams, threads: usize) -> Result<YResult, Fail> {
    let h = input::header(input, reference).map_err(|e| input::fail_code(input, reference, e))?;
    let contig = find_contig(&h)?;
    let mut sp = SitePileup::new(tree.markers.iter().map(|m| m.pos).collect());
    let step = runlog::begin("y_reads");
    let seen = input::for_each_read(input, reference, &contig, threads, |r| sp.add(&r, filters)).map_err(|e| input::fail_code(input, reference, e))?;
    let rc = &sp.reads;
    step.end(json!({"records": seen, "reads_in": rc.seen, "used": rc.used, "dropped_secondary_or_supplementary": rc.secondary_or_supplementary, "dropped_duplicate": rc.duplicate, "dropped_qc_fail": rc.qc_fail, "dropped_low_mapq": rc.low_mapq, "sites": sp.pos.len()}));
    let step = runlog::begin("y_classify");
    let n = tree.names.len();
    let mut d = vec![0u32; n];
    let mut a = vec![0u32; n];
    let (mut cov, mut nd, mut na, mut nu) = (0usize, 0usize, 0usize, 0usize);
    let mut state = vec![0i8; tree.markers.len()];
    for (k, m) in tree.markers.iter().enumerate() {
        let i = sp.index(m.pos).expect("site");
        let b = sp.bases(i);
        let der = b[base_index(m.der).unwrap()];
        let anc = b[base_index(m.anc).unwrap()];
        let tot = der + anc;
        if tot < par.min_reads {
            continue;
        }
        cov += 1;
        let f = der as f64 / tot as f64;
        if f >= par.min_fraction {
            d[m.node] += 1;
            nd += 1;
            state[k] = 1;
        } else if f <= 1.0 - par.min_fraction {
            a[m.node] += 1;
            na += 1;
            state[k] = -1;
        } else {
            nu += 1;
        }
    }
    let all: u32 = d.iter().sum();
    // cumulative sums from the root down (parents come before children in a depth order)
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| tree.depth[i]);
    let mut sd = vec![0u32; n];
    let mut sa = vec![0u32; n];
    for &i in &order {
        let (pd, pa) = tree.parent[i].map(|p| (sd[p], sa[p])).unwrap_or((0, 0));
        sd[i] = pd + d[i];
        sa[i] = pa + a[i];
    }
    let mut hits: Vec<YHit> = Vec::new();
    for i in 0..n {
        if d[i] == 0 || all == 0 {
            continue;
        }
        let s1 = sd[i] as f64 / (sd[i] + sa[i]) as f64;
        let s2 = sd[i] as f64 / all as f64;
        hits.push(YHit { haplogroup: tree.names[i].clone(), score: 0.5 * s1 + 0.5 * s2, derived_on_path: sd[i], ancestral_on_path: sa[i], derived_all: all, depth: tree.depth[i] });
    }
    hits.sort_by(|x, y| y.score.partial_cmp(&x.score).unwrap_or(std::cmp::Ordering::Equal).then(y.depth.cmp(&x.depth)).then(x.haplogroup.cmp(&y.haplogroup)));
    // without a Y chromosome a few reads of chrX and of the autosomes still land on chrY and show
    // a derived allele here and there (1000G 30x: women 1 % of the markers covered and 18-23
    // derived ones, which named a haplogroup with score 0.54-0.58; 174 men 98.8 % and more)
    let absent = y_absent() && (cov as f64) < MIN_COVERED * tree.markers.len() as f64;
    if absent {
        hits.clear();
    }
    let best = hits.first().cloned();
    match &best {
        None if absent => runlog::decision("y_classify", "haplogroup", "none", "too few markers covered: no Y chromosome, or far too few reads", json!({"markers_covered": cov, "markers": tree.markers.len(), "needed_share": MIN_COVERED})),
        Some(b) => runlog::decision("y_classify", "haplogroup", &b.haplogroup, "highest score; ties go to the deeper node", json!({"score": b.score, "derived_on_path": b.derived_on_path, "ancestral_on_path": b.ancestral_on_path, "derived_all": b.derived_all, "second": hits.get(1).map(|h| &h.haplogroup), "second_score": hits.get(1).map(|h| h.score)})),
        None => runlog::decision("y_classify", "haplogroup", "none", "no derived Y marker (sample without Y chromosome or too few reads)", json!({"markers_covered": cov})),
    }
    step.end(json!({"markers": tree.markers.len(), "covered": cov, "derived": nd, "ancestral": na, "unclear": nu}));
    let mut path_markers = Vec::new();
    let mut path_conflicts = Vec::new();
    if let Some(b) = &best {
        let bi = tree.names.iter().position(|x| *x == b.haplogroup).unwrap();
        let onpath: std::collections::HashSet<usize> = tree.path(bi).into_iter().collect();
        let mut v: Vec<(u32, usize)> = Vec::new();
        for (k, m) in tree.markers.iter().enumerate() {
            if onpath.contains(&m.node) && state[k] != 0 {
                v.push((tree.depth[m.node], k));
            }
        }
        v.sort();
        for (_, k) in v {
            let m = &tree.markers[k];
            let bb = sp.bases(sp.index(m.pos).unwrap());
            let e = (tree.names[m.node].clone(), m.name.clone(), bb[base_index(m.der).unwrap()], bb[base_index(m.anc).unwrap()]);
            if state[k] > 0 {
                path_markers.push(e);
            } else {
                path_conflicts.push(e);
            }
        }
    }
    Ok(YResult {
        schema: "genome.loci-wgs.y.v1",
        tool: format!("loci-wgs {}", env!("CARGO_PKG_VERSION")),
        contig,
        reads: sp.reads.clone(),
        markers_total: tree.markers.len(),
        markers_covered: cov,
        markers_derived: nd,
        markers_ancestral: na,
        markers_unclear: nu,
        path_markers,
        path_conflicts,
        best,
        runners_up: hits.iter().skip(1).take(5).cloned().collect(),
    })
}
