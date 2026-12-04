//! mtDNA: variants with heteroplasmy level and haplogroup (replaces Haplogrep 3 with its caller).

pub mod call;
pub mod classify;
pub mod tree;
pub mod window;

use crate::input;
use crate::pileup::{Filters, Pileup};
use crate::errors::Fail;
use crate::runlog;
use serde_json::json;
use std::collections::HashSet;

pub const RCRS_LEN: usize = 16569;

#[derive(serde::Serialize)]
pub struct MtResult {
    pub schema: &'static str,
    pub tool: String,
    pub contig: String,
    pub reads: crate::pileup::ReadCounts,
    pub mean_depth: f64,
    /// mean depth of each 100 bases (the last block has 69)
    pub depth_per_100bp: Vec<u32>,
    pub not_covered: usize,
    pub variants: Vec<call::Variant>,
    pub profile: Vec<String>,
    pub rules_applied: Vec<String>,
    pub haplogroup: classify::Classification,
}

pub struct Options<'a> {
    pub input: &'a str,
    pub reference: Option<&'a str>,
    pub tree_dir: &'a str,
    pub filters: Filters,
    pub call: call::CallParams,
    pub threads: usize,
}

/// find the mtDNA contig: chrM / MT / chrMT with the length of the rCRS
pub fn find_contig(h: &input::Header) -> Result<String, Fail> {
    for c in &h.contigs {
        let n = c.name.to_ascii_lowercase();
        if matches!(n.as_str(), "chrm" | "mt" | "chrmt" | "m") {
            if c.len == RCRS_LEN {
                return Ok(c.name.clone());
            }
            return Err(("LO-E019", format!("{} has length {} (rCRS: {RCRS_LEN}); a reference with another mtDNA (e.g. hg19 Yoruba chrM) is not supported", c.name, c.len)));
        }
    }
    Err(("LO-E019", "no mtDNA contig (chrM, MT) in the header".into()))
}

pub fn rcrs(tree_dir: &str) -> std::io::Result<Vec<u8>> {
    let s = std::fs::read_to_string(std::path::Path::new(tree_dir).join("rcrs.fasta"))?;
    Ok(s.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.trim().bytes()).map(|b| b.to_ascii_uppercase()).collect())
}

pub fn run(o: &Options) -> Result<MtResult, Fail> {
    let h = input::header(o.input, o.reference).map_err(|e| input::fail_code(o.input, o.reference, e))?;
    let contig = find_contig(&h)?;
    let tree = tree::Tree::load(o.tree_dir).map_err(|e| ("LO-E030", format!("tree {}: {e}", o.tree_dir)))?;
    let refseq = rcrs(o.tree_dir).map_err(|e| ("LO-E030", format!("tree {}: rcrs.fasta: {e}", o.tree_dir)))?;
    if refseq.len() != RCRS_LEN {
        return Err(("LO-E030", format!("rcrs.fasta has {} bases, expected {RCRS_LEN}", refseq.len())));
    }
    runlog::note("mt", &format!("tree {} ({} haplogroups), contig {contig}", tree.id, tree.nodes.len()));
    let step = runlog::begin("mt_reads");
    let mut pile = Pileup::new(0, RCRS_LEN);
    let use_windows = windows_on();
    let mut win = window::Windows::new();
    let seen = input::for_each_read(o.input, o.reference, &contig, o.threads, |r| {
        pile.add(&r, &o.filters);
        if use_windows {
            win.add(&r, &o.filters);
        }
    })
    .map_err(|e| input::fail_code(o.input, o.reference, e))?;
    let rc = &pile.reads;
    step.end(json!({"records": seen, "reads_in": rc.seen, "used": rc.used, "dropped_secondary_or_supplementary": rc.secondary_or_supplementary, "dropped_duplicate": rc.duplicate, "dropped_qc_fail": rc.qc_fail, "dropped_low_mapq": rc.low_mapq}));
    if rc.used < 100 {
        return Err(("LO-E031", format!("only {} usable reads on {contig}", rc.used)));
    }
    let step = runlog::begin("mt_call");
    let (mut variants, not_covered) = call::call(&pile, &refseq, &o.call);
    let rules = call::load_rules(&std::path::Path::new(o.tree_dir).join("rules.csv"));
    if use_windows {
        // first pass with the pileup calls: the haplogroup it gives tells which of several
        // equivalent names (16188T 16189C = 16187d 16193.1C) the tree expects in the regions.
        // Leaving the regions out instead lost 8281-8289d and with it haplogroup B (B5a2 -> R30)
        let mut p0: HashSet<String> = variants.iter().filter(|v| v.in_profile).flat_map(|v| v.notation.iter().cloned()).collect();
        call::apply_rules(&mut p0, &rules);
        let h0 = classify::classify(&tree, &classify::Profile { polys: p0, not_covered: not_covered.iter().copied().collect() }, 0);
        // the names on its path and below it (a region name can define a subgroup: 961C)
        let exp: HashSet<String> = tree.find(&h0.best.haplogroup).map(|i| tree.expected_or_below(i)).unwrap_or_default();
        runlog::decision("mt_call", "windows", &h0.best.haplogroup, "haplogroup from the pileup calls, used to name the regions", json!({"score": h0.best.score}));
        variants = apply_windows(variants, &win, &refseq, &o.call, &tree, &exp);
    }
    let mut prof: HashSet<String> = variants.iter().filter(|v| v.in_profile).flat_map(|v| v.notation.iter().cloned()).collect();
    let rules_applied = call::apply_rules(&mut prof, &rules);
    let p = classify::Profile { polys: prof.clone(), not_covered: not_covered.iter().copied().collect() };
    for v in &variants {
        for n in &v.notation {
            runlog::trace(n, "variant", json!({"level": v.level, "depth": v.depth, "forward": v.forward, "reverse": v.reverse, "in_profile": v.in_profile, "heteroplasmy": v.heteroplasmy}));
        }
    }
    for r in &rules_applied {
        runlog::decision("mt_call", "notation", r, "alignment rule of the tree (rules.csv)", json!({}));
    }
    step.end(json!({"variants": variants.len(), "in_profile": p.polys.len(), "heteroplasmies": variants.iter().filter(|v| v.heteroplasmy).count(), "positions_not_covered": not_covered.len()}));
    let step = runlog::begin("mt_classify");
    let hap = classify::classify(&tree, &p, 5);
    let second = hap.runners_up.first();
    runlog::decision(
        "mt_classify",
        "haplogroup",
        &hap.best.haplogroup,
        "highest Kulczynski score; ties keep the node that comes first in the tree",
        json!({"score": hap.best.score, "found_weight": hap.best.found_weight, "expected_weight": hap.best.expected_weight, "sample_weight": hap.best.sample_weight, "second": second.map(|h| &h.haplogroup), "second_score": second.map(|h| h.score), "missing": hap.missing, "extra": hap.extra}),
    );
    step.end(json!({"haplogroups_scored": tree.nodes.len() - 1}));
    let mut profile: Vec<String> = prof.into_iter().collect();
    profile.sort_by_key(|p| (classify::position(p).unwrap_or(0), p.clone()));
    let mean_depth = (0..RCRS_LEN).map(|i| pile.depth(i) as f64).sum::<f64>() / RCRS_LEN as f64;
    Ok(MtResult {
        schema: "genome.loci-wgs.mt.v1",
        tool: format!("loci-wgs {}", env!("CARGO_PKG_VERSION")),
        contig,
        reads: pile.reads.clone(),
        mean_depth,
        depth_per_100bp: (0..RCRS_LEN).step_by(100).map(|a| {
            let b = (a + 100).min(RCRS_LEN);
            ((a..b).map(|i| pile.depth(i) as f64).sum::<f64>() / (b - a) as f64).round() as u32
        }).collect(),
        not_covered: not_covered.len(),
        variants,
        profile,
        rules_applied,
        haplogroup: hap,
    })
}

/// read sequences named per window (by frequency); the rest are below het_level in practice
const MAX_WINDOW_SEQS: usize = 12;

/// LOCI_MT_WINDOWS=0 switches the sequence view of the hard regions off (calls as before it)
pub fn windows_on() -> bool {
    std::env::var("LOCI_MT_WINDOWS").map(|v| v != "0").unwrap_or(true)
}

/// replace the pileup calls inside the hard regions by the names of the most frequent read sequence
fn apply_windows(variants: Vec<call::Variant>, win: &window::Windows, refseq: &[u8], par: &call::CallParams, tree: &tree::Tree, expected: &HashSet<String>) -> Vec<call::Variant> {
    let mut out: Vec<call::Variant> = Vec::new();
    let mut replaced: Vec<(usize, usize)> = Vec::new();
    for w in &win.w {
        let total = w.total();
        if total < par.min_depth {
            runlog::decision("mt_call", &format!("window {}-{}", w.start, w.end), "pileup calls kept", "too few reads span the whole region", json!({"spanning_reads": total}));
            continue;
        }
        let mut seqs: Vec<(&Vec<u8>, &[u32; 2])> = w.seqs.iter().collect();
        seqs.sort_by(|a, b| (b.1[0] + b.1[1]).cmp(&(a.1[0] + a.1[1])).then(a.0.cmp(b.0)));
        let (best, c) = seqs[0];
        let n = c[0] + c[1];
        let level = n as f64 / total as f64;
        let rwin = &refseq[w.start - 1..w.end];
        // the names the tree uses here (and its hotspots), as edits of the reference
        let mut known: Vec<(window::Diff, String, f64)> = Vec::new();
        let mut seen = HashSet::new();
        for p in tree.nodes.iter().flat_map(|n| n.polys.iter()).chain(tree.hotspots.iter()) {
            let q = p.trim_end_matches('!');
            if let Some(d) = window::parse(q) {
                let at = match &d {
                    window::Diff::Sub(x, _) | window::Diff::Del(x) | window::Diff::Ins(x, _) => *x + 1,
                };
                if at >= w.start && at <= w.end && seen.insert(q.to_string()) {
                    known.push((d, q.to_string(), tree.weight(q)));
                }
            }
        }
        // a C run grows in steps: the tree names 965.1C or 965.1CC, a sample can carry 965.1CCC.
        // Each insertion of one repeated base also stands for its other lengths (up to 6)
        let runs: Vec<(usize, u8, f64)> = known.iter().filter_map(|(d, _, wt)| match d {
            window::Diff::Ins(x, s) if !s.is_empty() && s.iter().all(|&b| b == s[0]) => Some((*x, s[0], *wt)),
            _ => None,
        }).collect();
        for (x, b, wt) in runs {
            for len in 1..=6 {
                let name = format!("{}.1{}", x + 1, (b as char).to_string().repeat(len));
                if seen.insert(name.clone()) {
                    known.push((window::Diff::Ins(x, vec![b; len]), name, wt));
                }
            }
        }
        known.sort_by(|a, b| a.1.cmp(&b.1));
        // every read sequence of some weight is named; a name's level is the share of the reads
        // whose sequence carries it. 16189C makes the C run unstable in length: the reads split
        // over several lengths (none above 50 %), but all carry 16189C (1000G: 18 of 252 lost it
        // when only the most frequent sequence counted)
        let mut per_name: std::collections::BTreeMap<String, (window::Diff, [u32; 2])> = std::collections::BTreeMap::new();
        let mut named: Vec<(String, f64, String, usize)> = Vec::new();
        for (sq, sc) in seqs.iter().take(MAX_WINDOW_SEQS) {
            let frac = (sc[0] + sc[1]) as f64 / total as f64;
            if frac < par.het_level {
                break;
            }
            let sets = window::known_name_sets(rwin, w.start - 1, sq, &known, 4);
            let pick = sets.iter().max_by(|a, b| {
                let key = |s: &Vec<String>| {
                    let hit: f64 = s.iter().filter(|p| expected.contains(*p)).map(|p| tree.weight(p)).sum();
                    let all: f64 = s.iter().map(|p| tree.weight(p)).sum();
                    (hit, std::cmp::Reverse(s.len()), all)
                };
                let (ka, kb) = (key(a), key(b));
                ka.0.total_cmp(&kb.0).then(ka.1.cmp(&kb.1)).then(ka.2.total_cmp(&kb.2)).then(b.cmp(a))
            });
            let (diffs, names) = match pick {
                Some(names) => (names.iter().filter_map(|p| window::parse(p)).collect::<Vec<_>>(), names.clone()),
                None => {
                    let d = window::align(rwin, sq, w.start - 1);
                    let n = window::notation(&d);
                    (d, n)
                }
            };
            named.push((String::from_utf8_lossy(sq).to_string(), frac, if names.is_empty() { "reference".to_string() } else { names.join(" ") }, sets.len()));
            for (d, name) in diffs.into_iter().zip(names) {
                let e = per_name.entry(name).or_insert((d, [0, 0]));
                e.1[0] += sc[0];
                e.1[1] += sc[1];
            }
        }
        let top: Vec<&str> = per_name.iter().filter(|(_, (_, c))| (c[0] + c[1]) as f64 / total as f64 >= par.profile_level).map(|(n, _)| n.as_str()).collect();
        runlog::decision(
            "mt_call",
            &format!("window {}-{}", w.start, w.end),
            &if top.is_empty() { "reference".to_string() } else { top.join(" ") },
            "names of the read sequences that span the region (tree names, among equivalent sets the one the haplogroup without the regions expects); level = share of reads whose sequence carries the name",
            json!({"spanning_reads": total, "most_frequent_level": level, "most_frequent": String::from_utf8_lossy(best), "sequences": named, "distinct_sequences": w.seqs.len()}),
        );
        replaced.push((w.start, w.end));
        for (name, (d, [f, r])) in per_name {
            let lv = (f + r) as f64 / total as f64;
            let in_profile = lv >= par.profile_level;
            let het = lv >= par.het_level && lv <= 1.0 - par.het_level && f >= par.het_min_strand && r >= par.het_min_strand;
            if !in_profile && !het {
                continue;
            }
            let (pos, kind, rf, al) = match &d {
                window::Diff::Sub(p, b) => (p + 1, "snv", (refseq[*p] as char).to_string(), (*b as char).to_string()),
                window::Diff::Del(p) => (p + 1, "del", (refseq[*p] as char).to_string(), "-".to_string()),
                window::Diff::Ins(p, s) => (p + 1, "ins", "-".to_string(), String::from_utf8_lossy(s).to_string()),
            };
            out.push(call::Variant { pos, kind, reference: rf, alt: al, notation: vec![name], level: lv, depth: total, forward: f, reverse: r, in_profile, heteroplasmy: het });
        }
    }
    let inside = |v: &call::Variant| replaced.iter().any(|&(s, e)| v.pos >= s && v.pos <= e);
    out.extend(variants.into_iter().filter(|v| !inside(v)));
    out.sort_by(|a, b| a.pos.cmp(&b.pos).then(a.kind.cmp(b.kind)).then(a.alt.cmp(&b.alt)));
    out
}
