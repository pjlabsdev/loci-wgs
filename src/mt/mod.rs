//! mtDNA: variants with heteroplasmy level and haplogroup (replaces Haplogrep 3 with its caller).

pub mod call;
pub mod classify;
pub mod tree;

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
    let seen = input::for_each_read(o.input, o.reference, &contig, o.threads, |r| pile.add(&r, &o.filters)).map_err(|e| input::fail_code(o.input, o.reference, e))?;
    let rc = &pile.reads;
    step.end(json!({"records": seen, "reads_in": rc.seen, "used": rc.used, "dropped_secondary_or_supplementary": rc.secondary_or_supplementary, "dropped_duplicate": rc.duplicate, "dropped_qc_fail": rc.qc_fail, "dropped_low_mapq": rc.low_mapq}));
    if rc.used < 100 {
        return Err(("LO-E031", format!("only {} usable reads on {contig}", rc.used)));
    }
    let step = runlog::begin("mt_call");
    let (variants, not_covered) = call::call(&pile, &refseq, &o.call);
    let mut prof: HashSet<String> = variants.iter().filter(|v| v.in_profile).flat_map(|v| v.notation.iter().cloned()).collect();
    let rules = call::load_rules(&std::path::Path::new(o.tree_dir).join("rules.csv"));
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
        not_covered: not_covered.len(),
        variants,
        profile,
        rules_applied,
        haplogroup: hap,
    })
}
