//! mtDNA variants from the pileup: substitutions, insertions and deletions with their level
//! (fraction of reads), written in PhyloTree notation (`16189C`, `523d`, `315.1C`). Insertions and
//! deletions are shifted to the 3' end of their repeat, the convention of PhyloTree, so that the
//! same event gets the same name whatever place the aligner chose.

use crate::pileup::{Event, Pileup, BASES, DEL};

#[derive(Clone, Copy, Debug)]
pub struct CallParams {
    /// positions with fewer usable reads count as not covered
    pub min_depth: u32,
    /// level from which an allele enters the haplogroup profile (major allele)
    pub profile_level: f64,
    /// smallest level reported as heteroplasmy
    pub het_level: f64,
    /// reads of the minor allele needed on each strand for a heteroplasmy
    pub het_min_strand: u32,
}

impl Default for CallParams {
    fn default() -> Self {
        CallParams { min_depth: 10, profile_level: 0.5, het_level: 0.03, het_min_strand: 3 }
    }
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct Variant {
    /// 1-based position (for insertions: the base after which the insertion lies)
    pub pos: usize,
    pub kind: &'static str,
    pub reference: String,
    pub alt: String,
    /// PhyloTree notation; a deletion of several bases has one entry per base
    pub notation: Vec<String>,
    pub level: f64,
    pub depth: u32,
    pub forward: u32,
    pub reverse: u32,
    /// in the haplogroup profile (major allele)
    pub in_profile: bool,
    /// level between het_level and 1 - het_level with support on both strands
    pub heteroplasmy: bool,
}

/// shift a deletion of `len` bases at 0-based `pos` to the 3' end of its repeat
pub fn right_align_del(refseq: &[u8], mut pos: usize, len: usize) -> usize {
    while pos + len < refseq.len() && refseq[pos + len] == refseq[pos] {
        pos += 1;
    }
    pos
}

/// shift an insertion of `seq` after 0-based `pos` to the 3' end of its repeat
pub fn right_align_ins(refseq: &[u8], mut pos: usize, seq: &[u8]) -> (usize, Vec<u8>) {
    let mut s = seq.to_vec();
    while pos + 1 < refseq.len() && !s.is_empty() && refseq[pos + 1] == s[0] {
        s.rotate_left(1);
        pos += 1;
    }
    (pos, s)
}

/// the rCRS has an `N` at 3107 as a placeholder; nothing is called there
pub fn skip_pos(refseq: &[u8], p: usize) -> bool {
    !matches!(refseq[p], b'A' | b'C' | b'G' | b'T')
}

pub fn call(pile: &Pileup, refseq: &[u8], par: &CallParams) -> (Vec<Variant>, Vec<usize>) {
    let mut out = Vec::new();
    let mut not_covered = Vec::new();
    for p in pile.start..pile.start + pile.counts.len() {
        if skip_pos(refseq, p) {
            continue;
        }
        let d = pile.depth(p);
        if d < par.min_depth {
            not_covered.push(p + 1);
            continue;
        }
        for (bi, &b) in BASES.iter().enumerate() {
            if b == refseq[p] {
                continue;
            }
            let [f, r] = pile.allele(p, bi);
            let n = f + r;
            if n == 0 {
                continue;
            }
            let level = n as f64 / d as f64;
            if let Some(v) = make(p + 1, "snv", refseq[p] as char, &(b as char).to_string(), vec![format!("{}{}", p + 1, b as char)], level, d, f, r, par) {
                out.push(v);
            }
        }
    }
    // indels: normalise, then merge events that become the same
    let mut merged: std::collections::BTreeMap<Event, [u32; 2]> = std::collections::BTreeMap::new();
    for (e, c) in &pile.events {
        let ne = match e {
            Event::Del { pos, len } => Event::Del { pos: right_align_del(refseq, *pos, *len), len: *len },
            Event::Ins { pos, seq } => {
                let (p, s) = right_align_ins(refseq, *pos, seq);
                Event::Ins { pos: p, seq: s }
            }
        };
        let m = merged.entry(ne).or_insert([0, 0]);
        m[0] += c[0];
        m[1] += c[1];
    }
    for (e, [f, r]) in merged {
        match e {
            Event::Del { pos, len } => {
                let d = pile.depth(pos).max(1);
                if d < par.min_depth || (pos..pos + len).any(|x| skip_pos(refseq, x)) {
                    continue;
                }
                let level = (f + r) as f64 / d as f64;
                let notation = (pos..pos + len).map(|x| format!("{}d", x + 1)).collect();
                let refs = String::from_utf8_lossy(&refseq[pos..pos + len]).to_string();
                if let Some(v) = make(pos + 1, "del", ' ', "-", notation, level, d, f, r, par) {
                    out.push(Variant { reference: refs, ..v });
                }
            }
            Event::Ins { pos, seq } => {
                // reads that span the junction: those covering both neighbouring bases
                let d = pile.depth(pos).min(pile.depth((pos + 1).min(pile.start + pile.counts.len() - 1))).max(1);
                if d < par.min_depth {
                    continue;
                }
                let level = (f + r) as f64 / d as f64;
                let s = String::from_utf8_lossy(&seq).to_string();
                if let Some(v) = make(pos + 1, "ins", '-', &s, vec![format!("{}.1{}", pos + 1, s)], level, d, f, r, par) {
                    out.push(Variant { reference: "-".into(), ..v });
                }
            }
        }
    }
    let _ = DEL;
    out.sort_by(|a, b| a.pos.cmp(&b.pos).then(a.kind.cmp(b.kind)).then(a.alt.cmp(&b.alt)));
    (out, not_covered)
}

#[allow(clippy::too_many_arguments)]
fn make(pos: usize, kind: &'static str, refb: char, alt: &str, notation: Vec<String>, level: f64, depth: u32, f: u32, r: u32, par: &CallParams) -> Option<Variant> {
    let in_profile = level >= par.profile_level && f + r >= 2;
    let het = level >= par.het_level && level <= 1.0 - par.het_level && f >= par.het_min_strand && r >= par.het_min_strand;
    if !in_profile && !het {
        return None;
    }
    Some(Variant { pos, kind, reference: refb.to_string(), alt: alt.to_string(), notation, level, depth, forward: f, reverse: r, in_profile, heteroplasmy: het })
}

/// the alignment rules of the tree (rules.csv: error,expected): fix known alternative notations
pub fn apply_rules(profile: &mut std::collections::HashSet<String>, rules: &[(Vec<String>, Vec<String>)]) -> Vec<String> {
    let mut applied = Vec::new();
    for (err, exp) in rules {
        if !err.is_empty() && err.iter().all(|p| profile.contains(p)) {
            for p in err {
                profile.remove(p);
            }
            for p in exp {
                profile.insert(p.clone());
            }
            applied.push(format!("{} -> {}", err.join(" "), exp.join(" ")));
        }
    }
    applied
}

pub fn load_rules(path: &std::path::Path) -> Vec<(Vec<String>, Vec<String>)> {
    let Ok(s) = std::fs::read_to_string(path) else { return Vec::new() };
    s.lines()
        .skip(1)
        .filter_map(|l| {
            let (a, b) = l.split_once(',')?;
            let w = |x: &str| x.split_whitespace().map(|t| t.to_string()).collect::<Vec<_>>();
            Some((w(a), w(b)))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indels_move_to_the_3prime_end() {
        // rCRS 303-315: CCCCCCCTCCCCC; an extra C anywhere in the first run is 309.1C
        let r = b"AAACCCCCCCTCCCCCGG";
        let base = 302 - 3; // index 3 is rCRS 303 (1-based), i.e. 0-based 302
        let (p, s) = right_align_ins(r, 3, b"C");
        assert_eq!((p + base + 1, s), (309, b"C".to_vec()));
        // a deleted C of the second run is named at its last base (315d)
        assert_eq!(right_align_del(r, 11, 1) + base + 1, 315);
        // an AC repeat: deleting AC at 515 becomes 523d 524d
        let r2 = b"GACACACACACGT";
        assert_eq!(right_align_del(r2, 1, 2), 9);
    }

    #[test]
    fn rules_replace_alternative_notation() {
        let mut p: std::collections::HashSet<String> = ["309.1CT", "310C", "73G"].iter().map(|s| s.to_string()).collect();
        let rules = vec![(vec!["309.1CT".to_string(), "310C".to_string()], vec!["309.1C".to_string(), "315.1C".to_string()])];
        assert_eq!(apply_rules(&mut p, &rules).len(), 1);
        assert!(p.contains("315.1C") && p.contains("309.1C") && !p.contains("310C"));
    }
}
