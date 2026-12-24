//! Hard regions of the mtDNA (C runs and short repeats): the same sequence can be written in
//! several ways, and aligners place the differences inconsistently (a C insertion as an insertion
//! plus a substitution, often on one strand only). Here every read that spans a whole region is
//! reduced to its sequence in the region; the most frequent sequence is then aligned to the
//! reference once, with fixed costs and every gap moved to the 3' end, which gives one name for
//! one sequence. The calls of the pileup inside these regions are replaced by these.

use crate::input::{Read, FLAG_DUP, FLAG_QCFAIL, FLAG_SECONDARY, FLAG_SUPPL};
use crate::pileup::Filters;
use noodles::sam::alignment::record::cigar::op::Kind;
use std::collections::BTreeMap;

/// 1-based inclusive windows around the C runs and repeats of the rCRS that PhyloTree names in
/// special ways (303-315 C run, 514-524 AC repeat, 568-573, 956-960, 5895-5899, 8272-8289
/// CCCCCTCTA repeat, 16184-16193). Each window has a few unique bases on both sides as anchors.
pub const WINDOWS: &[(usize, usize)] = &[(298, 320), (509, 529), (563, 578), (951, 965), (5890, 5904), (8266, 8295), (16178, 16199)];

/// bases of anchor a read needs on both sides of a window
const ANCHOR: usize = 3;

#[derive(Default, Clone, Debug)]
pub struct WindowSeqs {
    pub start: usize,
    pub end: usize,
    /// sequence of the read inside the window -> reads per strand
    pub seqs: BTreeMap<Vec<u8>, [u32; 2]>,
}

impl WindowSeqs {
    pub fn total(&self) -> u32 {
        self.seqs.values().map(|c| c[0] + c[1]).sum()
    }
}

pub struct Windows {
    pub w: Vec<WindowSeqs>,
}

impl Windows {
    pub fn new() -> Self {
        Windows { w: WINDOWS.iter().map(|&(s, e)| WindowSeqs { start: s, end: e, seqs: BTreeMap::new() }).collect() }
    }

    pub fn add(&mut self, r: &Read, f: &Filters) {
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 || r.mapq < f.min_mapq {
            return;
        }
        // reference span of the read (aligned part)
        let ref_len: usize = r.cigar.iter().filter(|(k, _)| matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip)).map(|(_, l)| l).sum();
        let (rs, re) = (r.pos, r.pos + ref_len); // 0-based, end exclusive
        let strand = usize::from(r.flags & crate::input::FLAG_REVERSE != 0);
        for w in &mut self.w {
            let (ws, we) = (w.start - 1, w.end); // 0-based [ws, we)
            if rs + ANCHOR > ws || re < we + ANCHOR {
                continue;
            }
            if let Some(s) = extract(r, ws, we, f.min_baseq) {
                w.seqs.entry(s).or_insert([0, 0])[strand] += 1;
            }
        }
    }
}

impl Default for Windows {
    fn default() -> Self {
        Self::new()
    }
}

/// the read's bases between reference positions ws and we (0-based, end exclusive); None when a
/// base there is below the quality threshold
fn extract(r: &Read, ws: usize, we: usize, min_q: u8) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    let mut rp = r.pos;
    let mut qp = 0usize;
    for &(k, len) in &r.cigar {
        match k {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for j in 0..len {
                    let p = rp + j;
                    if p >= ws && p < we {
                        if r.qual[qp + j] < min_q {
                            return None;
                        }
                        out.push(r.seq[qp + j].to_ascii_uppercase());
                    }
                }
                rp += len;
                qp += len;
            }
            Kind::Insertion => {
                // an insertion between two bases of the window (not at its edges)
                if rp > ws && rp < we {
                    if r.qual[qp..qp + len].iter().any(|&q| q < min_q) {
                        return None;
                    }
                    out.extend(r.seq[qp..qp + len].iter().map(|b| b.to_ascii_uppercase()));
                }
                qp += len;
            }
            Kind::Deletion | Kind::Skip => rp += len,
            Kind::SoftClip => {
                // clipped bases inside the window make the read useless here
                let inside = (qp == 0 && rp > ws) || (qp > 0 && rp < we);
                if inside {
                    return None;
                }
                qp += len;
            }
            Kind::HardClip | Kind::Pad => {}
        }
    }
    Some(out)
}

/// one difference of an alignment, 0-based reference coordinates
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Diff {
    Sub(usize, u8),
    Del(usize),
    /// bases inserted after the reference position
    Ins(usize, Vec<u8>),
}

// a substitution costs more than an extra gap opening plus extension, so that a sequence with one
// more C in each of two runs is written as two insertions (309.1C 315.1C), as PhyloTree does, and
// not as a substitution next to a two-base insertion (310C 310.1TC)
const MISMATCH: i32 = 8;
const GAP_OPEN: i32 = 6;
const GAP_EXT: i32 = 1;

/// global alignment of `s` to `r` (the window, starting at 0-based `off`) with affine gaps; among
/// alignments of equal cost the one with gaps furthest 3' is chosen (the traceback runs from the
/// end and prefers a gap there)
#[allow(clippy::needless_range_loop)]
pub fn align(r: &[u8], s: &[u8], off: usize) -> Vec<Diff> {
    let (n, m) = (r.len(), s.len());
    const INF: i32 = i32::MAX / 4;
    // M: r[i-1] with s[j-1]; D: r[i-1] deleted; I: s[j-1] inserted
    let mut mm = vec![vec![INF; m + 1]; n + 1];
    let mut dd = vec![vec![INF; m + 1]; n + 1];
    let mut ii = vec![vec![INF; m + 1]; n + 1];
    mm[0][0] = 0;
    for i in 1..=n {
        dd[i][0] = GAP_OPEN + (i as i32 - 1) * GAP_EXT;
    }
    for j in 1..=m {
        ii[0][j] = GAP_OPEN + (j as i32 - 1) * GAP_EXT;
    }
    for i in 1..=n {
        for j in 1..=m {
            let best_prev = mm[i - 1][j - 1].min(dd[i - 1][j - 1]).min(ii[i - 1][j - 1]);
            mm[i][j] = best_prev + if r[i - 1] == s[j - 1] { 0 } else { MISMATCH };
            dd[i][j] = (mm[i - 1][j].min(ii[i - 1][j]) + GAP_OPEN).min(dd[i - 1][j] + GAP_EXT);
            ii[i][j] = (mm[i][j - 1].min(dd[i][j - 1]) + GAP_OPEN).min(ii[i][j - 1] + GAP_EXT);
        }
    }
    // traceback from the end; on ties prefer a gap, so that gaps end up as far 3' as possible
    let (mut i, mut j) = (n, m);
    let fin = mm[n][m].min(dd[n][m]).min(ii[n][m]);
    let pick = |vi: i32, vd: i32, vm: i32, want: i32| if vi == want { 2 } else if vd == want { 1 } else if vm == want { 0 } else { 3 };
    let mut state = pick(ii[n][m], dd[n][m], mm[n][m], fin);
    let mut diffs = Vec::new();
    let mut ins: Vec<u8> = Vec::new();
    while i > 0 || j > 0 {
        match state {
            2 => {
                let v = ii[i][j];
                ins.push(s[j - 1]);
                j -= 1;
                let next = if ii[i][j] + GAP_EXT == v { 2 } else { pick(INF, dd[i][j] + GAP_OPEN, mm[i][j] + GAP_OPEN, v) };
                if next != 2 {
                    ins.reverse();
                    diffs.push(Diff::Ins((off + i).wrapping_sub(1), std::mem::take(&mut ins)));
                }
                state = next;
            }
            1 => {
                let v = dd[i][j];
                diffs.push(Diff::Del(off + i - 1));
                i -= 1;
                state = if dd[i][j] + GAP_EXT == v { 1 } else { pick(ii[i][j] + GAP_OPEN, INF, mm[i][j] + GAP_OPEN, v) };
            }
            0 => {
                let c = if r[i - 1] == s[j - 1] { 0 } else { MISMATCH };
                if c > 0 {
                    diffs.push(Diff::Sub(off + i - 1, s[j - 1]));
                }
                let v = mm[i][j] - c;
                i -= 1;
                j -= 1;
                if i == 0 && j == 0 {
                    break;
                }
                state = pick(ii[i][j], dd[i][j], mm[i][j], v);
            }
            _ => unreachable!("alignment traceback"),
        }
    }
    diffs.reverse();
    diffs
}

/// PhyloTree names of an alignment: substitutions `16189C`, deletions `523d`, insertions `309.1CC`
pub fn notation(diffs: &[Diff]) -> Vec<String> {
    diffs
        .iter()
        .map(|d| match d {
            Diff::Sub(p, b) => format!("{}{}", p + 1, *b as char),
            Diff::Del(p) => format!("{}d", p + 1),
            Diff::Ins(p, s) => format!("{}.1{}", p + 1, String::from_utf8_lossy(s)),
        })
        .collect()
}

/// a polymorphism in PhyloTree notation as an edit of the reference (0-based)
pub fn parse(p: &str) -> Option<Diff> {
    let d: String = p.chars().take_while(|c| c.is_ascii_digit()).collect();
    let pos: usize = d.parse().ok()?;
    let rest = &p[d.len()..];
    if pos == 0 {
        return None;
    }
    if rest == "d" {
        return Some(Diff::Del(pos - 1));
    }
    if let Some(ins) = rest.strip_prefix(".1") {
        if !ins.is_empty() && ins.bytes().all(|b| b"ACGT".contains(&b)) {
            return Some(Diff::Ins(pos - 1, ins.as_bytes().to_vec()));
        }
        return None;
    }
    let b = rest.as_bytes();
    if b.len() == 1 && b"ACGT".contains(&b[0]) {
        return Some(Diff::Sub(pos - 1, b[0]));
    }
    None
}

/// the window sequence after applying `edits` to the reference window r (starting at 0-based off)
pub fn apply(r: &[u8], off: usize, edits: &[&Diff]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(r.len() + 4);
    for (i, &b) in r.iter().enumerate() {
        let p = off + i;
        let mut base = Some(b);
        for e in edits {
            match e {
                Diff::Sub(q, c) if *q == p => base = base.map(|_| *c),
                Diff::Del(q) if *q == p => base = None,
                _ => {}
            }
        }
        if let Some(x) = base {
            out.push(x);
        }
        for e in edits {
            if let Diff::Ins(q, s) = e {
                if *q == p {
                    out.extend_from_slice(s);
                }
            }
        }
    }
    // two edits of the same place and kind make no sense
    let mut keys: Vec<(usize, u8)> = edits.iter().map(|e| match e {
        Diff::Sub(p, _) => (*p, 0),
        Diff::Del(p) => (*p, 0),
        Diff::Ins(p, _) => (*p, 1),
    }).collect();
    keys.sort_unstable();
    let n = keys.len();
    keys.dedup();
    if keys.len() != n {
        return None;
    }
    Some(out)
}

/// the sets of known polymorphisms (at most `max` each) that turn the reference window into
/// `seq`: all of the smallest size and all of one more. Several sets can name the same sequence
/// (16188T 16189C = 16187d 16193.1C); the caller chooses with the help of the tree.
pub fn known_name_sets(r: &[u8], off: usize, seq: &[u8], known: &[(Diff, String, f64)], max: usize) -> Vec<Vec<String>> {
    if r == seq {
        return vec![Vec::new()];
    }
    let n = known.len();
    let mut found: Vec<Vec<String>> = Vec::new();
    let mut first: Option<usize> = None;
    for k in 1..=max.min(n) {
        if first.is_some_and(|f| k > f + 1) {
            break;
        }
        let mut idx: Vec<usize> = (0..k).collect();
        loop {
            let edits: Vec<&Diff> = idx.iter().map(|&i| &known[i].0).collect();
            if apply(r, off, &edits).as_deref() == Some(seq) {
                let mut names: Vec<String> = idx.iter().map(|&i| known[i].1.clone()).collect();
                names.sort_by_key(|p| (crate::mt::classify::position(p).unwrap_or(0), p.clone()));
                found.push(names);
                first.get_or_insert(k);
            }
            let mut i = k;
            while i > 0 && idx[i - 1] == n - k + i - 1 {
                i -= 1;
            }
            if i == 0 {
                break;
            }
            idx[i - 1] += 1;
            for j in i..k {
                idx[j] = idx[j - 1] + 1;
            }
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c_run_insertions_and_substitutions() {
        // rCRS 303-315 CCCCCCCTCCCCC with flanks: ...A(302) [303..315] G(316)
        let r = b"ACCCCCCCTCCCCCG";
        let off = 301; // r[0] is rCRS 302 (0-based 301)
        // one C more in each run: 309.1C 315.1C
        assert_eq!(notation(&align(r, b"ACCCCCCCCTCCCCCCG", off)), vec!["309.1C", "315.1C"]);
        // the T replaced by C: 310C
        assert_eq!(notation(&align(r, b"ACCCCCCCCCCCCCG", off)), vec!["310C"]);
        // two more Cs in the first run: 309.1CC
        assert_eq!(notation(&align(r, b"ACCCCCCCCCTCCCCCG", off)), vec!["309.1CC"]);
        // the AC repeat 515-524: two bases less is 523d 524d
        let r2 = b"GACACACACACAT";
        assert_eq!(notation(&align(r2, b"GACACACACAT", 512)), vec!["523d", "524d"]);
        // a deleted C is named at the 3' end of its run
        assert_eq!(notation(&align(r, b"ACCCCCCTCCCCCG", off)), vec!["309d"]);
        assert_eq!(notation(&align(r, r, off)), Vec::<String>::new());
    }

    #[test]
    fn equivalent_name_sets_are_all_offered() {
        // rCRS 16178-16199; CCCCTCCCCC instead of CCCCCTCCCC is 16188T 16189C and equally
        // 16187d 16193.1C (1000G HG00543, haplogroup B5a2 expects 16189C)
        let r = b"TCAAAACCCCCTCCCCATGCTT";
        let known: Vec<(Diff, String, f64)> = ["16187d", "16188T", "16189C", "16193.1C"].iter().map(|p| (parse(p).unwrap(), p.to_string(), 1.0)).collect();
        let sets = known_name_sets(r, 16177, b"TCAAAACCCCTCCCCCATGCTT", &known, 4);
        assert!(sets.contains(&vec!["16188T".to_string(), "16189C".to_string()]));
        assert!(sets.contains(&vec!["16187d".to_string(), "16193.1C".to_string()]));
        assert_eq!(known_name_sets(r, 16177, r, &known, 4), vec![Vec::<String>::new()]);
    }
}
