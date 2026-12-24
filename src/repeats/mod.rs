//! Repeat lengths at known loci (HTT, FMR1, C9orf72, ...): every read near a locus is placed by
//! its flanks. A read with both flanks spans the repeat and gives its exact length; a read with
//! one flank gives a lower bound; a read made only of the unit lies inside a repeat longer than a
//! read. Each repeat gets two alleles (one on chrX of men and on chrY) from these reads with a
//! model of stutter (the length changes PCR and sequencing add to a few reads).

pub mod align;
pub mod catalog;
pub mod ranges;

use crate::input::{self, Region, FLAG_DUP, FLAG_QCFAIL, FLAG_SECONDARY, FLAG_SUPPL};
use crate::runlog;
use serde::Serialize;
use serde_json::json;
use std::collections::BTreeMap;

/// bases of the reference on each side of a repeat that place a read (flank)
pub const FLANK: usize = 20;
/// mismatches allowed in a flank
pub const FLANK_MISMATCHES: u32 = 2;
/// reads are taken from this far around a repeat
pub const WINDOW: usize = 1000;

pub struct Options<'a> {
    pub input: &'a str,
    pub reference: &'a str,
    pub catalog: Option<&'a str>,
    pub sex: Option<&'a str>,
    pub threads: usize,
}

#[derive(Serialize, Clone, Debug, Default)]
pub struct ReadsUsed {
    pub spanning: u32,
    pub flanking: u32,
    pub in_repeat: u32,
    /// flanking reads whose sequence fits no spanning read: from an allele no read spans
    #[serde(skip_serializing_if = "is_zero")]
    pub foreign: u32,
}

fn is_zero(n: &u32) -> bool {
    *n == 0
}

#[derive(Serialize, Clone, Debug)]
pub struct VariantCall {
    pub id: String,
    pub unit: String,
    pub reference_copies: u32,
    /// copies per allele, shorter first; empty without reads
    pub genotype: Vec<u32>,
    /// where the longer allele comes from: spanning, flanking (longer than the spanning reads
    /// show, only a lower bound), in_repeat (longer than a read, estimated from the depth)
    pub evidence: String,
    /// spanning reads that show each allele
    pub support: Vec<u32>,
    pub reads: ReadsUsed,
    /// copies seen in spanning reads: copies -> reads
    pub spanning_copies: BTreeMap<u32, u32>,
    /// lower bounds from flanking reads: copies -> reads
    pub flanking_copies: BTreeMap<u32, u32>,
    /// log10 likelihood of the genotype over the next best
    pub lod: f64,
    /// per allele the copies within 0.83 log10 units (95 %) of the best, the other allele kept
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ci: Option<Vec<[u32; 2]>>,
}

#[derive(Serialize, Clone, Debug)]
pub struct LocusCall {
    pub id: String,
    pub contig: String,
    pub start: usize,
    pub end: usize,
    pub ploidy: u8,
    /// reads that hold the left flank (a measure of depth)
    pub flank_depth: u32,
    pub variants: Vec<VariantCall>,
}

#[derive(Serialize)]
pub struct RepeatsResult {
    pub schema: &'static str,
    pub tool: String,
    pub catalog: String,
    /// male, female or unknown (too few reads of chrX or of the autosomes)
    pub sex: String,
    pub sex_from: String,
    pub loci: Vec<LocusCall>,
}

/// best place of a short anchor in a read (fewest mismatches, then leftmost); its start
fn find(read: &[u8], anchor: &[u8], max_mm: u32) -> Option<usize> {
    if read.len() < anchor.len() {
        return None;
    }
    let mut best: Option<(u32, usize)> = None;
    for i in 0..=read.len() - anchor.len() {
        let mut mm = 0;
        for (a, b) in anchor.iter().zip(&read[i..]) {
            if a != b {
                mm += 1;
                if mm > max_mm {
                    break;
                }
            }
        }
        if mm <= max_mm && best.is_none_or(|b| mm < b.0) {
            best = Some((mm, i));
        }
    }
    best.map(|b| b.1)
}

/// end of the anchor in the read with at most `max` edits (substitutions, insertions,
/// deletions), the leftmost of the cheapest, if no other place fits nearly as well; for reads whose flank carries an indel, which the
/// search with mismatches misses (1000G HG02838 C9ORF72: the 6-copy allele has one more C in the
/// left flank, 11 reads that span it counted 1)
fn find_edit_end(read: &[u8], anchor: &[u8], max: u32) -> Option<usize> {
    let m = anchor.len();
    let mut col: Vec<u32> = (0..=m as u32).collect();
    let mut ends: Vec<u32> = Vec::with_capacity(read.len());
    for &c in read {
        let mut diag = col[0];
        col[0] = 0;
        for i in 1..=m {
            let up = col[i];
            col[i] = (diag + (anchor[i - 1] != c) as u32).min(col[i - 1] + 1).min(up + 1);
            diag = up;
        }
        ends.push(col[m]);
    }
    let (j, &c) = ends.iter().enumerate().min_by_key(|&(_, &c)| c)?;
    // a flank that fits as well, or one edit worse, three or more bases away is no anchor: a
    // flank that repeats itself (AFF2: CCGCCGCCGCCGCC before GCC) fits shifted by a unit
    // (1000G 200 trios: 9 AFF2 trios lost without this check)
    if c > max || ends.iter().enumerate().any(|(k, &d)| k.abs_diff(j) >= 3 && d <= c + 1) {
        return None;
    }
    Some(j + 1)
}

/// start of the anchor in the read with at most `max` edits
fn find_edit_start(read: &[u8], anchor: &[u8], max: u32) -> Option<usize> {
    let r: Vec<u8> = read.iter().rev().copied().collect();
    let a: Vec<u8> = anchor.iter().rev().copied().collect();
    find_edit_end(&r, &a, max).map(|e| read.len() - e)
}

/// LOCI_STR_FLANK_EDIT=0 finds a flank only with mismatches, as before
fn flank_edit() -> bool {
    std::env::var("LOCI_STR_FLANK_EDIT").map(|v| v != "0").unwrap_or(true)
}

/// bases of a flank at the end of a read that count as holding the flank, unless they also fit
/// the repeat (the end of the FMR1 flank, GCGGCAGCG, fits CGG repeats with one mismatch)
pub const PARTIAL: usize = 8;

/// the read stretch ends with the first k bases of the right flank (k from PARTIAL to FLANK - 1,
/// at most one mismatch): k
fn partial_end(tail: &[u8], ra: &[u8], units: &[&[u8]]) -> Option<usize> {
    (PARTIAL..ra.len()).rev().find(|&k| k <= tail.len() && tail[tail.len() - k..].iter().zip(&ra[..k]).filter(|(a, b)| a != b).count() <= 1 && units.iter().all(|u| align::in_repeat(u, &tail[tail.len() - k..]) > 1))
}

/// the read stretch starts with the last k bases of the left flank: k
fn partial_start(head: &[u8], la: &[u8], units: &[&[u8]]) -> Option<usize> {
    (PARTIAL..la.len()).rev().find(|&k| k <= head.len() && head[..k].iter().zip(&la[la.len() - k..]).filter(|(a, b)| a != b).count() <= 1 && units.iter().all(|u| align::in_repeat(u, &head[..k]) > 1))
}

/// LOCI_STR_PARTIAL=0 checks a partial flank only against the repeat next to it, as before (the
/// end of the CNBP left flank, GAGACAGA, fits the CAGA repeat behind the CAGG one)
fn partial_all_units() -> bool {
    std::env::var("LOCI_STR_PARTIAL").map(|v| v != "0").unwrap_or(true)
}

struct Evidence {
    exact: Vec<Vec<u32>>,
    bounds: Vec<Vec<u32>>,
    irr: Vec<u32>,
    /// bounds of flanking reads that fit no spanning read (single-repeat loci)
    foreign: Vec<Vec<u32>>,
    flank_reads: u32,
    read_len: usize,
}

fn collect(l: &catalog::Locus, refwin: &[u8], wstart: usize, reads: &[Vec<u8>], lone: &[bool]) -> Evidence {
    let nrep = l.repeats().count();
    let mut ev = Evidence { exact: vec![vec![]; nrep], bounds: vec![vec![]; nrep], irr: vec![0; nrep], foreign: vec![vec![]; nrep], flank_reads: 0, read_len: 0 };
    // a single repeat: keep the stretches of spanning and flanking reads to compare them
    let keep = nrep == 1 && foreign_reads() && pos_model();
    let mut spans: Vec<Vec<u8>> = vec![];
    let mut flanks: Vec<(Vec<u8>, u32, bool)> = vec![];
    let la = &refwin[l.start - FLANK - wstart..l.start - wstart];
    let ra = &refwin[l.end - wstart..l.end + FLANK - wstart];
    let units: Vec<&Vec<u8>> = l.repeats().map(|s| &s.seq).collect();
    // the trimming check of flanking reads cuts whole units of the longest unit
    let umax = units.iter().map(|u| u.len()).max().unwrap_or(1);
    let all_units: Vec<&[u8]> = units.iter().map(|u| u.as_slice()).collect();
    for (ri, seq) in reads.iter().enumerate() {
        ev.read_len = ev.read_len.max(seq.len());
        let mut lp = find(seq, la, FLANK_MISMATCHES).map(|p| p + FLANK);
        let mut rp = find(seq, ra, FLANK_MISMATCHES);
        if flank_edit() {
            if lp.is_none() {
                lp = find_edit_end(seq, la, 1);
            }
            if rp.is_none() {
                rp = find_edit_start(seq, ra, 1);
            }
        }
        if lp.is_some() {
            ev.flank_reads += 1;
        }
        // a read that ends (starts) in the other flank holds only part of it: with at least
        // PARTIAL bases of it the read spans the repeat; otherwise its last (first) PARTIAL
        // bases may be flank and are left out of the lower bound
        let (lp, rp, cut_l, cut_r) = match (lp, rp) {
            (Some(a), None) => match partial_end(&seq[a..], ra, if partial_all_units() { &all_units } else { &all_units[all_units.len() - 1..] }) {
                Some(k) => (Some(a), Some(seq.len() - k), 0, 0),
                None => (Some(a), None, 0, PARTIAL),
            },
            (None, Some(b)) => match partial_start(&seq[..b], la, if partial_all_units() { &all_units } else { &all_units[..1] }) {
                Some(k) => (Some(k), Some(b), 0, 0),
                None => (None, Some(b), PARTIAL, 0),
            },
            x => (x.0, x.1, 0, 0),
        };
        let span = |mid: &[u8], ev: &mut Evidence| {
            if let Some(p) = align::spanning(&l.segments, mid) {
                if p.cost as usize <= 2 + mid.len() / 10 {
                    for (k, c) in p.copies.iter().enumerate() {
                        ev.exact[k].push(*c);
                    }
                    return true;
                }
            }
            false
        };
        match (lp, rp) {
            (Some(a), Some(b)) if b >= a => {
                if span(&seq[a..b], &mut ev) && keep {
                    spans.push(seq[a..b].to_vec());
                }
            }
            (Some(a), None) => {
                let tail = &seq[a..seq.len().saturating_sub(cut_r).max(a)];
                if tail.len() >= 2 * units[0].len().max(3) {
                    if let Some(p) = align::from_left(&l.segments, tail) {
                        if p.cost as usize <= 1 + tail.len() / 8 {
                            if let Some(o) = p.open {
                                let (o, b) = if stable_parse() { stable(&p, o, |t| align::from_left(&l.segments, &tail[..tail.len() - t]), umax, tail.len(), false) } else { (o, p.copies[o]) };
                                for k in 0..o {
                                    ev.exact[k].push(p.copies[k]);
                                }
                                if keep {
                                    flanks.push((tail.to_vec(), b, false));
                                } else {
                                    ev.bounds[o].push(b);
                                }
                            }
                        }
                    }
                }
            }
            (None, Some(b)) => {
                let head = &seq[cut_l.min(b)..b];
                if head.len() >= 2 * units[units.len() - 1].len().max(3) {
                    if let Some(p) = align::from_right(&l.segments, head) {
                        if p.cost as usize <= 1 + head.len() / 8 {
                            if let Some(o) = p.open {
                                let (o, b) = if stable_parse() { stable(&p, o, |t| align::from_right(&l.segments, &head[t..]), umax, head.len(), true) } else { (o, p.copies[o]) };
                                for k in o + 1..nrep {
                                    ev.exact[k].push(p.copies[k]);
                                }
                                if keep {
                                    flanks.push((head.to_vec(), b, true));
                                } else {
                                    ev.bounds[o].push(b);
                                }
                            }
                        }
                    }
                }
            }
            (None, None) if lone.get(ri).copied().unwrap_or(false) => {}
            (None, None) => {
                for (k, u) in units.iter().enumerate() {
                    if (align::in_repeat(u, seq) as usize) <= seq.len() / 12 {
                        ev.irr[k] += 1;
                        break;
                    }
                }
            }
            _ => {}
        }
    }
    if keep {
        // a flanking read whose stretch differs from the same stretch of every spanning read
        // that is long enough comes from an allele no read spans (1000G HG03006 RFC1: 17
        // spanning reads of 8 AAAAG, flanking reads of AAAGG and AAGGG from a long allele)
        let unit = units[0].len().max(1);
        let mut foreign = vec![];
        let mut fits = vec![];
        for (s, b, back) in flanks {
            let long: Vec<&Vec<u8>> = spans.iter().filter(|m| m.len() >= s.len()).collect();
            let off = s.len() >= 3 * unit
                && !long.is_empty()
                && long.iter().all(|m| {
                    let part = if back { &m[m.len() - s.len()..] } else { &m[..s.len()] };
                    lev(&s, part) > 1 + s.len() / 15
                });
            if off { foreign.push(b) } else { fits.push(b) }
        }
        // one such read may be a read with errors
        if foreign.len() < 2 {
            fits.append(&mut foreign);
        }
        ev.bounds[0] = fits;
        ev.foreign[0] = foreign;
    }
    ev
}

/// LOCI_STR_FOREIGN=0 treats every flanking read alike, whatever its sequence, as before
fn foreign_reads() -> bool {
    std::env::var("LOCI_STR_FOREIGN").map(|v| v != "0").unwrap_or(true)
}

/// edit distance
fn lev(a: &[u8], b: &[u8]) -> usize {
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    for i in 1..=a.len() {
        let mut cur = vec![i; b.len() + 1];
        for j in 1..=b.len() {
            cur[j] = (prev[j - 1] + (a[i - 1] != b[j - 1]) as usize).min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        prev = cur;
    }
    prev[b.len()]
}

/// chance that a spanning read shows `c` copies of an allele with `a`: right, stutter, or noise
/// (a read with an error elsewhere; 1000G trios: single reads lie up to 6 copies off)
fn stutter(c: u32, a: u32) -> f64 {
    let d = c.abs_diff(a);
    let s = if d == 0 { 0.92 } else { 0.04 * 0.2f64.powi(d as i32 - 1) };
    (1.0 - NOISE) * s + NOISE / 50.0
}

/// share of spanning reads two and one copies shorter and one and two copies longer than the
/// allele, per repeat of the built-in catalog: measured on the development set (1000G, 100 trios,
/// 299 samples; spanning reads of calls with alleles at least 5 copies apart). Stutter is mostly
/// one copy shorter (TCF4 9.7 % shorter, 1.2 % longer; AR 4.6 % and 0.5 %), most loci under 1 %;
/// a fixed 4 % on each side made intervals too narrow at TCF4 and too wide elsewhere
const STUTTER: &[(&str, f64, f64, f64, f64)] = &[
    ("AFF2", 0.0011, 0.0051, 0.0017, 0.0000),
    ("AR", 0.0000, 0.0455, 0.0044, 0.0000),
    ("ATN1", 0.0004, 0.0012, 0.0004, 0.0004),
    ("ATXN1", 0.0009, 0.0026, 0.0043, 0.0009),
    ("ATXN10", 0.0008, 0.0031, 0.0016, 0.0000),
    ("ATXN2", 0.0000, 0.0014, 0.0006, 0.0003),
    ("ATXN3", 0.0006, 0.0019, 0.0006, 0.0003),
    ("ATXN7", 0.0003, 0.0107, 0.0084, 0.0006),
    ("ATXN7_GCC", 0.0013, 0.0013, 0.0063, 0.0006),
    ("ATXN8OS", 0.0019, 0.0050, 0.0043, 0.0027),
    ("ATXN8OS_CTA", 0.0010, 0.0020, 0.0045, 0.0005),
    ("C9ORF72", 0.0007, 0.0005, 0.0009, 0.0007),
    ("CACNA1A", 0.0004, 0.0000, 0.0007, 0.0000),
    ("CBL", 0.0004, 0.0009, 0.0007, 0.0000),
    ("CNBP", 0.0006, 0.0030, 0.0030, 0.0012),
    ("CNBP_CA", 0.0020, 0.0094, 0.0064, 0.0064),
    ("CNBP_CAGA", 0.0035, 0.0269, 0.0556, 0.0104),
    ("CSTB", 0.0002, 0.0008, 0.0002, 0.0000),
    ("DIP2B", 0.0001, 0.0006, 0.0006, 0.0002),
    ("DMPK", 0.0000, 0.0007, 0.0003, 0.0000),
    ("FMR1", 0.0000, 0.0024, 0.0008, 0.0000),
    ("FXN", 0.0026, 0.0178, 0.0030, 0.0000),
    ("FXN_A", 0.0015, 0.0053, 0.0091, 0.0023),
    ("GIPC1", 0.0000, 0.0018, 0.0008, 0.0000),
    ("GLS", 0.0005, 0.0021, 0.0005, 0.0000),
    ("HTT", 0.0009, 0.0065, 0.0032, 0.0005),
    ("HTT_CCG", 0.0003, 0.0022, 0.0025, 0.0000),
    ("JPH3", 0.0000, 0.0009, 0.0009, 0.0000),
    ("NIPA1", 0.0000, 0.0004, 0.0004, 0.0002),
    ("NOP56", 0.0007, 0.0000, 0.0018, 0.0000),
    ("NOP56_CGCCTG", 0.0000, 0.0010, 0.0001, 0.0001),
    ("NOTCH2NL", 0.0000, 0.0018, 0.0007, 0.0000),
    ("PABPN1", 0.0000, 0.0259, 0.0000, 0.0000),
    ("PHOX2B", 0.0000, 0.0000, 0.0000, 0.0000),
    ("PPP2R2B", 0.0000, 0.0012, 0.0009, 0.0000),
    ("RFC1", 0.0019, 0.0019, 0.0019, 0.0000),
    ("TBP", 0.0013, 0.0026, 0.0000, 0.0000),
    ("TCF4", 0.0379, 0.0952, 0.0119, 0.0020),
];

/// LOCI_STR_STUTTER=0 uses the same stutter for every repeat, as before
fn stutter_per_locus() -> bool {
    std::env::var("LOCI_STR_STUTTER").map(|v| v != "0").unwrap_or(true)
}

/// two shorter, one shorter, one longer, two longer for a repeat, with floors (rare stutter is
/// still possible: 0.5 % one shorter, 0.2 % one longer, 0.1 % two off); None: the shared model
fn stutter_rates(id: &str) -> Option<[f64; 4]> {
    if !stutter_per_locus() {
        return None;
    }
    STUTTER.iter().find(|s| s.0 == id).map(|s| [s.1.max(0.001), s.2.max(0.005), s.3.max(0.002), s.4.max(0.001)])
}

/// stutter with measured rates; further off falls by 5x per copy from the two-copy share
fn stutter_with(c: u32, a: u32, r: [f64; 4]) -> f64 {
    let s = if c == a {
        1.0 - r.iter().sum::<f64>()
    } else if c + 1 == a {
        r[1]
    } else if c == a + 1 {
        r[2]
    } else if c < a {
        r[0] * 0.2f64.powi((a - c) as i32 - 2)
    } else {
        r[3] * 0.2f64.powi((c - a) as i32 - 2)
    };
    (1.0 - NOISE) * s + NOISE / 50.0
}

/// share of spanning reads that are noise
pub const NOISE: f64 = 0.03;

fn loglik(reads: &[u32], g: &[u32]) -> f64 {
    reads.iter().map(|&c| (g.iter().map(|&a| stutter(c, a)).sum::<f64>() / g.len() as f64).log10()).sum()
}

#[allow(clippy::too_many_arguments)]
fn genotype(id: &str, unit: &[u8], ref_copies: u32, exact: &[u32], bounds: &[u32], irr: u32, ploidy: u8, start_density: f64, read_len: usize) -> VariantCall {
    let mut sp: BTreeMap<u32, u32> = BTreeMap::new();
    for &c in exact {
        *sp.entry(c).or_default() += 1;
    }
    let mut fl: BTreeMap<u32, u32> = BTreeMap::new();
    for &c in bounds {
        *fl.entry(c).or_default() += 1;
    }
    // an allele needs at least 2 spanning reads and 10 % of them (single reads off the others are
    // stutter or noise)
    let need = 2.max((exact.len() as f64 * 0.1).ceil() as u32);
    let mut cands: Vec<u32> = sp.iter().filter(|x| *x.1 >= need).map(|x| *x.0).collect();
    if cands.is_empty() {
        cands = sp.keys().copied().collect();
    }
    let mut best: (f64, Vec<u32>) = (f64::NEG_INFINITY, vec![]);
    let mut second = f64::NEG_INFINITY;
    for (i, &a) in cands.iter().enumerate() {
        let gs: Vec<Vec<u32>> = if ploidy == 1 { vec![vec![a]] } else { cands[i..].iter().map(|&b| vec![a, b]).collect() };
        for g in gs {
            let l = loglik(exact, &g);
            if l > best.0 {
                second = best.0;
                best = (l, g);
            } else if l > second {
                second = l;
            }
        }
    }
    let mut g = best.1;
    let mut evidence = "spanning".to_string();
    // an allele longer than the spanning reads show: flanking reads beyond it, or reads inside
    let top = g.last().copied().unwrap_or(0);
    let long_bounds: Vec<u32> = bounds.iter().copied().filter(|&b| b > top + 1).collect();
    let u = unit.len().max(1) as f64;
    // a longer allele must show in flanking reads; reads inside the repeat alone can come from
    // the same unit elsewhere in the genome (1000G: TCF4 with 6 such reads and clean spanning reads)
    if long_bounds.len() >= 2 {
        let lb = long_bounds.iter().copied().max().unwrap_or(0);
        let from_irr = if irr >= 2 && start_density > 0.0 { ((read_len as f64 + irr as f64 / start_density) / u).round() as u32 } else { 0 };
        let long = lb.max(from_irr);
        evidence = if from_irr > lb { "in_repeat".into() } else { "flanking".into() };
        // the spanning reads then all come from the other allele
        let short = cands.iter().copied().max_by(|a, b| loglik(exact, &[*a]).total_cmp(&loglik(exact, &[*b])).then(b.cmp(a)));
        g = match (ploidy, short) {
            (1, _) => vec![long],
            (_, Some(s)) => vec![s, long],
            (_, None) => vec![long, long],
        };
    } else if g.is_empty() && !bounds.is_empty() {
        let lb = bounds.iter().copied().max().unwrap();
        g = vec![lb; ploidy as usize];
        evidence = "flanking".into();
    }
    let support: Vec<u32> = g.iter().map(|a| sp.get(a).copied().unwrap_or(0)).collect();
    let lod = if second.is_finite() && best.0.is_finite() { best.0 - second } else { 0.0 };
    VariantCall {
        id: id.to_string(),
        unit: String::from_utf8_lossy(unit).to_string(),
        reference_copies: ref_copies,
        genotype: g,
        evidence,
        support,
        reads: ReadsUsed { spanning: exact.len() as u32, flanking: bounds.len() as u32, in_repeat: irr, foreign: 0 },
        spanning_copies: sp,
        flanking_copies: fl,
        lod,
        ci: None,
    }
}

/// LOCI_STR_STABLE=0 takes the copies of the repeats a flanking read has passed as exact without
/// the trimming check, as before it
fn stable_parse() -> bool {
    std::env::var("LOCI_STR_STABLE").map(|v| v != "0").unwrap_or(true)
}

/// A flanking read that ends in repeat `o` passed the repeats before it, and their copies count
/// as exact, unless the end of the read decides where one repeat stops: an interruption in a
/// repeat (CNBP: CAGG x7, CAGA, CAGG, CAGA, CAGG, CAGCC, CAGG x8) parses as the next repeat when
/// the read ends inside it. The read is trimmed by one and two units of the open repeat; the
/// repeats whose copies stay the same are passed, the first that changes is the open one, with
/// the copies the whole read shows as its lower bound. The same holds for a read that ends at
/// the end of a unit: it parses as having passed that repeat into an empty next one. `back`: the read comes from the right flank.
fn stable(p: &align::Parse, o: usize, parse: impl Fn(usize) -> Option<align::Parse>, unit: usize, len: usize, back: bool) -> (usize, u32) {
    let mut open = o;
    let mut bound = p.copies[o];
    // too short to cut (CAGGCAGG ends as 2 CAGG, 0 CAGA, open CA): open in the first repeat
    if 3 * unit > len && trim_short() {
        let first = if back { p.copies.len() - 1 } else { 0 };
        if first != o {
            return (first, p.copies[first]);
        }
    }
    for t in [unit, 2 * unit] {
        if t + 2 * unit > len {
            break;
        }
        let Some(q) = parse(t) else { continue };
        // the passed repeats, nearest to the flank first
        let passed: Vec<usize> = if back { (open + 1..p.copies.len()).rev().collect() } else { (0..open).collect() };
        if let Some(&k) = passed.iter().find(|&&k| q.copies[k] != p.copies[k] || q.open == Some(k)) {
            open = k;
            bound = p.copies[k];
        }
    }
    (open, bound)
}

/// LOCI_STR_SHORT=0 keeps the passed copies of a flanking read too short for the trimming check,
/// as before
fn trim_short() -> bool {
    std::env::var("LOCI_STR_SHORT").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_SPAN_LIMIT=0: lengths are searched up to 3 past the longest read evidence, as before
fn span_limit() -> bool {
    std::env::var("LOCI_STR_SPAN_LIMIT").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_FEW_SPAN=0: a homozygous call keeps the 0.83 threshold however few reads span it
fn ctx_called() -> bool {
    std::env::var("LOCI_STR_CTX_CALLED").map(|v| v != "0").unwrap_or(true)
}

fn ctx_phase() -> bool {
    std::env::var("LOCI_STR_CTX_PHASE").map(|v| v != "0").unwrap_or(true)
}

fn few_span() -> bool {
    std::env::var("LOCI_STR_FEW_SPAN").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_CI_ALL=0 takes the 95 % interval only over the allowed lengths, as before
fn ci_all() -> bool {
    std::env::var("LOCI_STR_CI_ALL").map(|v| v != "0").unwrap_or(true)
}

/// fewer reads than this at the median chrX or autosomal locus window (30x: hundreds): sex unknown
pub const SEX_MIN_READS: f64 = 5.0;

/// LOCI_STR_SEX_OPEN=0: a file without reads of chrX or of the autosomes gets a sex all the same
/// (female without any reads, male without chrX), as before
fn sex_open() -> bool {
    std::env::var("LOCI_STR_SEX_OPEN").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_SEX=0 infers the sex from the reads holding a flank, as before
fn sex_from_all_reads() -> bool {
    std::env::var("LOCI_STR_SEX").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_POS=0 switches the read-position model off (genotypes from spanning reads first, as
/// before it)
pub fn pos_model() -> bool {
    std::env::var("LOCI_STR_POS").map(|v| v != "0").unwrap_or(true)
}

/// start positions of a read of length `r` (bases left for this repeat: the read minus the other
/// parts of the locus at reference length) that give each kind of evidence on an allele of `l`
/// copies of a unit of `u` bases. A spanning read holds the full flank on one side and at least
/// PARTIAL bases on the other; a flanking read ends in the repeat or in the first PARTIAL bases of
/// the other flank, which are cut, so its bound is below `l`; a read inside holds no flank.
struct Positions {
    spanning: f64,
    /// per bound 0..l-1 (each side)
    per_bound: f64,
    bounds: u32,
    inside: f64,
}

fn positions(l: u32, u: usize, r: usize) -> Positions {
    let len = l as i64 * u as i64;
    let (r, f, p) = (r as i64, FLANK as i64, PARTIAL as i64);
    // x flank bases on the left, y = r - len - x on the right; both >= p and one >= f
    let mut spanning = 0i64;
    for x in p..=(r - len - p).max(p - 1) {
        let y = r - len - x;
        if y >= p && (x >= f || y >= f) {
            spanning += 1;
        }
    }
    // bound b of a left flanking read: floor((end - p) / u), end from 2*max(u,3)+p to len+p-1
    let lo = (2 * u.max(3)) as i64 / u as i64;
    let bounds = if (l as i64) > lo { (l as i64 - lo) as u32 } else { 0 };
    Positions { spanning: spanning as f64, per_bound: u as f64, bounds, inside: (len - r + 1).max(0) as f64 }
}

/// reads that fit no allele of the genotype (mapping errors, reads of another copy)
const POS_NOISE: f64 = 0.02;

/// chance of at most n events with mean m
fn poisson_cdf(n: u32, m: f64) -> f64 {
    let mut t = (-m).exp();
    let mut s = t;
    for k in 1..=n {
        t *= m / k as f64;
        s += t;
    }
    s
}

/// chance that a read inside the repeat comes from elsewhere
const IRR_ELSEWHERE: f64 = 0.05;

/// genotype by the chance of every read given where reads can start: a long allele leaves few
/// spanning reads and many flanking reads up to its length, so flanking reads count as well
/// (1000G trios, TBP: alleles of 34 and 36 GCA in 150 bp reads)
#[allow(clippy::too_many_arguments)]
fn genotype_pos(id: &str, unit: &[u8], ref_copies: u32, exact: &[u32], bounds: &[u32], foreign: &[u32], irr: u32, ploidy: u8, read_len: usize, ctx: usize, dens: f64) -> VariantCall {
    genotype_pos_phased(id, unit, ref_copies, exact, bounds, foreign, irr, ploidy, read_len, ctx, None, dens)
}

/// as genotype_pos; `pair`: the room the other repeats take on each allele, tried in both
/// orders, where they differ between the alleles
#[allow(clippy::too_many_arguments)]
fn genotype_pos_phased(id: &str, unit: &[u8], ref_copies: u32, exact: &[u32], bounds: &[u32], foreign: &[u32], irr: u32, ploidy: u8, read_len: usize, ctx: usize, pair: Option<[usize; 2]>, dens: f64) -> VariantCall {
    let mut sp: BTreeMap<u32, u32> = BTreeMap::new();
    for &c in exact {
        *sp.entry(c).or_default() += 1;
    }
    let mut fl: BTreeMap<u32, u32> = BTreeMap::new();
    for &c in bounds {
        *fl.entry(c).or_default() += 1;
    }
    let u = unit.len().max(1);
    let r = read_len.saturating_sub(ctx).max(2 * FLANK);
    let mut fo: BTreeMap<u32, u32> = BTreeMap::new();
    for &c in foreign {
        *fo.entry(c).or_default() += 1;
    }
    let top = sp.keys().chain(fl.keys()).chain(fo.keys()).copied().max().unwrap_or(0);
    // alleles up to past the longest read evidence; with reads inside the repeat up to the length
    // that explains their number
    let mut lmax = top + 3;
    if irr > 0 {
        lmax = lmax.max(((r + 2 * irr as usize * u * 4) / u) as u32).min(3000 / u as u32);
    }
    // the call keeps these lengths; the interval also looks further: an allele no read spans
    // may be longer than the longest flanking read shows, up to the length no read can span
    // (1000G HG02784 ATXN3: 14 spanning reads of 11, flanking reads up to 27, the daughter's
    // up to 33; the search stopped at 30). Calls from the longer search were no better (1000G
    // 200 trios, exact 95.0 -> 94.9 %)
    let lcall = lmax;
    if span_limit() {
        lmax = lmax.max(((r.saturating_sub(2 * PARTIAL)) / u) as u32 + 2).min(3000 / u as u32);
    }
    let pos: Vec<Positions> = (0..=lmax).map(|l| positions(l, u, r)).collect();
    let tab = |c: usize| -> Vec<Positions> { let r = read_len.saturating_sub(c).max(2 * FLANK); (0..=lmax).map(|l| positions(l, u, r)).collect() };
    let pair_tabs: Option<[Vec<Positions>; 2]> = pair.map(|[a, b]| [tab(a), tab(b)]);
    // chance of one read of each kind and value under one allele, as positions
    let rates = stutter_rates(id);
    let n_span_in = |t: &[Positions], c: u32, l: u32| t[l as usize].spanning * rates.map_or_else(|| stutter(c, l), |r| stutter_with(c, l, r));
    let n_bound_in = |t: &[Positions], b: u32, l: u32| {
        let p = &t[l as usize];
        if b < l { p.per_bound } else { p.per_bound * 0.1 * 0.3f64.powi((b - l) as i32) }
    };
    let total_in = |t: &[Positions], l: u32| {
        let p = &t[l as usize];
        p.spanning + 2.0 * p.per_bound * p.bounds as f64 + p.inside
    };
    // an allele that should show in several spanning reads needs at least 2 of them and 10 % (as
    // in the spanning-read genotyper);
    let need = 2.max((exact.len() as f64 * 0.1).ceil() as u32);
    // one that is too long for many may have fewer: allowed while that count is not below 1 %
    // under the expected number (1000G TBP: 1 spanning read of 34 GCA where 3 are expected)
    let mut allowed: Vec<u32> = (0..=lcall).filter(|&l| { let n = sp.get(&l).copied().unwrap_or(0); n >= need || poisson_cdf(n, dens * pos[l as usize].spanning) >= 0.01 }).collect();
    if allowed.is_empty() {
        allowed = (0..=lcall).collect();
    }
    // allele i of g reads its chances from table ts[i]
    let ll_in = |g: &[u32], ts: [&[Positions]; 2]| -> f64 {
        let tot: f64 = g.iter().enumerate().map(|(i, &l)| total_in(ts[i], l)).sum();
        if tot <= 0.0 {
            return f64::NEG_INFINITY;
        }
        let k = |n: f64| ((1.0 - POS_NOISE) * n / tot + POS_NOISE / 100.0).log10();
        let mut s = 0.0;
        for (&c, &m) in &sp {
            s += m as f64 * k(g.iter().enumerate().map(|(i, &l)| n_span_in(ts[i], c, l)).sum());
        }
        for (&b, &m) in &fl {
            s += m as f64 * k(g.iter().enumerate().map(|(i, &l)| n_bound_in(ts[i], b, l)).sum());
        }
        // a read of another sequence comes only from an allele no read spans
        for (&b, &m) in &fo {
            s += m as f64 * k(g.iter().enumerate().filter(|(_, l)| !sp.contains_key(l)).map(|(i, &l)| n_bound_in(ts[i], b, l)).sum());
        }
        if irr > 0 {
            // a read inside the repeat may come from the same unit elsewhere in the genome
            // (1000G: TCF4 with 9 such reads and clean spanning reads of 11 and 23 copies)
            let n: f64 = g.iter().enumerate().map(|(i, &l)| ts[i][l as usize].inside).sum();
            s += irr as f64 * ((1.0 - IRR_ELSEWHERE) * n / tot + IRR_ELSEWHERE).log10();
        }
        s
    };
    let hp = het_prior();
    let ll = |g: &[u32]| -> f64 {
        let x = match &pair_tabs {
            Some([a, b]) if g.len() == 2 => ll_in(g, [a, b]).max(ll_in(g, [b, a])),
            _ => ll_in(g, [&pos, &pos]),
        };
        if g.len() == 2 && g[0] != g[1] { x + hp } else { x }
    };
    let mut best: (f64, Vec<u32>) = (f64::NEG_INFINITY, vec![]);
    let mut second = f64::NEG_INFINITY;
    if !sp.is_empty() || !fl.is_empty() {
        for (i, &a) in allowed.iter().enumerate() {
            let gs: Vec<Vec<u32>> = if ploidy == 1 { vec![vec![a]] } else { allowed[i..].iter().map(|&b| vec![a, b]).collect() };
            for g in gs {
                let l = ll(&g);
                if l > best.0 {
                    second = best.0;
                    best = (l, g);
                } else if l > second {
                    second = l;
                }
            }
        }
    }
    let g = best.1;
    // 95 % interval per allele: chi-square 3.84 / 2 in ln = 0.83 in log10. Over every length,
    // not only the allowed ones: the rule for allowed alleles guards the call against noise, but
    // an allele it leaves out can still fit the reads (1000G NA10846 C9ORF72: 25 spanning reads
    // of 2 GGGGCC, 20 flanking reads up to 13, father 8/12; GC-rich long alleles lose spanning
    // reads). LOCI_STR_CI_ALL=0: only the allowed lengths, as before
    let every: Vec<u32> = (0..=lmax).collect();
    let ci_over = if ci_all() { &every } else { &allowed };
    // a homozygous call from n spanning reads: a heterozygote shows all n from one allele with
    // chance 0.5^n, at least 5 % up to n = 4, so the other allele stays open as far as the reads
    // allow (1000G FMR1, 4 spanning reads of 30 CGG in HG02785 whose mother is 29/29; 162 of
    // 21846 diploid calls, RFC1 67, TBP 46)
    let n_hom = g.first().and_then(|a| sp.get(a)).copied().unwrap_or(0);
    let thr = if few_span() && g.len() == 2 && g[0] == g[1] && 0.5f64.powi(n_hom as i32) >= 0.05 { 0.83 + n_hom as f64 * 2f64.log10() } else { 0.83 };
    let ci: Vec<[u32; 2]> = (0..g.len())
        .map(|i| {
            let inside: Vec<u32> = ci_over
                .iter()
                .copied()
                .filter(|&l| {
                    let mut h = g.clone();
                    h[i] = l;
                    ll(&h) >= best.0 - thr
                })
                .collect();
            [inside.first().copied().unwrap_or(g[i]).min(g[i]), inside.last().copied().unwrap_or(g[i]).max(g[i])]
        })
        .collect();
    let evidence = if g.iter().all(|a| sp.get(a).is_some_and(|&n| n > 0)) {
        "spanning"
    } else if irr > 0 && g.iter().any(|&a| pos[a as usize].inside > 0.0) {
        "in_repeat"
    } else {
        "flanking"
    };
    let support: Vec<u32> = g.iter().map(|a| sp.get(a).copied().unwrap_or(0)).collect();
    let lod = if second.is_finite() && best.0.is_finite() { best.0 - second } else { 0.0 };
    for (&b, &m) in &fo {
        *fl.entry(b).or_default() += m;
    }
    VariantCall {
        id: id.to_string(),
        unit: String::from_utf8_lossy(unit).to_string(),
        reference_copies: ref_copies,
        genotype: g,
        evidence: evidence.into(),
        support,
        reads: ReadsUsed { spanning: exact.len() as u32, flanking: (bounds.len() + foreign.len()) as u32, in_repeat: irr, foreign: foreign.len() as u32 },
        spanning_copies: sp,
        flanking_copies: fl,
        lod,
        ci: Some(ci),
    }
}

fn contig_name(h: &input::Header, c: &str) -> Option<String> {
    [format!("chr{c}"), c.to_string(), c.trim_start_matches("chr").to_string()].into_iter().find(|n| h.contigs.iter().any(|x| &x.name == n))
}

/// LOCI_STR_SPLIT=0 calls TBP as one GCA repeat only, as before
fn split_on() -> bool {
    std::env::var("LOCI_STR_SPLIT").map(|v| v != "0").unwrap_or(true)
}

/// loci whose repeat holds fixed interruptions: the stretches between them are called as repeats
/// of their own and the alleles added up. A read that holds one flank and reaches past an
/// interruption then measures its stretch exactly, where as one repeat it only gives a lower
/// bound (TBP, 1000G HG02575: the 38 allele in one spanning read, but in 5 reads from the right
/// flank to the CAACAGCAA interruption; 150 bp reads span few of the 34-40 GCA alleles).
/// The stretches of TBP alleles: (GCA)n ACAACAACA (GCA)n ACAGCAACA (GCA)n. FMR1 at its AGG
/// of the reference: (CGG)n AGG (CGG)n (1000G 200 trios: FMR1 175 -> 180 Mendel-exact; alleles
/// with a second AGG put it in a stretch as a mismatch, or their sum leaves the interval of the
/// whole repeat and the whole call stays)
/// locus, repeat start and end, structure, stretches
type Split = (&'static str, usize, usize, &'static str, &'static [(usize, usize)]);

const SPLIT: &[Split] = &[
    ("TBP", 170561906, 170562017, "(GCA)*ACAACAACA(GCA)*ACAGCAACA(GCA)*", &[(170561906, 170561918), (170561927, 170561951), (170561960, 170562017)]),
    ("FMR1", 147912050, 147912110, "(CGG)*AGG(CGG)*", &[(147912050, 147912080), (147912083, 147912110)]),
    // ATXN1 at the CAT interruptions of the reference, CTG CTG ATG CTG ATG in the TGC frame, and
    // ATXN2 at its CAA (GTT in the GCT frame); 1000G 200 trios Mendel-consistent: ATXN1 190 -> 194,
    // ATXN2 199 -> 200 (LOCI_STR_SPLIT_ATXN=0: as before)
    ("ATXN1", 16327633, 16327723, "(TGC)*TGATGCTGA(TGC)*", &[(16327633, 16327675), (16327684, 16327723)]),
    ("ATXN2", 111598949, 111599018, "(GCT)*GTT(GCT)*", &[(111598949, 111598976), (111598979, 111599018)]),
];

/// prior of a genotype under Hardy-Weinberg with equal allele frequencies: a/b has the two
/// orders of a/a, so log10 2 more (with a flat prior close calls fell to the homozygote: 1000G
/// HG02945 ATXN3 19/19 at lod 0.17, flanking reads up to 29, EH and the parents 19/31).
/// LOCI_STR_HET_PRIOR=0: flat, as before
fn het_prior() -> f64 {
    if std::env::var("LOCI_STR_HET_PRIOR").map(|v| v != "0").unwrap_or(true) { 2f64.log10() } else { 0.0 }
}

/// a read made only of the unit counts only when it lies in a proper pair (its mate placed
/// nearby): pure repeat reads with the mate elsewhere are placed at this locus by chance
/// (1000G HG02836 TCF4: 29 such reads, all with the mate on another place, alleles 11/22).
/// Single-end reads count as before. LOCI_STR_IRR_PAIRED=0: every such read, as before
fn irr_anchored() -> bool {
    std::env::var("LOCI_STR_IRR_PAIRED").map(|v| v != "0").unwrap_or(true)
}

fn split_atxn() -> bool {
    std::env::var("LOCI_STR_SPLIT_ATXN").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_SPLIT_FMR1=0 splits TBP only and gives the interval as the sum of the stretches, as
/// before; 1 also splits FMR1 and keeps the interval of the whole repeat inside the sum's
fn split_fmr1() -> bool {
    std::env::var("LOCI_STR_SPLIT_FMR1").map(|v| v != "0").unwrap_or(true)
}

fn split_locus(l: &catalog::Locus) -> Option<catalog::Locus> {
    if !split_on() || !pos_model() || l.repeats().count() != 1 {
        return None;
    }
    let (_, _, _, st, rg) = SPLIT.iter().find(|x| x.0 == l.id && x.1 == l.start && x.2 == l.end && match x.0 { "FMR1" => split_fmr1(), "ATXN1" | "ATXN2" => split_atxn(), _ => true })?;
    let regions: Vec<String> = rg.iter().map(|(a, b)| format!("\"{}:{a}-{b}\"", l.contig)).collect();
    let ids: Vec<String> = (1..=rg.len()).map(|i| format!("\"{}_{i}\"", l.id)).collect();
    let text = format!("[{{\"LocusId\":\"{}\",\"LocusStructure\":\"{st}\",\"ReferenceRegion\":[{}],\"VariantId\":[{}]}}]", l.id, regions.join(","), ids.join(","));
    catalog::parse(&text).ok()?.pop()
}

/// alleles and intervals of the stretches added up, in the pairing closest to `whole`
fn add_up(parts: &[(Vec<u32>, Vec<[u32; 2]>)], fixed: u32, whole: &[u32]) -> (Vec<u32>, Vec<[u32; 2]>) {
    let n = whole.len();
    let mut best: Option<(u32, Vec<u32>, Vec<[u32; 2]>)> = None;
    for flips in 0..(1u32 << (parts.len() - 1)) {
        let side = |k: usize, j: usize| if k > 0 && n == 2 && flips >> (k - 1) & 1 == 1 { 1 - j } else { j };
        let g: Vec<u32> = (0..n).map(|j| fixed + parts.iter().enumerate().map(|(k, p)| p.0[side(k, j)]).sum::<u32>()).collect();
        let ci: Vec<[u32; 2]> = (0..n).map(|j| {
            let c = |e: usize| fixed + parts.iter().enumerate().map(|(k, p)| p.1[side(k, j)][e]).sum::<u32>();
            [c(0), c(1)]
        }).collect();
        let mut o: Vec<usize> = (0..n).collect();
        o.sort_by_key(|&j| g[j]);
        let g: Vec<u32> = o.iter().map(|&j| g[j]).collect();
        let ci: Vec<[u32; 2]> = o.iter().map(|&j| ci[j]).collect();
        let cost: u32 = g.iter().zip(whole).map(|(a, b)| a.abs_diff(*b)).sum();
        if best.as_ref().is_none_or(|b| cost < b.0) {
            best = Some((cost, g, ci));
        }
        if n == 1 {
            break;
        }
    }
    let (_, g, ci) = best.unwrap();
    (g, ci)
}

/// the alleles of the stretches added up; which allele of one stretch lies with which of the
/// next is not in the reads that hold only one, so the pairing closest to the call of the whole
/// repeat is taken
fn split_call(l: &catalog::Locus, sub: &catalog::Locus, ev: &Evidence, ploidy: u8, dens: f64, variants: &mut [VariantCall]) {
    let parts = call_variants(sub, ev, ploidy, dens);
    let v = &mut variants[0];
    let n = v.genotype.len();
    if n == 0 || parts.iter().any(|p| p.genotype.len() != n || p.ci.as_ref().is_none_or(|c| c.len() != n)) {
        return;
    }
    let unit = l.repeats().next().map(|s| s.seq.len()).unwrap_or(1).max(1);
    let fixed = (sub.segments.iter().filter(|s| !s.repeat).map(|s| s.seq.len()).sum::<usize>() / unit) as u32;
    let ps: Vec<(Vec<u32>, Vec<[u32; 2]>)> = parts.iter().map(|p| (p.genotype.clone(), p.ci.clone().unwrap())).collect();
    let (g, ci) = add_up(&ps, fixed, &v.genotype);
    // a stretch can take a length no read shows (1000G HG04198: 9/25 GCA in the middle stretch,
    // 9 in all 37 reads that pass it); a sum outside the interval of the whole repeat keeps the
    // call of the whole repeat (1000G 200 trios: 4 lost instead of 10, 24 won)
    if let Some(w) = &v.ci {
        let lo = w.iter().map(|x| x[0]).min().unwrap_or(0);
        let hi = w.iter().map(|x| x[1]).max().unwrap_or(0);
        if g.iter().any(|&x| x < lo || x > hi) {
            runlog::decision("repeats_call", &v.id, &format!("{:?}", v.genotype), "sum of the stretches outside the interval of the whole repeat", json!({"sum": g, "stretches": parts.iter().map(|p| p.genotype.clone()).collect::<Vec<_>>()}));
            return;
        }
    }
    runlog::decision("repeats_call", &v.id, &format!("{g:?}"), "sum of the stretches between fixed interruptions", json!({"whole_repeat": v.genotype, "stretches": parts.iter().map(|p| p.genotype.clone()).collect::<Vec<_>>()}));
    // the interval spans that of the whole repeat as well: a stretch interval can be narrow
    // where the whole repeat is not (1000G FMR1, 200 trios: allele in the interval 3751 -> 3749
    // on the development set with the sum alone, 3752 with both)
    let ci = match (&v.ci, split_fmr1()) {
        (Some(w), true) if w.len() == ci.len() => ci.iter().zip(w).map(|(c, w)| [c[0].min(w[0]), c[1].max(w[1])]).collect(),
        _ => ci,
    };
    v.genotype = g;
    v.ci = Some(ci);
}

/// genotypes of the repeats of one locus
fn call_variants(l: &catalog::Locus, ev: &Evidence, ploidy: u8, dens: f64) -> Vec<VariantCall> {
    let mut variants = vec![];
    // the other repeats of the locus take room in the read at the length they show in this
    // sample (mean of their two alleles) rather than at reference length (1000G HG02856
    // CNBP: CA 18/23 against 18 in the reference). LOCI_STR_CTX_CALLED=0: reference length
    let nrep = l.repeats().count();
    let mut seg_len: Vec<Option<usize>> = vec![None; l.segments.len()];
    let mut seg_geno: Vec<Option<Vec<u32>>> = vec![None; l.segments.len()];
    if pos_model() && ctx_called() && nrep > 1 {
        for (k, s) in l.repeats().enumerate() {
            let rc = ((s.ref_end - s.ref_start) / s.seq.len().max(1)) as u32;
            let len = |x: &catalog::Segment| if x.repeat { x.ref_end - x.ref_start } else { x.seq.len() };
            let at = l.segments.iter().position(|x| std::ptr::eq(x, s)).unwrap_or(0);
            let left: usize = l.segments[..at].iter().map(len).sum();
            let right: usize = l.segments[at + 1..].iter().map(len).sum();
            let v = genotype_pos(&s.id, &s.seq, rc, &ev.exact[k], &ev.bounds[k], &ev.foreign[k], ev.irr[k], ploidy, ev.read_len, left.min(right), dens);
            if !v.genotype.is_empty() {
                let mean = v.genotype.iter().sum::<u32>() as f64 / v.genotype.len() as f64;
                seg_len[at] = Some((mean * s.seq.len() as f64).round() as usize);
                let mut g = v.genotype.clone();
                g.sort_unstable();
                seg_geno[at] = Some(g);
            }
        }
    }
    for (k, s) in l.repeats().enumerate() {
        let rc = ((s.ref_end - s.ref_start) / s.seq.len().max(1)) as u32;
        let v = if pos_model() {
            // the other parts of the locus at reference length on the nearer side take room
            // in the read (a read that holds one flank counts the parts it fully passes)
            let len = |x: &catalog::Segment| {
                let i = l.segments.iter().position(|y| std::ptr::eq(x, y)).unwrap_or(0);
                if x.repeat { seg_len[i].unwrap_or(x.ref_end - x.ref_start) } else { x.seq.len() }
            };
            let at = l.segments.iter().position(|x| std::ptr::eq(x, s)).unwrap_or(0);
            let left: usize = l.segments[..at].iter().map(len).sum();
            let right: usize = l.segments[at + 1..].iter().map(len).sum();
            let ctx = left.min(right);
            // the room on each allele: the other repeats at the shorter and at the longer of
            // their two lengths, which allele of this repeat lies with which tried both ways
            // (LOCI_STR_CTX_PHASE=0: the mean for both, as before)
            let side = |r: std::ops::Range<usize>, j: usize| -> usize {
                l.segments[r.clone()].iter().zip(r).map(|(x, i)| match (&seg_geno[i], x.repeat) {
                    (Some(g), true) if g.len() == 2 => g[j] as usize * x.seq.len(),
                    _ => len(x),
                }).sum()
            };
            let pair = if ctx_phase() && ploidy == 2 {
                let c: Vec<usize> = (0..2).map(|j| side(0..at, j).min(side(at + 1..l.segments.len(), j))).collect();
                if c[0] != c[1] { Some([c[0], c[1]]) } else { None }
            } else {
                None
            };
            genotype_pos_phased(&s.id, &s.seq, rc, &ev.exact[k], &ev.bounds[k], &ev.foreign[k], ev.irr[k], ploidy, ev.read_len, ctx, pair, dens)
        } else {
            genotype(&s.id, &s.seq, rc, &ev.exact[k], &ev.bounds[k], ev.irr[k], ploidy, dens, ev.read_len)
        };
        runlog::trace(&s.id, "repeat", json!({"spanning": v.spanning_copies, "flanking": v.flanking_copies, "in_repeat": ev.irr[k], "genotype": v.genotype}));
        if v.evidence != "spanning" {
            runlog::decision("repeats_call", &s.id, &format!("{:?}", v.genotype), "allele longer than the spanning reads show", json!({"evidence": v.evidence, "flanking": v.flanking_copies, "in_repeat": ev.irr[k]}));
        }
        variants.push(v);
    }
    variants
}

pub fn run(o: &Options) -> Result<RepeatsResult, crate::errors::Fail> {
    let (text, cat_name) = match o.catalog {
        Some(p) => (std::fs::read_to_string(p).map_err(|e| ("LO-E030", format!("catalog {p}: {e}")))?, p.to_string()),
        None => (catalog::BUILTIN.to_string(), "built-in GRCh38 (ExpansionHunter catalog)".to_string()),
    };
    let loci = catalog::parse(&text).map_err(|e| ("LO-E030", e))?;
    let h = input::header(o.input, Some(o.reference)).map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    let step = runlog::begin("repeats_reads");
    let mut names = vec![];
    let mut regions = vec![];
    for l in &loci {
        let n = contig_name(&h, &l.contig).ok_or_else(|| ("LO-E019", format!("{}: contig {} not in the input", l.id, l.contig)))?;
        regions.push(Region { contig: n.clone(), start: l.start.saturating_sub(WINDOW), end: l.end + WINDOW });
        names.push(n);
    }
    let mut per: Vec<Vec<Vec<u8>>> = vec![vec![]; loci.len()];
    let mut lone: Vec<Vec<bool>> = vec![vec![]; loci.len()];
    let anchored = irr_anchored();
    let mut dropped = 0u64;
    // reads of all loci in one pass; a read goes to every locus window it overlaps
    let rids: Vec<usize> = regions.iter().map(|rg| h.contigs.iter().position(|c| c.name == rg.contig).unwrap_or(usize::MAX)).collect();
    let seen = input::for_each_read_in(o.input, Some(o.reference), &regions, o.threads, |r| {
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 {
            dropped += 1;
            return;
        }
        use noodles::sam::alignment::record::cigar::op::Kind;
        let span: usize = r.cigar.iter().filter(|(k, _)| matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion)).map(|x| x.1).sum();
        for (i, rg) in regions.iter().enumerate() {
            if r.rid == rids[i] && r.pos < rg.end && r.pos + span.max(1) > rg.start {
                per[i].push(r.seq.to_ascii_uppercase());
                lone[i].push(anchored && r.flags & 0x1 != 0 && r.flags & 0x2 == 0);
            }
        }
    })
    .map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    step.end(json!({"records": seen, "dropped_secondary_supplementary_duplicate_qcfail": dropped, "reads_per_locus": per.iter().map(|v| v.len()).collect::<Vec<_>>()}));

    let step = runlog::begin("repeats_call");
    let mut refwins = vec![];
    for (l, n) in loci.iter().zip(&names) {
        let ws = l.start.saturating_sub(WINDOW);
        let w = input::fasta_region(o.reference, n, ws, l.end + WINDOW).map_err(|e| ("LO-E017", format!("{}: {e}", o.reference)))?;
        refwins.push((ws, w));
    }
    let evs: Vec<Evidence> = loci.iter().zip(&refwins).zip(&per).zip(&lone).map(|(((l, (ws, w)), r), o)| collect(l, w, *ws, r, o)).collect();
    // sex from the depth of the chrX loci against the autosomal ones, unless given
    let (sex, sex_from) = match o.sex {
        Some(s) => (s.to_string(), "given".to_string()),
        None => {
            // all reads of the locus windows; the reads holding a flank depend on the repeat
            // lengths (1000G, 299 samples: 57 wrong with flank reads, 2 with all reads)
            let all = sex_from_all_reads();
            let med = |x: bool| {
                let mut v: Vec<f64> = loci.iter().zip(&evs).zip(&per).filter(|((l, _), _)| (l.contig.trim_start_matches("chr") == "X") == x).map(|((_, e), r)| if all { r.len() as f64 } else { e.flank_reads as f64 }).collect();
                v.sort_by(f64::total_cmp);
                if v.is_empty() { 0.0 } else { v[v.len() / 2] }
            };
            let (x, a) = (med(true), med(false));
            let ratio = if a > 0.0 { x / a } else { 1.0 };
            // between one copy (0.5) and two (1.0) on a log scale: 0.7
            let cut = if all { 0.7 } else { 0.75 };
            // without reads there is no ratio: chrX or the autosomes are missing in the file
            let s = if sex_open() && (x < SEX_MIN_READS || a < SEX_MIN_READS) { "unknown" } else if ratio < cut { "male" } else { "female" };
            if all {
                runlog::decision("repeats_call", "sex", s, "reads of the chrX loci against the autosomal loci (male below 0.7)", json!({"x_median_reads": x, "autosomal_median_reads": a, "ratio": ratio}));
            } else {
                runlog::decision("repeats_call", "sex", s, "depth of the chrX loci against the autosomal loci (male below 0.75)", json!({"x_median_flank_reads": x, "autosomal_median_flank_reads": a, "ratio": ratio}));
            }
            (s.to_string(), format!("chrX depth ratio {ratio:.2}"))
        }
    };
    let mut out = vec![];
    for (li, (l, ev)) in loci.iter().zip(&evs).enumerate() {
        let c = l.contig.trim_start_matches("chr");
        let ploidy: u8 = if c == "Y" || (c == "X" && sex == "male") { 1 } else { 2 };
        // read starts per base and chromosome copy, from the reads that hold the left flank
        let dens = if ev.read_len > FLANK { ev.flank_reads as f64 / ploidy as f64 / (ev.read_len - FLANK) as f64 } else { 0.0 };
        let mut variants = call_variants(l, ev, ploidy, dens);
        if let Some(sub) = split_locus(l) {
            split_call(l, &sub, &collect(&sub, &refwins[li].1, refwins[li].0, &per[li], &lone[li]), ploidy, dens, &mut variants);
        }
        out.push(LocusCall { id: l.id.clone(), contig: l.contig.clone(), start: l.start, end: l.end, ploidy, flank_depth: ev.flank_reads, variants });
    }
    step.end(json!({"loci": out.len(), "without_reads": out.iter().filter(|l| l.variants.iter().all(|v| v.genotype.is_empty())).count()}));
    Ok(RepeatsResult { schema: "genome.loci-wgs.repeats.v1", tool: format!("loci-wgs {}", env!("CARGO_PKG_VERSION")), catalog: cat_name, sex, sex_from, loci: out })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeat_read_with_its_mate_elsewhere_is_left_out() {
        let l = catalog::parse(r#"[{"LocusId":"T","LocusStructure":"(CAG)*","ReferenceRegion":"1:1000-1030"}]"#).unwrap().pop().unwrap();
        let flank = |seed: u64| -> Vec<u8> { let mut x = seed; (0..100).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize % 4] }).collect() };
        let mut refwin = flank(1);
        refwin.extend(b"CAG".repeat(10));
        refwin.extend(flank(2));
        let read = b"CAG".repeat(50);
        let reads = vec![read.clone(), read];
        // one in a proper pair, one whose mate lies elsewhere
        assert_eq!(collect(&l, &refwin, 900, &reads, &[false, true]).irr, vec![1]);
        assert_eq!(collect(&l, &refwin, 900, &reads, &[]).irr, vec![2]);
    }

    #[test]
    fn close_call_is_not_pulled_to_the_homozygote() {
        // 1000G HG02945 ATXN3: 9 spanning reads of 19, flanking reads up to 29; the parents and
        // ExpansionHunter give 19/31. Flat prior: 19/19 at lod 0.17
        let exact = vec![19; 9];
        let fl = [(2, 3), (3, 1), (5, 2), (8, 2), (9, 2), (10, 2), (11, 1), (12, 2), (13, 2), (14, 1), (15, 1), (16, 3), (17, 3), (19, 1), (24, 1), (29, 1)];
        let bounds: Vec<u32> = fl.iter().flat_map(|&(b, n)| std::iter::repeat_n(b, n)).collect();
        let v = genotype_pos("ATXN3", b"GCT", 13, &exact, &bounds, &[], 0, 2, 150, 0, 24.0 / 2.0 / 130.0);
        assert_eq!(v.genotype[0], 19);
        assert!(v.genotype[1] >= 29, "{:?}", v.genotype);
    }

    #[test]
    fn tbp_stretches_add_up_to_the_whole_repeat() {
        // TBP split at its two fixed interruptions: 4 + 8 + 19 GCA and 6 in the interruptions
        // make the 37 of the reference
        let l = catalog::parse(catalog::BUILTIN).unwrap().into_iter().find(|l| l.id == "TBP").unwrap();
        let sub = split_locus(&l).unwrap();
        let rc: Vec<usize> = sub.repeats().map(|s| (s.ref_end - s.ref_start) / 3).collect();
        assert_eq!(rc, vec![4, 8, 19]);
        let fixed = sub.segments.iter().filter(|s| !s.repeat).map(|s| s.seq.len()).sum::<usize>() / 3;
        assert_eq!(rc.iter().sum::<usize>() + fixed, 37);
        // 1000G HG02575 (parents 33/34 and 37/38): as one repeat 34/34 from 7 spanning reads of
        // 34 and one of 38; the right stretch 15/19 from reads that hold the right flank and
        // the second interruption gives 34/38
        let ci = |a: u32, b: u32| vec![[a, a], [b, b]];
        let parts = vec![(vec![4, 4], ci(4, 4)), (vec![9, 9], ci(9, 9)), (vec![15, 19], ci(15, 19))];
        assert_eq!(add_up(&parts, 6, &[34, 34]).0, vec![34, 38]);
        // two stretches differ (1000G HG00450: 6/9 and 17/26): 36/42 or 33/45, the pairing
        // closest to the whole repeat (36/41) is taken
        let parts = vec![(vec![4, 4], ci(4, 4)), (vec![6, 9], ci(6, 9)), (vec![17, 26], ci(17, 26))];
        assert_eq!(add_up(&parts, 6, &[36, 41]).0, vec![36, 42]);
        assert_eq!(add_up(&parts, 6, &[34, 44]).0, vec![33, 45]);
        // FMR1 at the AGG of the reference: 10 + 9 CGG and the AGG make the 20 of the reference
        let f = catalog::parse(catalog::BUILTIN).unwrap().into_iter().find(|l| l.id == "FMR1").unwrap();
        let sub = split_locus(&f).unwrap();
        let rc: Vec<usize> = sub.repeats().map(|s| (s.ref_end - s.ref_start) / 3).collect();
        assert_eq!(rc, vec![10, 9]);
        assert_eq!((f.end - f.start) / 3, 20);
        // ATXN1 at its CAT interruptions: 14 + 13 TGC and 3 in the interruption make 30
        let a = catalog::parse(catalog::BUILTIN).unwrap().into_iter().find(|l| l.id == "ATXN1").unwrap();
        let rc: Vec<usize> = split_locus(&a).unwrap().repeats().map(|s| (s.ref_end - s.ref_start) / 3).collect();
        assert_eq!((rc, (a.end - a.start) / 3), (vec![14, 13], 30));
        let a = catalog::parse(catalog::BUILTIN).unwrap().into_iter().find(|l| l.id == "ATXN2").unwrap();
        let rc: Vec<usize> = split_locus(&a).unwrap().repeats().map(|s| (s.ref_end - s.ref_start) / 3).collect();
        assert_eq!((rc, (a.end - a.start) / 3), (vec![9, 13], 23));
    }

    #[test]
    fn read_ending_in_an_interruption_is_open() {
        // 1000G NA19780 CNBP: CAGG x7, CAGA, CAGG, CAGA, CAGG, CAGCC, CAGG x6, CAGA x8, CA x21.
        // A read ending in the interruption parses as CAGG done and the next repeats empty; the
        // trimmed read shows that the CAGG count is open (before: exact 9, 14, 7)
        let seg = |s: &str| catalog::Segment { seq: s.as_bytes().to_vec(), repeat: true, at_least_one: false, id: String::new(), ref_start: 0, ref_end: 0, rare: false };
        let segs = vec![seg("CAGG"), seg("CAGA"), seg("CA")];
        let want = [(format!("{}CAGACAGGCAGA", "CAGG".repeat(7)), (0, 9)), (format!("{}CAGACAGGCAGACAGGCAGCCCAGGCAGGCAGA", "CAGG".repeat(7)), (0, 14)), (format!("{}CAGACAGA", "CAGG".repeat(7)), (1, 2)), (format!("{}{}", "CAGG".repeat(12), "CAGA".repeat(6)), (1, 6))];
        for (tail, w) in want {
            let p = align::from_left(&segs, tail.as_bytes()).unwrap();
            assert_eq!(p.open, Some(2), "{tail}");
            assert_eq!(stable(&p, 2, |t| align::from_left(&segs, &tail.as_bytes()[..tail.len() - t]), 4, tail.len(), false), w, "{tail}");
        }
        // too short to cut: 2 CAGG and the read ends; before, 2 CAGG and 0 CAGA counted as exact
        let p = align::from_left(&segs, b"CAGGCAGG").unwrap();
        assert_eq!(stable(&p, p.open.unwrap(), |t| align::from_left(&segs, &b"CAGGCAGG"[..8 - t]), 4, 8, false), (0, 2));
    }

    #[test]
    fn partial_flank_that_fits_a_later_repeat() {
        // 1000G HG01993 CNBP: a read starting CAGACAGACAGA... fits the last 8 bases of the left
        // flank (GAGACAGA) with one mismatch; it is the CAGA repeat, not the flank
        let la = b"GGGGACAAAGTGAGACAGA";
        let head = format!("{}{}", "CAGA".repeat(5), "CA".repeat(20));
        assert!(partial_start(head.as_bytes(), la, &[b"CAGG"]).is_some());
        assert_eq!(partial_start(head.as_bytes(), la, &[b"CAGG", b"CAGA", b"CA"]), None);
    }

    #[test]
    fn interval_over_lengths_the_call_leaves_out() {
        // 1000G NA10846 C9ORF72: 24 spanning reads of 2 GGGGCC (one of 4), 20 flanking reads up
        // to 13; the father is 8/12. The interval of the second allele reaches past 8
        let mut exact = vec![2; 24];
        exact.push(4);
        let fl = [(3, 1), (4, 3), (6, 2), (7, 1), (8, 3), (9, 2), (10, 2), (11, 3), (12, 2), (13, 1)];
        let bounds: Vec<u32> = fl.iter().flat_map(|&(b, n)| std::iter::repeat_n(b, n)).collect();
        let v = genotype_pos("C9ORF72", b"GGGGCC", 2, &exact, &bounds, &[], 0, 2, 150, 0, 25.0 / 2.0 / 98.0);
        let ci = v.ci.unwrap();
        assert!(ci[1][1] >= 8, "{ci:?} {:?}", v.genotype);
    }

    #[test]
    fn room_taken_by_the_next_repeat_moves_the_call() {
        // reads of CNBP_CAGA from the right pass the CA repeat first: the bases it takes decide
        // which CAGA lengths spanning reads can show (1000G HG02615: 2 spanning reads of 7,
        // flanking reads up to 10, parents 7/11; the CA alleles are 15/23, not the 18 of the
        // reference). The genotype depends on that room, so it is taken at the called length
        let exact = vec![7, 7];
        let bounds = vec![2, 2, 4, 5, 5, 5, 6, 6, 6, 7, 7, 8, 10, 10];
        let dens = 30.0 / 2.0 / 130.0;
        let at = |ctx| genotype_pos("CNBP_CAGA", b"CAGA", 10, &exact, &bounds, &[], 0, 2, 150, ctx, dens).genotype;
        assert_eq!(at(36), vec![7, 7]);
        assert_eq!(at(46), vec![7, 13]);
    }

    #[test]
    fn room_per_allele_is_tried_both_ways() {
        // the same room on both alleles gives what genotype_pos gives; different room is
        // paired with the alleles both ways, so swapping it changes nothing
        let exact = vec![7, 7, 7, 9, 9];
        let bounds = vec![2, 4, 5, 6, 7, 8, 9, 9];
        let dens = 30.0 / 2.0 / 130.0;
        let one = genotype_pos("CNBP_CAGA", b"CAGA", 10, &exact, &bounds, &[], 0, 2, 150, 40, dens);
        let same = genotype_pos_phased("CNBP_CAGA", b"CAGA", 10, &exact, &bounds, &[], 0, 2, 150, 40, Some([40, 40]), dens);
        assert_eq!((one.genotype, one.lod), (same.genotype, same.lod));
        let ab = genotype_pos_phased("CNBP_CAGA", b"CAGA", 10, &exact, &bounds, &[], 0, 2, 150, 41, Some([36, 46]), dens);
        let ba = genotype_pos_phased("CNBP_CAGA", b"CAGA", 10, &exact, &bounds, &[], 0, 2, 150, 41, Some([46, 36]), dens);
        assert_eq!((ab.genotype, ab.lod, ab.ci), (ba.genotype, ba.lod, ba.ci));
    }

    #[test]
    fn a_flank_with_an_insertion_is_found_once() {
        // C9ORF72 left flank with one more C, as in the 6-copy allele of 1000G HG02838
        let la = b"GCCCGCCCCGACCACGCCCC";
        let read = b"TTGGGCCCGCCCCCGACCACGCCCCGGCCCCGGCCCCTAGCG";
        assert_eq!(find(read, la, FLANK_MISMATCHES), None);
        let e = find_edit_end(read, la, 1).unwrap();
        assert_eq!(&read[e..e + 6], b"GGCCCC");
        // a flank that repeats itself fits shifted by a unit: no anchor
        let aff2 = b"CCGCCGCCGCCGCCTGTGCA";
        let r2 = b"GCCGCCGCCGCCGCCGCCTGTGCGCCGCCGCCGCCGCCTGTGCAGCC";
        assert_eq!(find_edit_end(r2, aff2, 1), None);
        assert_eq!(find_edit_start(b"AAAGGCCCCTAGCGCGCGACTCCTGAGTTCAGAT", b"TAGCGCGCGACTCCTGAGTTCCAGA", 1), Some(9));
    }

    #[test]
    fn few_spanning_reads_leave_the_other_allele_open() {
        // FMR1, 4 spanning reads of 30 CGG and flanking reads up to 30: a heterozygote shows all 4
        // from one allele with chance 1/16, so 29 stays in the interval of the other allele
        let exact = vec![30; 4];
        let bounds: Vec<u32> = (5..=30).step_by(2).collect();
        let v = genotype_pos("FMR1", b"CGG", 30, &exact, &bounds, &[], 0, 2, 150, 0, 30.0 / 2.0 / 98.0);
        assert_eq!(v.genotype, vec![30, 30]);
        let ci = v.ci.unwrap();
        assert!(ci.iter().any(|c| c[0] <= 29), "{ci:?}");
    }

    #[test]
    fn interval_of_an_unspanned_allele_reaches_past_the_flanking_reads() {
        // 1000G HG02784 ATXN3: 14 spanning reads of 11, flanking reads up to 27; the daughter
        // shows at least 33 copies of this allele
        let exact = vec![11; 14];
        let bounds = [2, 2, 6, 10, 11, 14, 16, 17, 17, 17, 20, 21, 21, 27];
        let v = genotype_pos("ATXN3", b"GCT", 11, &exact, &bounds, &[], 0, 2, 150, 0, 14.0 / 93.0);
        let ci = v.ci.unwrap();
        assert!(ci[1][1] >= 33, "{ci:?} {:?}", v.genotype);
    }

    #[test]
    fn reads_of_another_motif_need_an_unspanned_allele() {
        // 1000G HG03006 RFC1: 17 spanning reads of 8 AAAAG; 3 flanking reads of AAAGG/AAGGG
        // (bounds 5 to 7) fit no spanning read: the interval leaves room for an unspanned allele
        let exact = vec![8; 17];
        let bounds = [2, 2, 3, 3, 3, 3, 3, 3, 5, 6, 6, 6, 7, 7];
        let without = genotype_pos("RFC1", b"AARRG", 11, &exact, &bounds, &[], 0, 2, 150, 0, 17.0 / 2.0 / 95.0);
        let with = genotype_pos("RFC1", b"AARRG", 11, &exact, &bounds, &[5, 6, 7], 0, 2, 150, 0, 17.0 / 2.0 / 95.0);
        assert_eq!(without.ci.unwrap()[1], [8, 8]);
        assert!(with.ci.unwrap()[1][1] > 8);
        assert_eq!(lev(b"AAAAGAAAAG", b"AAAGGAAAGG"), 2);
    }

    #[test]
    fn long_allele_from_flanking_reads() {
        // 1000G HG02764 TBP (mother 34/34): 5 spanning reads, the 34 allele in only one of them,
        // flanking reads up to 35 GCA; spanning reads first gave 32/32
        let exact = [32, 32, 32, 32, 34];
        let fl = [(2, 1), (3, 1), (4, 3), (6, 1), (8, 6), (10, 1), (12, 1), (14, 2), (15, 2), (16, 2), (17, 2), (19, 2), (20, 1), (21, 2), (23, 1), (24, 1), (25, 2), (26, 2), (27, 1), (28, 2), (29, 1), (30, 1), (31, 2), (32, 2), (33, 2), (35, 1)];
        let bounds: Vec<u32> = fl.iter().flat_map(|&(b, n)| std::iter::repeat_n(b, n)).collect();
        let dens = 31.0 / 2.0 / 130.0;
        let v = genotype_pos("TBP", b"GCA", 37, &exact, &bounds, &[], 0, 2, 150, 0, dens);
        assert_eq!(v.genotype, vec![32, 34]);
        assert!(v.ci.as_ref().is_some_and(|c| c[0][0] <= 32 && c[1][1] >= 34));
        assert_eq!(genotype("TBP", b"GCA", 37, &exact, &bounds, 0, 2, dens, 150).genotype, vec![32, 32]);
        // a noise allele with 2 of 30 spanning reads stays out (ATXN7)
        let mut e = vec![10; 26];
        e.extend([4, 4, 3, 5]);
        assert_eq!(genotype_pos("ATXN7", b"GCA", 10, &e, &[], &[], 0, 2, 150, 0, 0.12).genotype, vec![10, 10]);
    }
}
