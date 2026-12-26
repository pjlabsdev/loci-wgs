//! Repeat lengths at known loci (HTT, FMR1, C9orf72, ...): every read near a locus is placed by
//! its flanks. A read with both flanks spans the repeat and gives its exact length; a read with
//! one flank gives a lower bound; a read made only of the unit lies inside a repeat longer than a
//! read. Each repeat gets two alleles (one on chrX of men and on chrY) from these reads with a
//! model of stutter (the length changes PCR and sequencing add to a few reads).

pub mod align;
pub mod catalog;
pub mod ranges;

use crate::input::{self, Region, FLAG_DUP, FLAG_QCFAIL, FLAG_MATE_REVERSE, FLAG_MATE_UNMAPPED, FLAG_REVERSE, FLAG_SECONDARY, FLAG_SUPPL, FLAG_UNMAPPED};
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
/// bases around a mate and length of the run of units that make a place a home of a repeat (units
/// of the true homes 30 to 190 bases, of junk places at most 12, 1000G)
const HOME_AROUND: usize = 150;
const HOME_RUN: usize = 30;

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
    /// RFC1: reads per five-base unit they repeat, with at least MOTIF_READS reads each
    #[serde(skip_serializing_if = "Option::is_none")]
    pub motifs: Option<BTreeMap<String, u32>>,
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
    /// per allele whether its interval has no upper end: it reaches lengths no read can span, and
    /// from there on the reads look alike however long the allele is
    #[serde(skip_serializing_if = "Option::is_none")]
    pub open_end: Option<Vec<bool>>,
    /// lengths beside the genotype that several spanning reads show: more than one length per
    /// chromosome copy, as in a mosaic; copies -> reads
    #[serde(skip_serializing_if = "Option::is_none")]
    pub more: Option<BTreeMap<u32, u32>>,
    /// longest allele a read of this sample can span
    #[serde(skip)]
    pub span_max: u32,
    /// the interval before a lost allele is allowed for (LOST_ALLELE_READS)
    #[serde(skip)]
    pub call_ci: Vec<[u32; 2]>,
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

/// per base of the read the least edits of the whole anchor against a stretch that ends there:
/// the columns of the alignment as bit vectors (Myers 1999), one step per base for an anchor of
/// up to 64 bases. The table cell by cell was a fifth of a repeats run (callgrind, 1000G HG00189)
fn edit_ends(read: &[u8], anchor: &[u8]) -> Vec<u32> {
    let m = anchor.len();
    if m == 0 || m > 64 {
        return edit_ends_by_cell(read, anchor);
    }
    let mut eq = [0u64; 256];
    for (i, &b) in anchor.iter().enumerate() {
        eq[b as usize] |= 1 << i;
    }
    let (mut up, mut down, mut score) = (u64::MAX, 0u64, m as u32);
    let last = 1u64 << (m - 1);
    read.iter().map(|&c| {
        let x = eq[c as usize];
        let v = x | down;
        let h = (((x & up).wrapping_add(up)) ^ up) | x;
        let (plus, minus) = (down | !(h | up), up & h);
        if plus & last != 0 {
            score += 1;
        } else if minus & last != 0 {
            score -= 1;
        }
        // the anchor may start at any base: row 0 costs nothing
        let (plus, minus) = (plus << 1, minus << 1);
        up = minus | !(v | plus);
        down = plus & v;
        score
    }).collect()
}

fn edit_ends_by_cell(read: &[u8], anchor: &[u8]) -> Vec<u32> {
    let m = anchor.len();
    let mut col: Vec<u32> = (0..=m as u32).collect();
    read.iter().map(|&c| {
        let mut diag = col[0];
        col[0] = 0;
        for i in 1..=m {
            let up = col[i];
            col[i] = (diag + (anchor[i - 1] != c) as u32).min(col[i - 1] + 1).min(up + 1);
            diag = up;
        }
        col[m]
    }).collect()
}

/// end of the anchor in the read with at most `max` edits (substitutions, insertions,
/// deletions), the leftmost of the cheapest, if no other place fits nearly as well; for reads whose flank carries an indel, which the
/// search with mismatches misses (1000G HG02838 C9ORF72: the 6-copy allele has one more C in the
/// left flank, 11 reads that span it counted 1)
fn find_edit_end(read: &[u8], anchor: &[u8], max: u32) -> Option<usize> {
    let ends = edit_ends(read, anchor);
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
    (PARTIAL..ra.len()).rev().find(|&k| k <= tail.len() && tail[tail.len() - k..].iter().zip(&ra[..k]).filter(|(a, b)| a != b).count() <= 1 && units.iter().all(|u| align::in_repeat_within(u, &tail[tail.len() - k..], 1) > 1))
}

/// the read stretch starts with the last k bases of the left flank: k
fn partial_start(head: &[u8], la: &[u8], units: &[&[u8]]) -> Option<usize> {
    (PARTIAL..la.len()).rev().find(|&k| k <= head.len() && head[..k].iter().zip(&la[la.len() - k..]).filter(|(a, b)| a != b).count() <= 1 && units.iter().all(|u| align::in_repeat_within(u, &head[..k], 1) > 1))
}

/// LOCI_STR_PARTIAL=0 checks a partial flank only against the repeat next to it, as before (the
/// end of the CNBP left flank, GAGACAGA, fits the CAGA repeat behind the CAGG one)
fn partial_all_units() -> bool {
    std::env::var("LOCI_STR_PARTIAL").map(|v| v != "0").unwrap_or(true)
}

/// a read that fits the repeat from end to end: how many bases at its start and at its end fit the
/// flank better than the repeat, by at least 2 edits
fn ends_in_flanks(unit: &[u8], seq: &[u8], la: &[u8], ra: &[u8]) -> (Option<usize>, Option<usize>) {
    let whole = align::in_repeat(unit, seq) as usize;
    let differ = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
    let best = |cost: &dyn Fn(usize) -> usize| {
        let k = (PARTIAL..=la.len().min(ra.len()).min(seq.len())).rev().min_by_key(|&k| cost(k))?;
        (cost(k) + 2 <= whole).then_some(k)
    };
    (
        best(&|k| differ(&seq[..k], &la[la.len() - k..]) + align::in_repeat(unit, &seq[k..]) as usize),
        best(&|k| differ(&seq[seq.len() - k..], &ra[..k]) + align::in_repeat(unit, &seq[..seq.len() - k]) as usize),
    )
}

/// a read of 150 bases over 38 to 44 CGG holds less than FLANK bases of either flank, and the
/// FMR1 flanks fit the repeat with 8 to 12 edits: such reads counted as reads inside the repeat
/// and made the allele too long (1000G NA06984 FMR1 58; a read shows both ends and 43 copies, as in the child).
/// Now PARTIAL bases of a flank at an end of the read are enough. LOCI_STR_SHORT_FLANKS=0: as before
fn short_flanks() -> bool {
    std::env::var("LOCI_STR_SHORT_FLANKS").map(|v| v != "0").unwrap_or(true)
}

struct Evidence {
    exact: Vec<Vec<u32>>,
    bounds: Vec<Vec<u32>>,
    irr: Vec<u32>,
    /// of these, reads whose mate lies in the repeat too: the pair may come from elsewhere
    adrift: Vec<u32>,
    /// bounds of flanking reads that fit no spanning read (single-repeat loci)
    foreign: Vec<Vec<u32>>,
    flank_reads: u32,
    read_len: usize,
}

/// units of RFC1 read as such: the disease (CANVAS, recessive) depends on the unit, not on the
/// length alone. PATHOGENIC after Dominik et al. 2023 (Brain 146:5060); AAAGG only when very long
pub const RFC1_UNITS: [&str; 10] = ["AAAAG", "AAAGG", "AAGAG", "ACGGG", "AAAAC", "AAGGG", "ACAGG", "AGGGC", "AAGGC", "AGAGG"];
pub const RFC1_PATHOGENIC: [&str; 5] = ["AAGGG", "ACAGG", "AGGGC", "AAGGC", "AGAGG"];
/// units in a row that show the unit of a read
const MOTIF_RUN: usize = 5;
/// reads a unit needs: single reads come from errors
const MOTIF_READS: u32 = 2;

/// LOCI_STR_MOTIF=0: RFC1 by its length only, as before
fn motif_on() -> bool {
    std::env::var("LOCI_STR_MOTIF").map(|v| v != "0").unwrap_or(true)
}

/// the unit a read repeats most often in a row, in any phase and on either strand
fn motif_of(seq: &[u8]) -> Option<&'static str> {
    let k = 5;
    let mut best = (MOTIF_RUN - 1, None);
    let mut i = 0;
    while i + k * MOTIF_RUN <= seq.len() {
        // bases from i that repeat what stands one unit before
        let run = seq[i + k..].iter().zip(&seq[i..]).take_while(|(a, b)| a == b).count();
        let n = run / k + 1;
        if n > best.0 {
            let u = &seq[i..i + k];
            let turned = |x: &[u8]| (0..k).any(|r| (0..k).all(|j| x[(r + j) % k] == u[j]));
            let hit = RFC1_UNITS.iter().find(|m| turned(m.as_bytes()) || turned(&revcomp(m.as_bytes())));
            if hit.is_some() {
                best = (n, hit.copied());
            }
        }
        i += if n >= MOTIF_RUN { run + 1 } else { 1 };
    }
    best.1
}

fn motifs(reads: &[Vec<u8>]) -> BTreeMap<String, u32> {
    let mut m = BTreeMap::new();
    for u in reads.iter().filter_map(|r| motif_of(r)) {
        *m.entry(u.to_string()).or_insert(0) += 1;
    }
    m.retain(|_, n| *n >= MOTIF_READS);
    m
}

/// known haplotypes with an interruption the reference does not have: locus, the bases as read,
/// the same bases without it. ATXN7: (GCA)4 GCC CCA (GCA)n in a tenth of the samples of 1000
/// Genomes, and (GCA)n GCC (GCA)5 in a few. The GCC after the GCA in the catalog took the
/// interruption for the end of the repeat: part of the reads counted 2 copies, part 10
const INTERRUPTED: &[(&str, &[u8], &[u8])] = &[("ATXN7", b"GCAGCCCCAGCA", b"GCAGCAGCAGCA"), ("ATXN7", b"GCAGCCGCAGCA", b"GCAGCAGCAGCA")];
/// reads that must show the interruption before reads that end inside it are cut there
const INTERRUPTED_READS: usize = 3;

/// LOCI_STR_INTERRUPTED=0: such an interruption counts as mismatches, as before
fn interrupted_on() -> bool {
    std::env::var("LOCI_STR_INTERRUPTED").map(|v| v != "0").unwrap_or(true)
}

/// the reads with a known interruption written as the unit (same length, so the copies are those
/// of the whole repeat with it); reads that end inside it are cut before it. None: nothing to do
fn uninterrupted(id: &str, reads: &[Vec<u8>]) -> Option<Vec<Vec<u8>>> {
    let mut out: Option<Vec<Vec<u8>>> = None;
    for (_, from, to) in INTERRUPTED.iter().filter(|x| x.0 == id && interrupted_on()) {
        let next = without(out.as_deref().unwrap_or(reads), from, to);
        out = next.or(out);
    }
    out
}

fn without(reads: &[Vec<u8>], from: &[u8], to: &[u8]) -> Option<Vec<Vec<u8>>> {
    let at = |r: &[u8]| r.windows(from.len()).position(|w| w == from);
    if reads.iter().filter(|r| at(r).is_some()).count() < INTERRUPTED_READS {
        return None;
    }
    // bases both share at either end tell nothing
    let head = from.iter().zip(to).take_while(|(a, b)| a == b).count();
    let tail = from.iter().rev().zip(to.iter().rev()).take_while(|(a, b)| a == b).count();
    Some(reads.iter().map(|r| {
        let mut r = r.clone();
        while let Some(i) = at(&r) {
            r[i..i + to.len()].copy_from_slice(to);
        }
        if let Some(k) = (head + 1..from.len()).rev().find(|&k| r.ends_with(&from[..k])) {
            r.truncate(r.len() - (k - head));
        }
        if let Some(k) = (tail + 1..from.len()).rev().find(|&k| r.starts_with(&from[from.len() - k..])) {
            r.drain(..k - tail);
        }
        r
    }).collect())
}

fn collect(l: &catalog::Locus, refwin: &[u8], wstart: usize, reads: &[Vec<u8>], lone: &[bool], adrift: &[bool]) -> Evidence {
    let mut irr_adrift = vec![0u32; l.repeats().count()];
    let whole = uninterrupted(&l.id, reads);
    let reads = whole.as_deref().unwrap_or(reads);
    let nrep = l.repeats().count();
    let mut ev = Evidence { exact: vec![vec![]; nrep], bounds: vec![vec![]; nrep], irr: vec![0; nrep], adrift: vec![0; nrep], foreign: vec![vec![]; nrep], flank_reads: 0, read_len: 0 };
    // a single repeat: keep the stretches of spanning and flanking reads to compare them
    let keep = nrep == 1 && foreign_reads() && pos_model();
    let mut spans: Vec<Vec<u8>> = vec![];
    let mut flanks: Vec<(Vec<u8>, u32, bool)> = vec![];
    let la = &refwin[l.start - FLANK - wstart..l.start - wstart];
    let ra = &refwin[l.end - wstart..l.end + FLANK - wstart];
    // twice as much of each flank for reads that fit the repeat although they hold a whole flank
    // with more than FLANK_MISMATCHES (1000G HG03469 FMR1, 2 reads of 41 copies)
    let wide_l = &refwin[(l.start - wstart).saturating_sub(2 * FLANK)..l.start - wstart];
    let wide_r = &refwin[l.end - wstart..(l.end + 2 * FLANK - wstart).min(refwin.len())];
    let units: Vec<&Vec<u8>> = l.repeats().map(|s| &s.seq).collect();
    // the trimming check of flanking reads cuts whole units of the longest unit
    let umax = units.iter().map(|u| u.len()).max().unwrap_or(1);
    let all_units: Vec<&[u8]> = units.iter().map(|u| u.as_slice()).collect();
    // the repeat a whole read lies in, if any
    let irr_of = |seq: &[u8]| units.iter().position(|u| align::in_repeat_within(u, seq, (seq.len() / 12) as u32) as usize <= seq.len() / 12);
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
            // neither flank in full: both ends of the read may still lie in the flanks
            (None, None) if short_flanks() && !lone.get(ri).copied().unwrap_or(false) => {
                let (a, b) = match irr_of(seq) {
                    Some(k) => ends_in_flanks(units[k], seq, wide_l, wide_r),
                    None => (partial_start(seq, la, &all_units), partial_end(seq, ra, &all_units)),
                };
                match (a, b) {
                    (Some(a), Some(b)) if a + b < seq.len() => (Some(a), Some(seq.len() - b), 0, 0),
                    // one flank only, and a single repeat: the rest of the read has to be repeat,
                    // a read from elsewhere may hold 8 fitting bases by chance (1000G HG01251
                    // FMR1 35 became 46)
                    (Some(a), None) if nrep > 1 || irr_of(seq).is_some() => (Some(a), None, 0, PARTIAL),
                    (None, Some(b)) if nrep > 1 || irr_of(seq).is_some() => (None, Some(seq.len() - b), PARTIAL, 0),
                    _ => (None, None, 0, 0),
                }
            }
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
                if let Some(k) = irr_of(seq) {
                    if adrift.get(ri).copied().unwrap_or(false) { irr_adrift[k] += 1 } else { ev.irr[k] += 1 }
                }
            }
            _ => {}
        }
    }
    for ((n, a), kept) in ev.irr.iter_mut().zip(irr_adrift).zip(&mut ev.adrift) {
        if *n > 0 {
            *n += a;
            *kept = a;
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
        motifs: None,
        spanning_copies: sp,
        flanking_copies: fl,
        lod,
        ci: None,
        call_ci: vec![],
        open_end: None,
        more: None,
        span_max: 0,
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
            bound = if passed_bound() { p.copies[k].saturating_sub(1) } else { p.copies[k] };
        }
    }
    (open, bound)
}

/// a read that ends one or two units past a repeat, taken back to it by the trimming check, shows
/// all of its copies: the allele is at least as long. A bound counts as a shorter part of the
/// allele, so without this the allele read one unit too long (1000G HG03114/HG03116 CNBP: mother
/// 19/26, daughter 16/27 from two reads that showed 26). LOCI_STR_PASSED=0: as before
fn passed_bound() -> bool {
    std::env::var("LOCI_STR_PASSED").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_SHORT=0 keeps the passed copies of a flanking read too short for the trimming check,
/// as before
fn trim_short() -> bool {
    std::env::var("LOCI_STR_SHORT").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_BOUND_CAP=0: a long allele is expected to leave flanking reads with bounds up to its
/// own length, as before. No read shows them, so long alleles looked worse than they fit: 1000G
/// RFC1 with two alleles of 40-50 copies (no spanning read, 38 reads inside) read as 24/58
fn bound_cap() -> bool {
    std::env::var("LOCI_STR_BOUND_CAP").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_CI_BOTH=0: the interval of an allele holds the other allele at its call, as before
fn ci_both() -> bool {
    std::env::var("LOCI_STR_CI_BOTH").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_STR_SPAN_LIMIT=0: lengths are searched up to 3 past the longest read evidence, as before
fn span_limit() -> bool {
    std::env::var("LOCI_STR_SPAN_LIMIT").map(|v| v != "0").unwrap_or(true)
}

/// second allele with a single spanning read: taken when it explains the reads this much better
/// (log10) than any genotype of the allowed lengths. GC-rich and long alleles lose spanning reads,
/// so their number falls below the expected one and the length is not allowed (1000G HG02003
/// C9ORF72: 13 reads of 2 GGGGCC, one of 7 and flanking reads of 5 and 6; the call was 2/2).
/// Not for homopolymers, where one read of another length is slippage.
/// LOCI_STR_LONE=0: never, as before
const LONE_READ: f64 = 1.0;

fn lone_read() -> Option<f64> {
    std::env::var("LOCI_STR_LONE").map(|v| v != "0").unwrap_or(true).then_some(LONE_READ)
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

/// a homozygous call from 5 to 7 spanning reads keeps the other allele open as well when that is
/// at least about what one allele of this length should give. Reads of an allele are lost
/// together, so 0.5^n is too hopeful there: 1000G 200 trios, 6 of 113 families with such a call
/// did not fit, against 0.3 % of those with 12 reads and more. With fewer reads than one allele
/// should give (TBP, 35 GCA) the length itself keeps them few, and flanking reads speak for the
/// second allele. LOCI_STR_LOST_ALLELE=0: up to 4 reads, as before
const LOST_ALLELE_READS: u32 = 7;
const LOST_ALLELE_SHARE: f64 = 0.9;

fn lost_allele() -> bool {
    std::env::var("LOCI_STR_LOST_ALLELE").map(|v| v != "0").unwrap_or(true)
}

/// split repeats whose interval ends where that of the whole repeat does, if that is lower: the
/// upper ends of the stretches add up to far more than any read allows (HG002 TBP 36/37, as in
/// the assembly: 67 and 68). 1000G, 200 trios: TBP 1 family out of the interval as before, the
/// disease range open in 101 instead of 322 of 599 samples. Not for ATXN1 and FMR1, where 1 and
/// 2 more families fall out. LOCI_STR_SPLIT_UPPER=0: the higher end, as before
fn split_upper(id: &str) -> bool {
    matches!(id, "TBP" | "ATXN2") && std::env::var("LOCI_STR_SPLIT_UPPER").map(|v| v != "0").unwrap_or(true)
}

/// an interval that reaches lengths no read can span has no upper end. The number of reads inside
/// the repeat, which should tell the length there, runs low: the aligner puts many of them
/// elsewhere (HG002 RFC1: 115 AAAAG in the assembly, 14 such reads, interval 47-90).
/// LOCI_STR_OPEN_END=0: not marked, the number counts as the end, as before
fn open_end() -> bool {
    std::env::var("LOCI_STR_OPEN_END").map(|v| v != "0").unwrap_or(true)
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
    // a read holds the whole flank and loses its last PARTIAL bases: its bound ends there however
    // long the allele is (150 bp, 5 bp unit: 24)
    let past = if bound_cap() { (l as i64).min((r - f - p) / u as i64 + 1) } else { l as i64 };
    let bounds = if past > lo { (past - lo) as u32 } else { 0 };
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

/// chance that a read inside the repeat comes from elsewhere. Reads placed at other loci are
/// fetched by their mates (`by_mate`), so what is left at the locus is rarely foreign: with 5 % a
/// few such reads were put down to other places and truly long alleles read short (1000G HG02055
/// ATXN8OS 33/34, mother 14/77; with 1 % 34/71)
const IRR_ELSEWHERE: f64 = 0.01;
/// without the fetched mates
const IRR_ELSEWHERE_PLACED: f64 = 0.05;

fn irr_elsewhere() -> f64 {
    if mates_on() { IRR_ELSEWHERE } else { IRR_ELSEWHERE_PLACED }
}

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
    let elsewhere = irr_elsewhere();
    // chance of each read count under each length, worked out once per table (the search goes over
    // up to 36,000 pairs of lengths)
    struct Chances<'a> {
        pos: &'a [Positions],
        total: Vec<f64>,
        span: Vec<Vec<f64>>,
        bound: Vec<Vec<f64>>,
        foreign: Vec<Vec<f64>>,
    }
    let chances = |t: &'_ [Positions]| -> (Vec<f64>, [Vec<Vec<f64>>; 3]) {
        let ls = 0..=lmax;
        (
            ls.clone().map(|l| total_in(t, l)).collect(),
            [
                sp.keys().map(|&c| ls.clone().map(|l| n_span_in(t, c, l)).collect()).collect(),
                fl.keys().map(|&b| ls.clone().map(|l| n_bound_in(t, b, l)).collect()).collect(),
                // a read of another sequence comes only from an allele no read spans
                fo.keys().map(|&b| ls.clone().map(|l| if sp.contains_key(&l) { 0.0 } else { n_bound_in(t, b, l) }).collect()).collect(),
            ],
        )
    };
    fn with(pos: &[Positions], c: (Vec<f64>, [Vec<Vec<f64>>; 3])) -> Chances<'_> {
        let (total, [span, bound, foreign]) = c;
        Chances { pos, total, span, bound, foreign }
    }
    // allele i of g reads its chances from table ts[i]
    let ll_in = |g: &[u32], ts: [&Chances; 2]| -> f64 {
        let sum = |f: &dyn Fn(&Chances, usize) -> f64| -> f64 { g.iter().enumerate().map(|(i, &l)| f(ts[i], l as usize)).sum() };
        let tot: f64 = sum(&|t, l| t.total[l]);
        if tot <= 0.0 {
            return f64::NEG_INFINITY;
        }
        let k = |n: f64| ((1.0 - POS_NOISE) * n / tot + POS_NOISE / 100.0).log10();
        let mut s = 0.0;
        for (j, &m) in sp.values().enumerate() {
            s += m as f64 * k(sum(&|t, l| t.span[j][l]));
        }
        for (j, &m) in fl.values().enumerate() {
            s += m as f64 * k(sum(&|t, l| t.bound[j][l]));
        }
        for (j, &m) in fo.values().enumerate() {
            s += m as f64 * k(sum(&|t, l| t.foreign[j][l]));
        }
        if irr > 0 {
            // a read inside the repeat may come from the same unit elsewhere in the genome
            // (1000G: TCF4 with 9 such reads and clean spanning reads of 11 and 23 copies)
            let n: f64 = sum(&|t, l| t.pos[l].inside);
            s += irr as f64 * ((1.0 - elsewhere) * n / tot + elsewhere).log10();
        }
        s
    };
    let one = with(&pos, chances(&pos));
    let two = pair_tabs.as_ref().map(|[a, b]| [with(a, chances(a)), with(b, chances(b))]);
    let hp = het_prior();
    let ll = |g: &[u32]| -> f64 {
        let x = match &two {
            Some([a, b]) if g.len() == 2 => ll_in(g, [a, b]).max(ll_in(g, [b, a])),
            _ => ll_in(g, [&one, &one]),
        };
        if g.len() == 2 && g[0] != g[1] { x + hp } else { x }
    };
    let mut best: (f64, Vec<u32>) = (f64::NEG_INFINITY, vec![]);
    let mut second = f64::NEG_INFINITY;
    let mut near: Vec<(f64, [u32; 2])> = vec![];
    if !sp.is_empty() || !fl.is_empty() {
        for (i, &a) in allowed.iter().enumerate() {
            let gs: Vec<Vec<u32>> = if ploidy == 1 { vec![vec![a]] } else { allowed[i..].iter().map(|&b| vec![a, b]).collect() };
            for g in gs {
                let l = ll(&g);
                // the first best is often far off: kept while within reach of it, sorted out below
                if g.len() == 2 && l >= best.0 - 0.83 {
                    near.push((l, [g[0], g[1]]));
                }
                if l > best.0 {
                    second = best.0;
                    best = (l, g);
                } else if l > second {
                    second = l;
                }
            }
        }
    }
    let mut g = best.1;
    // two alleles no read spans: the reads inside the repeat give their joint length, not how it
    // divides. When equal lengths fit as well they are the call, and the interval holds the rest
    if ci_both() && irr > 0 && g.len() == 2 && !g.iter().any(|a| sp.contains_key(a)) {
        let even = near.iter().filter(|x| x.1[0] == x.1[1] && x.0 >= best.0 - 0.83).max_by(|x, y| x.0.total_cmp(&y.0));
        if let Some((_, p)) = even {
            g = p.to_vec();
        }
    }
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
    let hom = few_span() && g.len() == 2 && g[0] == g[1];
    let open = 0.83 + n_hom as f64 * 2f64.log10();
    let thr = if hom && 0.5f64.powi(n_hom as i32) >= 0.05 { open } else { 0.83 };
    let interval = |thr: f64| -> Vec<[u32; 2]> {
        (0..g.len())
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
            .collect()
    };
    let mut ci = interval(thr);
    // both alleles together: with two long alleles no read tells how the reads inside the repeat
    // divide between them, so one can be longer as far as the other is shorter
    if ci_both() && irr > 0 && ci.len() == 2 {
        for (_, p) in near.iter().filter(|x| x.0 >= best.0 - 0.83) {
            for i in 0..2 {
                ci[i] = [ci[i][0].min(p[i]), ci[i][1].max(p[i])];
            }
        }
    }
    // the interval of a lost allele is for the reader; which stretches of a split repeat add up
    // is still judged by the narrow one (1000G FMR1 30/30 became 21/31 with it)
    let call_ci = ci.clone();
    if hom && lost_allele() && thr < open && n_hom <= LOST_ALLELE_READS && n_hom as f64 >= LOST_ALLELE_SHARE * dens * pos[g[0] as usize].spanning {
        for (c, w) in ci.iter_mut().zip(interval(open)) {
            *c = [c[0].min(w[0]), c[1].max(w[1])];
        }
    }
    // a length seen in one read only, left out above. The interval of that allele keeps what it
    // was without it: one read alone does not make a length certain
    let mut call_ci = call_ci;
    if let (Some(lead), true) = (lone_read(), ploidy == 2 && u > 1 && g.len() == 2) {
        let mut top = (best.0 + lead, 0, 0);
        for (&b, _) in sp.iter().filter(|(b, n)| **n == 1 && !allowed.contains(b)) {
            for &a in &allowed {
                let l = ll(&[a.min(b), a.max(b)]);
                if l > top.0 {
                    top = (l, a, b);
                }
            }
        }
        let (l, a, b) = top;
        if l > best.0 + lead {
            // the old allele that stays, and with it the interval the new one takes over
            let k = if g[0].abs_diff(a) <= g[1].abs_diff(a) { 0 } else { 1 };
            let of_a: Vec<u32> = ci_over.iter().copied().filter(|&x| ll(&[x.min(b), x.max(b)]) >= l - 0.83).collect();
            let of_b: Vec<u32> = ci_over.iter().copied().filter(|&x| ll(&[a.min(x), a.max(x)]) >= l - 0.83).collect();
            let hull = |v: &[u32], at: u32| [v.first().copied().unwrap_or(at).min(at), v.last().copied().unwrap_or(at).max(at)];
            let (ia, ib) = (hull(&of_a, a), hull(&of_b, b));
            let both = |c: &[[u32; 2]]| {
                let w = [ib[0].min(c[1 - k][0]), ib[1].max(c[1 - k][1])];
                if a <= b { vec![ia, w] } else { vec![w, ia] }
            };
            (ci, call_ci) = (both(&ci), both(&call_ci));
            g = vec![a.min(b), a.max(b)];
            second = best.0;
            best.0 = l;
        }
    }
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
        motifs: None,
        spanning_copies: sp,
        flanking_copies: fl,
        lod,
        ci: Some(ci),
        call_ci,
        open_end: None,
        more: None,
        span_max: (r.saturating_sub(FLANK + PARTIAL) / u) as u32,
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

/// A read with a long allele fits a locus whose reference repeat is longer better than its own:
/// bwa places it there, its mate stays at the true locus (1000G HG02784 ATXN3 11/35: the reads
/// with 35 CAG lie at TCF4, 24 copies in the reference, and none of them was seen at ATXN3).
/// LOCI_STR_MATES=0 leaves these reads out, as before
fn mates_on() -> bool {
    std::env::var("LOCI_STR_MATES").map(|v| v != "0").unwrap_or(true)
}

/// Long alleles also land outside the catalog (RFC1: on chr2 and chr13, 17 reads per 1000G sample).
/// Where a read of a locus has its mate at a place whose reference holds the same unit, that place
/// is read too.
/// LOCI_STR_MATES_FAR=0: only the places of the catalog
fn mates_far() -> bool {
    std::env::var("LOCI_STR_MATES_FAR").map(|v| v != "0").unwrap_or(true)
}

/// Both reads of a pair made only of the unit: nothing tells where the pair comes from. Samples with a
/// long ATXN8OS allele have such pairs at TCF4, ATXN1, AR and TBP too, and CNBP has CAGG pairs (1000G,
/// 25 calls with both alleles spanned and such reads beside them). They count for a repeat only
/// when another read inside it has its mate in a flank. LOCI_STR_IRR_PAIRS=0: always, as before
fn irr_pairs() -> bool {
    std::env::var("LOCI_STR_IRR_PAIRS").map(|v| v != "0").unwrap_or(true)
}

/// reads whose mate starts inside the repeat and holds neither flank; `names`: read name, does the
/// mate start inside
fn adrift(l: &catalog::Locus, refwin: &[u8], wstart: usize, reads: &[Vec<u8>], names: &[(Vec<u8>, bool)]) -> Vec<bool> {
    let (la, ra) = (&refwin[l.start - FLANK - wstart..l.start - wstart], &refwin[l.end - wstart..l.end + FLANK - wstart]);
    let flanked = |s: &[u8]| find(s, la, FLANK_MISMATCHES).is_some() || find(s, ra, FLANK_MISMATCHES).is_some();
    names.iter().enumerate().map(|(i, (n, inside))| *inside && !names.iter().zip(reads).enumerate().any(|(j, (m, s))| j != i && m.0 == *n && flanked(s))).collect()
}

/// LOCI_STR_MORE=0: without the field `more`
fn more_on() -> bool {
    std::env::var("LOCI_STR_MORE").map(|v| v != "0").unwrap_or(true)
}

/// lengths a genotype of one or two alleles leaves out although at least 3 spanning reads and 10 %
/// show them, 2 or more copies from each allele and more than its stutter gives (below 1 %): 1000G
/// HG01891 AR 15/22 has 4 of 18 reads of 19. Homopolymers slip too much to tell
fn more_lengths(v: &VariantCall) -> Option<BTreeMap<u32, u32>> {
    if v.genotype.is_empty() || v.unit.len() < 2 {
        return None;
    }
    let all: u32 = v.spanning_copies.values().sum();
    let rates = stutter_rates(&v.id);
    let share = |c: u32, a: u32| rates.map_or_else(|| stutter(c, a), |r| stutter_with(c, a, r));
    let m: BTreeMap<u32, u32> = v.spanning_copies.iter().map(|(&c, &n)| (c, n)).filter(|&(c, n)| {
        let slipped: f64 = v.genotype.iter().map(|&a| share(c, a)).fold(0.0, f64::max) * all as f64;
        n >= 3 && n * 10 >= all && v.genotype.iter().all(|&a| a.abs_diff(c) >= 2) && 1.0 - poisson_cdf(n - 1, slipped) < 0.01
    }).collect();
    (!m.is_empty()).then_some(m)
}

/// is a mapped read at the locus one whose mate should hold the repeat? it stands within an insert
/// length and points to it
fn faces(l: &catalog::Locus, pos: usize, len: usize, forward: bool) -> bool {
    if forward { pos < l.end && pos + WINDOW > l.start } else { pos + len > l.start && pos < l.end + WINDOW }
}

/// the loci a read belongs to by its mate alone, with its sequence on the forward strand there
fn by_mate(r: &input::Read, loci: &[catalog::Locus], regions: &[Region], rids: &[usize]) -> Vec<(usize, Vec<u8>)> {
    let Some((mrid, mpos)) = r.mate else { return vec![] };
    if r.flags & 0x1 == 0 || r.flags & FLAG_MATE_UNMAPPED != 0 {
        return vec![];
    }
    let fwd = r.flags & FLAG_MATE_REVERSE == 0;
    (0..loci.len()).filter(|&i| {
        let rg = &regions[i];
        let away = r.flags & FLAG_UNMAPPED != 0 || r.rid != mrid || r.pos >= rg.end || r.pos + r.seq.len() <= rg.start;
        mrid == rids[i] && away && faces(&loci[i], mpos, r.seq.len(), fwd)
    }).map(|i| {
        // the two reads of a pair face each other
        let seq = r.seq.to_ascii_uppercase();
        (i, if fwd != (r.flags & FLAG_REVERSE != 0) { revcomp(&seq) } else { seq })
    }).collect()
}

/// (locus, reference id, position) of the mate of a well placed read that faces a repeat, when the
/// mate is mapped outside every locus window
fn far_mate(r: &input::Read, loci: &[catalog::Locus], regions: &[Region], rids: &[usize]) -> Option<(usize, usize, usize)> {
    let (mrid, mpos) = r.mate?;
    if r.flags & 0x1 == 0 || r.flags & (FLAG_UNMAPPED | FLAG_MATE_UNMAPPED) != 0 || r.mapq < 20 {
        return None;
    }
    let i = (0..loci.len()).find(|&i| r.rid == rids[i] && faces(&loci[i], r.pos, r.seq.len(), r.flags & FLAG_REVERSE == 0))?;
    let inside = regions.iter().zip(rids).any(|(rg, id)| *id == mrid && mpos < rg.end && mpos + r.seq.len() > rg.start);
    (!inside).then_some((i, mrid, mpos))
}

/// longest run of whole units in a stretch, in bases
fn unit_run(seq: &[u8], unit: &[u8]) -> usize {
    let (u, mut best) = (unit.len(), 0);
    for phase in 0..u.min(seq.len()) {
        let mut run = 0;
        for w in seq[phase..].chunks_exact(u) {
            run = if w.iter().zip(unit).all(|(b, c)| catalog::fits(*c, *b)) { run + u } else { 0 };
            best = best.max(run);
        }
    }
    best
}

/// the places where the mates of a locus lie and the reference holds the unit of its repeat, by
/// position. The check of the reference keeps out places that only collect junk: chr2:32.9 Mb
/// holds the poly-G reads of the whole genome (100 MB in a 30x CRAM) and mates of 23 loci
fn homes(mut away: Vec<(usize, usize, usize)>, loci: &[catalog::Locus], h: &input::Header, reference: &str) -> std::io::Result<Vec<(usize, usize, usize)>> {
    away.sort_unstable();
    let mut at: Vec<(usize, usize, usize, usize)> = vec![];
    for (i, rid, pos) in away {
        match at.last_mut() {
            Some(g) if g.0 == i && g.1 == rid && pos <= g.3 + 1000 => g.3 = pos,
            _ => at.push((i, rid, pos, pos)),
        }
    }
    // the reference may lack contigs of the input, such as the alternative ones, when it is another
    // build of GRCh38 than the reads were aligned to (1000G CRAMs with hs38d1: 7 of 599 samples
    // have mates there); no place on them can be checked, nor its reads decoded
    let known = if at.is_empty() { Default::default() } else { input::fasta_contigs(reference)? };
    let mut absent = std::collections::BTreeSet::new();
    let mut good = vec![];
    let fasta = input::Fasta::open(reference)?;
    for (i, rid, a, b) in at {
        let c = &h.contigs[rid];
        if known.get(&c.name) != Some(&c.len) {
            absent.insert(c.name.as_str());
            continue;
        }
        let (s, e) = (a.saturating_sub(HOME_AROUND), (b + 2 * HOME_AROUND).min(c.len));
        if s >= e {
            continue;
        }
        let w = fasta.region(&c.name, s, e)?;
        let back = revcomp(&w);
        if loci[i].repeats().any(|r| r.seq.len() > 1 && unit_run(&w, &r.seq).max(unit_run(&back, &r.seq)) >= HOME_RUN) {
            good.push((rid, a, b + 1));
        }
    }
    if !absent.is_empty() {
        runlog::decision("repeats_reads", "homes", "left out", "mates of reads at a locus lie on contigs the reference does not have", json!({"contigs": absent}));
    }
    good.sort_unstable();
    let mut out: Vec<(usize, usize, usize)> = vec![];
    for (rid, a, b) in good {
        match out.last_mut() {
            Some(o) if o.0 == rid && a <= o.2 => o.2 = o.2.max(b),
            _ => out.push((rid, a, b)),
        }
    }
    Ok(out)
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => *x }).collect()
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
    if v.ci.is_some() {
        let w = &v.call_ci;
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
        (Some(w), true) if w.len() == ci.len() => {
            let upper = split_upper(&v.id);
            ci.iter().zip(w).zip(&g).map(|((c, w), &g)| [c[0].min(w[0]), if upper { c[1].min(w[1]).max(g) } else { c[1].max(w[1]) }]).collect()
        }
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
            let call = |irr: u32| genotype_pos_phased(&s.id, &s.seq, rc, &ev.exact[k], &ev.bounds[k], &ev.foreign[k], irr, ploidy, ev.read_len, ctx, pair, dens);
            let mut v = call(ev.irr[k]);
            if ev.adrift[k] > 0 {
                // the interval reaches down to the length without the pairs of unknown origin
                // (1000G HG02895 TCF4: 21 reads with a mate in a flank, 40 without)
                let w = call(ev.irr[k] - ev.adrift[k]);
                let down = |a: &mut [[u32; 2]], b: &[[u32; 2]]| a.iter_mut().zip(b).for_each(|(x, y)| x[0] = x[0].min(y[0]));
                if let (Some(a), Some(b)) = (&mut v.ci, &w.ci) {
                    down(a, b);
                }
                down(&mut v.call_ci, &w.call_ci);
            }
            v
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
    // the name of each read and whether its mate starts inside the repeat
    let mut mate_in: Vec<Vec<(Vec<u8>, bool)>> = vec![vec![]; loci.len()];
    let pairs = irr_pairs();
    let inside = |i: usize, r: &input::Read| (r.name.clone(), pairs && r.mate.is_some_and(|(_, m)| m + FLANK >= loci[i].start && m < loci[i].end));
    let anchored = irr_anchored();
    let mut dropped = 0u64;
    let mates = mates_on();
    let far = mates && mates_far();
    let mut away = vec![];
    let mut rescued = vec![0usize; loci.len()];
    // reads of all loci in one pass; a read goes to every locus window it overlaps
    let rids: Vec<usize> = regions.iter().map(|rg| h.contigs.iter().position(|c| c.name == rg.contig).unwrap_or(usize::MAX)).collect();
    let seen = input::reads_in(o.input, Some(o.reference), &regions, input::Take { mates, quals: false }, o.threads, |r| {
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 {
            dropped += 1;
            return;
        }
        // a read placed elsewhere (or not at all) whose mate stands at a locus and faces its repeat
        if mates {
            for (i, seq) in by_mate(&r, &loci, &regions, &rids) {
                per[i].push(seq);
                mate_in[i].push(inside(i, &r));
                lone[i].push(false);
                rescued[i] += 1;
            }
            if far {
                if let Some(t) = far_mate(&r, &loci, &regions, &rids) {
                    away.push(t);
                }
            }
        }
        if r.flags & FLAG_UNMAPPED != 0 {
            return;
        }
        use noodles::sam::alignment::record::cigar::op::Kind;
        let span: usize = r.cigar.iter().filter(|(k, _)| matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion)).map(|x| x.1).sum();
        for (i, rg) in regions.iter().enumerate() {
            if r.rid == rids[i] && r.pos < rg.end && r.pos + span.max(1) > rg.start {
                per[i].push(r.seq.to_ascii_uppercase());
                mate_in[i].push(inside(i, &r));
                lone[i].push(anchored && r.flags & 0x1 != 0 && r.flags & 0x2 == 0);
            }
        }
    })
    .map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    // the places outside the catalog with the mates of reads at a locus
    let homes = homes(away, &loci, &h, o.reference).map_err(|e| ("LO-E017", format!("{}: {e}", o.reference)))?;
    let mut far_seen = 0;
    if !homes.is_empty() {
        let at: Vec<Region> = homes.iter().map(|x| Region { contig: h.contigs[x.0].name.clone(), start: x.1, end: x.2 }).collect();
        runlog::decision("repeats_reads", "homes", &at.iter().map(|x| format!("{}:{}-{}", x.contig, x.start + 1, x.end)).collect::<Vec<_>>().join(" "), "mates of reads at a locus lie there and the reference holds its unit", json!({"places": at.len()}));
        far_seen = input::reads_in(o.input, Some(o.reference), &at, input::Take { mates: true, quals: false }, o.threads, |r| {
            if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 {
                dropped += 1;
                return;
            }
            for (i, seq) in by_mate(&r, &loci, &regions, &rids) {
                per[i].push(seq);
                mate_in[i].push(inside(i, &r));
                lone[i].push(false);
                rescued[i] += 1;
            }
        })
        .map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    }
    step.end(json!({"records": seen + far_seen, "dropped_secondary_supplementary_duplicate_qcfail": dropped, "reads_per_locus": per.iter().map(|v| v.len()).collect::<Vec<_>>(), "reads_by_mate_per_locus": rescued}));

    let step = runlog::begin("repeats_call");
    let no_ref = |e| ("LO-E017", format!("{}: {e}", o.reference));
    let fasta = input::Fasta::open(o.reference).map_err(no_ref)?;
    let mut refwins = vec![];
    for (l, n) in loci.iter().zip(&names) {
        let ws = l.start.saturating_sub(WINDOW);
        let w = fasta.region(n, ws, l.end + WINDOW).map_err(no_ref)?;
        refwins.push((ws, w));
    }
    let adrift: Vec<Vec<bool>> = loci.iter().zip(&refwins).zip(&per).zip(&mate_in).map(|(((l, (ws, w)), r), m)| adrift(l, w, *ws, r, m)).collect();
    let evs: Vec<Evidence> = loci.iter().zip(&refwins).zip(&per).zip(&lone).zip(&adrift).map(|((((l, (ws, w)), r), o), a)| collect(l, w, *ws, r, o, a)).collect();
    // sex from the depth of the chrX loci against the autosomal ones, unless given
    let (sex, sex_from) = match o.sex {
        Some(s) => (s.to_string(), "given".to_string()),
        None => {
            // all reads of the locus windows; the reads holding a flank depend on the repeat
            // lengths (1000G, 299 samples: 57 wrong with flank reads, 2 with all reads)
            let all = sex_from_all_reads();
            let med = |x: bool| {
                let mut v: Vec<f64> = loci.iter().zip(&evs).zip(&per).zip(&rescued).filter(|(((l, _), _), _)| (l.contig.trim_start_matches("chr") == "X") == x).map(|(((_, e), r), u)| if all { (r.len() - u) as f64 } else { e.flank_reads as f64 }).collect();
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
            split_call(l, &sub, &collect(&sub, &refwins[li].1, refwins[li].0, &per[li], &lone[li], &adrift[li]), ploidy, dens, &mut variants);
        }
        if open_end() {
            for v in &mut variants {
                let top = v.span_max;
                v.open_end = v.ci.as_ref().map(|c| c.iter().map(|x| x[1] > top).collect::<Vec<_>>()).filter(|o| o.contains(&true));
            }
        }
        if more_on() {
            for v in &mut variants {
                v.more = more_lengths(v);
            }
        }
        if l.id == "RFC1" && variants.len() == 1 && motif_on() {
            variants[0].motifs = Some(motifs(&per[li]));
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
    fn the_unit_of_an_rfc1_read() {
        let r = |u: &str, n: usize| format!("TCAGG{}TTGCA", u.repeat(n)).into_bytes();
        assert_eq!(motif_of(&r("AAAAG", 11)), Some("AAAAG"));
        assert_eq!(motif_of(&r("AAGGG", 8)), Some("AAGGG"));
        // the other strand, and a phase of its own
        assert_eq!(motif_of(&r("CCCTT", 8)), Some("AAGGG"));
        assert_eq!(motif_of(&r("GGCAG", 8)), Some("AGGGC"));
        assert_eq!(motif_of(&r("GGACA", 8)), Some("ACAGG"));
        assert_eq!(motif_of(&r("AAGGG", 4)), None);
        assert_eq!(motif_of(&b"A".repeat(60)), None);
        // one read is not enough
        let m = motifs(&[r("AAAAG", 11), r("AAAAG", 9), r("AAGGG", 8)]);
        assert_eq!(m.into_iter().collect::<Vec<_>>(), [("AAAAG".to_string(), 2)]);
    }

    #[test]
    fn an_interruption_counts_as_the_unit() {
        // ATXN7 of 1000G HG01956: (GCA)4 GCC CCA (GCA)5 GCC, read whole and ending inside
        let whole = b"CGCCCGGCAGCAGCAGCAGCCCCAGCAGCAGCAGCAGCAGCCGCC".to_vec();
        let inside = b"CGCCCGGCAGCAGCAGCAGCCCC".to_vec();
        let from_inside = b"CCCCAGCAGCAGCAGCAGCAGCCGCC".to_vec();
        let plain = b"CGCCCGGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCCGCC".to_vec();
        let reads = vec![whole.clone(), whole.clone(), whole, inside, from_inside, plain.clone()];
        let r = uninterrupted("ATXN7", &reads).unwrap();
        assert_eq!(r[0], b"CGCCCGGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCCGCC");
        assert_eq!(r[3], b"CGCCCGGCAGCAGCAGCAGC");
        assert_eq!(r[4], b"CAGCAGCAGCAGCAGCAGCCGCC");
        assert_eq!(r[5], plain);
        // two reads can be errors; other loci are left alone
        assert!(uninterrupted("ATXN7", &reads[1..3]).is_none());
        assert!(uninterrupted("HTT", &reads).is_none());
    }

    #[test]
    fn a_read_placed_at_another_locus_counts_where_its_mate_stands() {
        // as ATXN3 and TCF4 in 1000G HG02784: the long CAG allele of one lies at the other
        let loci = catalog::parse(r#"[{"LocusId":"A","LocusStructure":"(CAG)*","ReferenceRegion":"1:5000-5030"},{"LocusId":"B","LocusStructure":"(CTG)*","ReferenceRegion":"2:9000-9072"}]"#).unwrap();
        let regions: Vec<Region> = loci.iter().map(|l| Region { contig: l.contig.clone(), start: l.start - WINDOW, end: l.end + WINDOW }).collect();
        let read = |flags: u16, rid: usize, pos: usize, mate: Option<(usize, usize)>| input::Read { rid, flags, mate, mapq: 60, pos, cigar: vec![], seq: b"CTGCTGA".to_vec(), qual: vec![30; 7], name: vec![] };
        // mate on the forward strand left of A: the read faces it, so it is the reverse strand
        assert_eq!(by_mate(&read(0x1, 1, 9000, Some((0, 4800))), &loci, &regions, &[0, 1]), vec![(0, b"TCAGCAG".to_vec())]);
        assert_eq!(by_mate(&read(0x1 | FLAG_REVERSE, 1, 9000, Some((0, 4800))), &loci, &regions, &[0, 1]), vec![(0, b"CTGCTGA".to_vec())]);
        // the mate points away from the repeat, the read stands at the locus, or has no mate
        assert!(by_mate(&read(0x1 | FLAG_MATE_REVERSE, 1, 9000, Some((0, 4800))), &loci, &regions, &[0, 1]).is_empty());
        assert!(by_mate(&read(0x1, 0, 5000, Some((0, 4800))), &loci, &regions, &[0, 1]).is_empty());
        assert!(by_mate(&read(0x1 | FLAG_MATE_UNMAPPED, 1, 9000, Some((0, 4800))), &loci, &regions, &[0, 1]).is_empty());
        // the mate of a read at A lies outside the catalog
        assert_eq!(far_mate(&read(0x1, 0, 4800, Some((1, 500_000))), &loci, &regions, &[0, 1]), Some((0, 1, 500_000)));
        assert_eq!(far_mate(&read(0x1, 0, 4800, Some((1, 9000))), &loci, &regions, &[0, 1]), None);
    }

    #[test]
    fn two_long_alleles_are_not_read_as_one_short_and_one_longer() {
        // 1000G HG01199 RFC1, parents 9/36 and 10/43: no spanning read, 38 reads inside, bounds
        // up to the 24 copies a read can show beside its flank; read as 24/58 before
        let bounds: Vec<u32> = (2..=24).flat_map(|b| [b, b]).collect();
        let v = genotype_pos("RFC1", b"AARRG", 11, &[], &bounds, &[], 38, 2, 150, 0, 0.1);
        assert_eq!(v.genotype[0], v.genotype[1]);
        assert!(v.genotype[0] > 35, "{:?}", v.genotype);
        // how the length divides stays open
        let ci = v.ci.unwrap();
        assert!(ci[0][0] < 36 && ci[1][1] > v.genotype[1] + 20, "{ci:?}");
        // no bound beyond what a read can show is expected, however long the allele
        assert_eq!(positions(60, 5, 150).bounds, positions(600, 5, 150).bounds);
    }

    #[test]
    fn a_home_holds_the_unit_in_the_reference() {
        let r = b"ACGTTCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGTTACG";
        assert_eq!(unit_run(r, b"CAG"), 33);
        assert_eq!(unit_run(&revcomp(r), b"CTG"), 33);
        assert_eq!(unit_run(b"AAAAGAAGGGAAAGGT", b"AARRG"), 15);
        assert!(unit_run(b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG", b"CAG") < HOME_RUN);
    }

    #[test]
    fn a_read_with_short_ends_of_both_flanks_spans_the_repeat() {
        // FMR1: the flanks look like the repeat, so this read of 150 bases (1000G NA06984) counted
        // as one inside a repeat longer than a read
        let l = catalog::parse(r#"[{"LocusId":"T","LocusStructure":"(CGG)*","ReferenceRegion":"1:1000-1030"}]"#).unwrap().pop().unwrap();
        let mut refwin = b"GCCGGCGGCTCGACTTCGCACTGCGACTGCTTGCAGCTGGCGTAGCCAGTACGATGCCACGGCGCTGCCAGGGGGCGTGCGGCAGCG".to_vec();
        let left = refwin.len();
        refwin.extend(b"CGG".repeat(10));
        refwin.extend(b"CTGGGCCTCGAGCGCCCGCAGCCCACCTCTCGGGGGCGGGCTCCC");
        let read = |start: &[u8], n: usize, end: &[u8]| [start, &b"CGG".repeat(n)[..], end].concat();
        let ev = collect(&l, &refwin, 1000 - left, &[read(b"GCGTGCGGCAGCG", 43, b"CTGGGCCT")], &[], &[]);
        assert_eq!((ev.exact[0].clone(), ev.irr[0]), (vec![43], 0));
        // a whole flank with three errors (HG03469)
        let ev = collect(&l, &refwin, 1000 - left, &[read(b"CCGGCCGGGGGCGTGCGGCCGCG", 42, b"C")], &[], &[]);
        assert_eq!((ev.exact[0].len(), ev.bounds[0].len(), ev.irr[0]), (0, 1, 0));
        assert!((39..=42).contains(&ev.bounds[0][0]), "{:?}", ev.bounds);
        // only repeat stays a read inside it
        assert_eq!(collect(&l, &refwin, 1000 - left, &[read(b"", 50, b"")], &[], &[]).irr, vec![1]);
    }

    #[test]
    fn a_pair_made_only_of_the_unit_needs_a_read_with_an_anchored_mate() {
        // 1000G HG02054 TCF4: 51 such reads, none with a mate in a flank; called 15/267 instead of 15/21
        let l = catalog::parse(r#"[{"LocusId":"T","LocusStructure":"(CAG)*","ReferenceRegion":"1:1000-1030"}]"#).unwrap().pop().unwrap();
        let flank = |seed: u64| -> Vec<u8> { let mut x = seed; (0..100).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize % 4] }).collect() };
        let refwin = [flank(1), b"CAG".repeat(10), flank(2)].concat();
        let pure = b"CAG".repeat(50);
        let edge = [&b"CAG".repeat(30)[..], &flank(2)[..60]].concat();
        // a pair of two such reads, a third one whose mate starts inside but holds the flank
        let reads = vec![pure.clone(), pure.clone(), pure.clone(), edge];
        let names = [("a", true), ("a", true), ("b", true), ("b", true)].map(|(n, i)| (n.as_bytes().to_vec(), i));
        let a = adrift(&l, &refwin, 900, &reads, &names);
        assert_eq!(a[..3], [true, true, false]);
        assert_eq!(collect(&l, &refwin, 900, &reads[..2], &[], &a[..2]).irr, vec![0]);
        let ev = collect(&l, &refwin, 900, &reads, &[], &a);
        assert_eq!((ev.irr, ev.adrift), (vec![3], vec![2]));
    }

    #[test]
    fn a_third_length_is_named() {
        let of = |id: &str, exact: &[u32]| {
            let v = genotype_pos(id, b"GCA", 20, exact, &[], &[], 0, 2, 150, 0, 0.1);
            (v.genotype.clone(), more_lengths(&v))
        };
        let mut r = vec![15; 7];
        r.extend([22; 7]);
        r.extend([19; 4]);
        assert_eq!(of("AR", &r), (vec![15, 22], Some([(19, 4)].into())));
        assert_eq!(of("AR", &r[..16]), (vec![15, 22], None));
        // reads two copies short are stutter at TCF4
        let mut r = vec![11; 10];
        r.extend([25; 10]);
        r.extend([23; 3]);
        assert_eq!(of("TCF4", &r).1, None);
    }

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
        assert_eq!(collect(&l, &refwin, 900, &reads, &[false, true], &[]).irr, vec![1]);
        assert_eq!(collect(&l, &refwin, 900, &reads, &[], &[]).irr, vec![2]);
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
        // trimmed read shows that the CAGG count is open (before: exact 9, 14, 7), at least 9 and 14
        let seg = |s: &str| catalog::Segment { seq: s.as_bytes().to_vec(), repeat: true, at_least_one: false, id: String::new(), ref_start: 0, ref_end: 0, rare: false };
        let segs = vec![seg("CAGG"), seg("CAGA"), seg("CA")];
        let want = [(format!("{}CAGACAGGCAGA", "CAGG".repeat(7)), (0, 8)), (format!("{}CAGACAGGCAGACAGGCAGCCCAGGCAGGCAGA", "CAGG".repeat(7)), (0, 13)), (format!("{}CAGACAGA", "CAGG".repeat(7)), (1, 1)), (format!("{}{}", "CAGG".repeat(12), "CAGA".repeat(6)), (1, 5))];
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
        // the other allele can be lost with 6 reads as well: open for the reader, not for the call
        let call = |n: usize, dens: f64| genotype_pos("FMR1", b"CGG", 30, &vec![30; n], &bounds, &[], 0, 2, 150, 0, dens);
        let v = call(6, 4.0 / 98.0);
        assert_eq!(v.genotype, vec![30, 30]);
        assert!(v.ci.as_ref().unwrap()[0][0] <= 29 && v.call_ci[0][0] == 30, "{:?} {:?}", v.ci, v.call_ci);
        // not where one allele alone should give more, and not with 8
        let v = call(6, 15.0 / 98.0);
        assert_eq!(v.ci.as_ref(), Some(&v.call_ci));
        let v = call(8, 4.0 / 98.0);
        assert_eq!(v.ci.as_ref(), Some(&v.call_ci));
    }

    #[test]
    fn an_interval_past_the_longest_spannable_allele_has_no_upper_end() {
        // HG002 RFC1: 12 and 115 AAAAG in the assembly, 14 reads inside the repeat
        let bounds: Vec<u32> = (2..=24).collect();
        let v = genotype_pos("RFC1", b"AAAAG", 11, &[12; 8], &bounds, &[], 14, 2, 150, 0, 0.15);
        assert_eq!(v.span_max, 24);
        let c = v.ci.unwrap();
        assert!(c[0][1] <= 24 && c[1][1] > 24, "{c:?}");
    }

    #[test]
    fn mates_on_contigs_missing_in_the_reference_are_left_out() {
        // 1000G NA18501 with hs38d1: a mate on chr17_GL383565v1_alt ended the run with LO-E017
        let dir = std::env::temp_dir().join(format!("loci-homes-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("r.fa");
        let seq = format!("{}{}{}", "ACGTTGCA".repeat(100), "CAG".repeat(40), "ACGTTGCA".repeat(100));
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(dir.join("r.fa.fai"), format!("chr1\t{0}\t6\t{0}\t{1}\n", seq.len(), seq.len() + 1)).unwrap();
        let loci: Vec<_> = catalog::parse(catalog::BUILTIN).unwrap().into_iter().filter(|l| l.id == "DMPK").collect();
        let h = input::Header { contigs: vec![input::Contig { name: "chr1".into(), len: seq.len() }, input::Contig { name: "chr17_GL383565v1_alt".into(), len: 1000 }] };
        let got = homes(vec![(0, 0, 800), (0, 1, 500)], &loci, &h, fa.to_str().unwrap()).unwrap();
        assert_eq!(got, vec![(0, 800, 801)]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn allele_of_one_spanning_read_is_called_but_not_certain() {
        // 1000G HG02003 C9ORF72: 2/2 with one read of 7 left aside; ExpansionHunter 2/7
        let mut exact = vec![2; 13];
        exact.push(7);
        let v = genotype_pos("C9ORF72", b"GGCCCC", 3, &exact, &[5, 6, 6], &[], 0, 2, 150, 0, 0.12);
        assert_eq!(v.genotype, [2, 7]);
        let ci = v.ci.unwrap();
        assert!(ci[0] == [2, 2] && ci[1][1] > 7, "{ci:?}");
        // slippage in a homopolymer is no allele
        let v = genotype_pos("FXN_A", b"A", 25, &exact, &[5, 6, 6], &[], 0, 2, 150, 0, 0.12);
        assert_eq!(v.genotype, [2, 2]);
    }

    #[test]
    fn a_read_past_a_repeat_shows_all_its_copies() {
        // CNBP, 26 CAGG and 6 bases of the next repeat: at least 26 copies, so the bound is 25
        let l = catalog::parse(catalog::BUILTIN).unwrap().into_iter().find(|l| l.id == "CNBP").unwrap();
        for (n, tail) in [(26, "CAGACA"), (26, "CAGA")] {
            let read = format!("{}{tail}", "CAGG".repeat(n)).into_bytes();
            let p = align::from_left(&l.segments, &read).unwrap();
            let o = p.open.unwrap();
            let (o, b) = stable(&p, o, |t| align::from_left(&l.segments, &read[..read.len() - t]), 4, read.len(), false);
            assert!(o == 0 && b == 25, "{tail}: {o} {b}");
        }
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
    fn the_bit_vectors_match_the_cells() {
        let mut x: u64 = 777;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for k in 0..2000 {
            let n = [8, 20, 33, 63, 64][k % 5];
            let base: Vec<u8> = (0..n).map(|_| b"ACGTN"[rnd() as usize % if k % 7 == 0 { 5 } else { 4 }]).collect();
            // pieces of the anchor among random bases, some of them changed
            let mut read = vec![];
            while read.len() < 150 {
                let from = rnd() as usize % n;
                for &b in &base[from..] {
                    if rnd() % 12 > 0 {
                        read.push(if rnd() % 12 == 0 { b"ACGTN"[rnd() as usize % 5] } else { b });
                    }
                }
                read.push(b"ACGT"[rnd() as usize % 4]);
            }
            assert_eq!(edit_ends(&read, &base), edit_ends_by_cell(&read, &base));
        }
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
