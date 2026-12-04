//! Repeat lengths at known loci (HTT, FMR1, C9orf72, ...): every read near a locus is placed by
//! its flanks. A read with both flanks spans the repeat and gives its exact length; a read with
//! one flank gives a lower bound; a read made only of the unit lies inside a repeat longer than a
//! read. Each repeat gets two alleles (one on chrX of men and on chrY) from these reads with a
//! model of stutter (the length changes PCR and sequencing add to a few reads).

pub mod align;
pub mod catalog;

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

/// bases of a flank at the end of a read that count as holding the flank, unless they also fit
/// the repeat (the end of the FMR1 flank, GCGGCAGCG, fits CGG repeats with one mismatch)
pub const PARTIAL: usize = 8;

/// the read stretch ends with the first k bases of the right flank (k from PARTIAL to FLANK - 1,
/// at most one mismatch): k
fn partial_end(tail: &[u8], ra: &[u8], unit: &[u8]) -> Option<usize> {
    (PARTIAL..ra.len()).rev().find(|&k| k <= tail.len() && tail[tail.len() - k..].iter().zip(&ra[..k]).filter(|(a, b)| a != b).count() <= 1 && align::in_repeat(unit, &tail[tail.len() - k..]) > 1)
}

/// the read stretch starts with the last k bases of the left flank: k
fn partial_start(head: &[u8], la: &[u8], unit: &[u8]) -> Option<usize> {
    (PARTIAL..la.len()).rev().find(|&k| k <= head.len() && head[..k].iter().zip(&la[la.len() - k..]).filter(|(a, b)| a != b).count() <= 1 && align::in_repeat(unit, &head[..k]) > 1)
}

struct Evidence {
    exact: Vec<Vec<u32>>,
    bounds: Vec<Vec<u32>>,
    irr: Vec<u32>,
    flank_reads: u32,
    read_len: usize,
}

fn collect(l: &catalog::Locus, refwin: &[u8], wstart: usize, reads: &[Vec<u8>]) -> Evidence {
    let nrep = l.repeats().count();
    let mut ev = Evidence { exact: vec![vec![]; nrep], bounds: vec![vec![]; nrep], irr: vec![0; nrep], flank_reads: 0, read_len: 0 };
    let la = &refwin[l.start - FLANK - wstart..l.start - wstart];
    let ra = &refwin[l.end - wstart..l.end + FLANK - wstart];
    let units: Vec<&Vec<u8>> = l.repeats().map(|s| &s.seq).collect();
    for seq in reads {
        ev.read_len = ev.read_len.max(seq.len());
        let lp = find(seq, la, FLANK_MISMATCHES).map(|p| p + FLANK);
        let rp = find(seq, ra, FLANK_MISMATCHES);
        if lp.is_some() {
            ev.flank_reads += 1;
        }
        // a read that ends (starts) in the other flank holds only part of it: with at least
        // PARTIAL bases of it the read spans the repeat; otherwise its last (first) PARTIAL
        // bases may be flank and are left out of the lower bound
        let (lp, rp, cut_l, cut_r) = match (lp, rp) {
            (Some(a), None) => match partial_end(&seq[a..], ra, units[units.len() - 1]) {
                Some(k) => (Some(a), Some(seq.len() - k), 0, 0),
                None => (Some(a), None, 0, PARTIAL),
            },
            (None, Some(b)) => match partial_start(&seq[..b], la, units[0]) {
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
                }
            }
        };
        match (lp, rp) {
            (Some(a), Some(b)) if b >= a => span(&seq[a..b], &mut ev),
            (Some(a), None) => {
                let tail = &seq[a..seq.len().saturating_sub(cut_r).max(a)];
                if tail.len() >= 2 * units[0].len().max(3) {
                    if let Some(p) = align::from_left(&l.segments, tail) {
                        if p.cost as usize <= 1 + tail.len() / 8 {
                            if let Some(o) = p.open {
                                for k in 0..o {
                                    ev.exact[k].push(p.copies[k]);
                                }
                                ev.bounds[o].push(p.copies[o]);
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
                                for k in o + 1..nrep {
                                    ev.exact[k].push(p.copies[k]);
                                }
                                ev.bounds[o].push(p.copies[o]);
                            }
                        }
                    }
                }
            }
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
    ev
}

/// chance that a spanning read shows `c` copies of an allele with `a`: right, stutter, or noise
/// (a read with an error elsewhere; 1000G trios: single reads lie up to 6 copies off)
fn stutter(c: u32, a: u32) -> f64 {
    let d = c.abs_diff(a);
    let s = if d == 0 { 0.92 } else { 0.04 * 0.2f64.powi(d as i32 - 1) };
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
        reads: ReadsUsed { spanning: exact.len() as u32, flanking: bounds.len() as u32, in_repeat: irr },
        spanning_copies: sp,
        flanking_copies: fl,
        lod,
    }
}

fn contig_name(h: &input::Header, c: &str) -> Option<String> {
    [format!("chr{c}"), c.to_string(), c.trim_start_matches("chr").to_string()].into_iter().find(|n| h.contigs.iter().any(|x| &x.name == n))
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
    let evs: Vec<Evidence> = loci.iter().zip(&refwins).zip(&per).map(|((l, (ws, w)), r)| collect(l, w, *ws, r)).collect();
    // sex from the depth of the chrX loci against the autosomal ones, unless given
    let (sex, sex_from) = match o.sex {
        Some(s) => (s.to_string(), "given".to_string()),
        None => {
            let med = |x: bool| {
                let mut v: Vec<f64> = loci.iter().zip(&evs).filter(|(l, _)| (l.contig.trim_start_matches("chr") == "X") == x).map(|(_, e)| e.flank_reads as f64).collect();
                v.sort_by(f64::total_cmp);
                if v.is_empty() { 0.0 } else { v[v.len() / 2] }
            };
            let (x, a) = (med(true), med(false));
            let ratio = if a > 0.0 { x / a } else { 1.0 };
            let s = if ratio < 0.75 { "male" } else { "female" };
            runlog::decision("repeats_call", "sex", s, "depth of the chrX loci against the autosomal loci (male below 0.75)", json!({"x_median_flank_reads": x, "autosomal_median_flank_reads": a, "ratio": ratio}));
            (s.to_string(), format!("chrX depth ratio {ratio:.2}"))
        }
    };
    let mut out = vec![];
    for (l, ev) in loci.iter().zip(&evs) {
        let c = l.contig.trim_start_matches("chr");
        let ploidy: u8 = if c == "Y" || (c == "X" && sex == "male") { 1 } else { 2 };
        // read starts per base and chromosome copy, from the reads that hold the left flank
        let dens = if ev.read_len > FLANK { ev.flank_reads as f64 / ploidy as f64 / (ev.read_len - FLANK) as f64 } else { 0.0 };
        let mut variants = vec![];
        for (k, s) in l.repeats().enumerate() {
            let rc = ((s.ref_end - s.ref_start) / s.seq.len().max(1)) as u32;
            let v = genotype(&s.id, &s.seq, rc, &ev.exact[k], &ev.bounds[k], ev.irr[k], ploidy, dens, ev.read_len);
            runlog::trace(&s.id, "repeat", json!({"spanning": v.spanning_copies, "flanking": v.flanking_copies, "in_repeat": ev.irr[k], "genotype": v.genotype}));
            if v.evidence != "spanning" {
                runlog::decision("repeats_call", &s.id, &format!("{:?}", v.genotype), "allele longer than the spanning reads show", json!({"evidence": v.evidence, "flanking": v.flanking_copies, "in_repeat": ev.irr[k]}));
            }
            variants.push(v);
        }
        out.push(LocusCall { id: l.id.clone(), contig: l.contig.clone(), start: l.start, end: l.end, ploidy, flank_depth: ev.flank_reads, variants });
    }
    step.end(json!({"loci": out.len(), "without_reads": out.iter().filter(|l| l.variants.iter().all(|v| v.genotype.is_empty())).count()}));
    Ok(RepeatsResult { schema: "genome.loci-wgs.repeats.v1", tool: format!("loci-wgs {}", env!("CARGO_PKG_VERSION")), catalog: cat_name, sex, sex_from, loci: out })
}
