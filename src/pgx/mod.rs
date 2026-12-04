//! Star alleles of pharmacogenes (CYP2C19, CYP2C9, DPYD, TPMT, ...): every read over a position of
//! the allele definitions is compared base by base with each VCF allele placed into the reference
//! around it, so SNVs, indels and repeat lengths (UGT1A1 TA) are read the same way. From the reads
//! per allele every position gets genotype likelihoods; the diplotype is the pair of named alleles
//! that explains them best. Copy-number alleles (gene deletions, hybrids) are not called yet.

pub mod defs;

use crate::input::{self, Region, FLAG_DUP, FLAG_QCFAIL, FLAG_SECONDARY, FLAG_SUPPL};
use crate::runlog;
use noodles::sam::alignment::record::cigar::op::Kind;
use serde::Serialize;
use serde_json::json;
use std::collections::HashMap;

/// reference bases on each side of a variant that a read must also hold
pub const FLANK: usize = 12;
/// reads below this mapping quality are left out (CYP2C9/CYP2C19, CYP3A4/CYP3A5 paralogs)
pub const MIN_MAPQ: u8 = 10;
/// chance that a read shows another allele than it carries (sequencing or alignment error)
pub const READ_ERROR: f64 = 0.02;
/// error of a read at an indel whose alleles differ in length (repeat slippage, as the UGT1A1 TA
/// repeat: in 1000G 30x, samples homozygous for one TA length have up to 15 % reads one TA off,
/// e.g. HG01507 23 TA7 and 4 TA6 reads; heterozygous ones mostly 25-50 %)
pub const INDEL_ERROR: f64 = 0.06;

/// LOCI_PGX_INDEL_ERR=0: the same read error at every position, as before
fn indel_error() -> bool {
    std::env::var("LOCI_PGX_INDEL_ERR").map(|v| v != "0").unwrap_or(true)
}

/// read error at a position: higher where the alleles differ in length
fn error_at(v: &defs::Variant) -> f64 {
    if indel_error() && v.alleles.iter().any(|a| a.len() != v.alleles[0].len()) { INDEL_ERROR } else { READ_ERROR }
}
/// log10 cost of a variant that no named allele of the pair carries (a haplotype the definitions
/// do not name): without it a pair whose allele misses two of its defining variants (each costs
/// a heterozygote only ~0.3 per read) beats the allele that carries every variant it defines plus
/// three more (each ~1.7 per alt read); 1000G NA19191 and its mother share *22 with three more
/// variants of *35 but lack two of *35, and were named *35 and *22
pub const NOVEL: f64 = 5.0;

/// LOCI_PGX_NOVEL=0: every alt read a pair does not carry costs the read error, as before
fn novel_variants() -> bool {
    std::env::var("LOCI_PGX_NOVEL").map(|v| v != "0").unwrap_or(true)
}

/// how often each star allele was called where the reads left no choice (1000 Genomes 30x, the
/// samples outside the check trios; `loci-wgs-validate pgx-freq`)
const ALLELE_COUNTS: &str = include_str!("allele_counts.tsv");

/// LOCI_PGX_PRIOR=0: among diplotypes that explain the reads equally the more specific one comes
/// first, as before; otherwise the one of the more common alleles (1000G 200 trios, Mendel with
/// the first diplotype only: CYP2B6 *1/*6 before *4/*9, NAT2 and SLCO1B1 likewise)
fn prior() -> bool {
    std::env::var("LOCI_PGX_PRIOR").map(|v| v != "0").unwrap_or(true)
}

/// counts of the star alleles of one gene
fn allele_counts(gene: &str) -> HashMap<&'static str, f64> {
    ALLELE_COUNTS.lines().filter(|l| !l.starts_with('#')).filter_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f.len() == 3 && f[0] == gene).then(|| (f[1], f[2].parse().unwrap_or(0.0)))
    }).collect()
}

/// a named allele with more choices than this at its open positions keeps them all at once
pub const MAX_CHOICES: usize = 16;
/// genes whose named alleles are single variants that combine on one chromosome (as PharmCAT)
pub const COMBINATION: &[&str] = &["CACNA1S", "CFTR", "DPYD", "RYR1"];
/// a position with fewer reads is reported as low coverage
pub const MIN_READS: u32 = 5;

pub struct Options<'a> {
    pub input: &'a str,
    pub reference: &'a str,
    pub defs: &'a str,
    pub genes: Option<Vec<String>>,
    pub threads: usize,
}

#[derive(Serialize, Clone, Debug)]
pub struct VariantObs {
    pub position: usize,
    pub rsid: String,
    pub hgvs: String,
    pub alleles: Vec<String>,
    /// reads per VCF allele
    pub reads: Vec<u32>,
    /// most likely genotype (VCF allele indices) and its log10 margin over the next
    pub genotype: [usize; 2],
    pub quality: f64,
}

#[derive(Serialize, Clone, Debug)]
pub struct Alternative {
    pub diplotype: [String; 2],
    /// log10 likelihood below the best
    pub below_best: f64,
}

#[derive(Serialize, Clone, Debug)]
pub struct GeneCall {
    pub gene: String,
    /// alleles of single variants that may lie together on one chromosome (DPYD and the genes
    /// PharmCAT reports per variant): the first allele lists the variants on both chromosomes, the
    /// second also those on one (their phase is unknown)
    pub combination: bool,
    pub chromosome: String,
    pub definitions: String,
    pub diplotype: [String; 2],
    /// log10 likelihood over the next diplotype that differs
    pub lod: f64,
    /// diplotypes that explain the reads as well (phase unknown, or alleles that differ only at
    /// positions without reads)
    pub equal: Vec<[String; 2]>,
    pub alternatives: Vec<Alternative>,
    /// positions whose reads the diplotype does not explain (a variant no named allele has)
    pub unexplained: Vec<String>,
    /// positions with fewer than MIN_READS reads
    pub low_coverage: Vec<String>,
    pub variants: Vec<VariantObs>,
}

#[derive(Serialize)]
pub struct PgxResult {
    pub schema: &'static str,
    pub tool: String,
    pub definitions: String,
    pub genes: Vec<GeneCall>,
}

/// the read bases aligned to the reference stretch [start, end) (0-based), insertions inside it
/// included; None when the read does not cover it
fn segment(pos: usize, cigar: &[(Kind, usize)], seq: &[u8], start: usize, end: usize) -> Option<Vec<u8>> {
    let (mut r, mut q) = (pos, 0usize);
    let mut out = vec![];
    for &(k, n) in cigar {
        match k {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for _ in 0..n {
                    if r >= start && r < end {
                        out.push(*seq.get(q)?);
                    }
                    r += 1;
                    q += 1;
                }
            }
            Kind::Insertion => {
                if r > start && r < end {
                    out.extend_from_slice(seq.get(q..q + n)?);
                }
                q += n;
            }
            Kind::Deletion => r += n,
            Kind::Skip => {
                if r < end && r + n > start {
                    return None;
                }
                r += n;
            }
            Kind::SoftClip => q += n,
            _ => {}
        }
    }
    // the read must hold the first and the last base of the stretch
    let aligned_start = {
        let mut rr = pos;
        let mut s = None;
        for &(k, n) in cigar {
            if matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch) {
                s = Some(rr);
                break;
            }
            if matches!(k, Kind::Deletion | Kind::Skip) {
                rr += n;
            }
        }
        s?
    };
    (aligned_start <= start && r >= end).then_some(out)
}

fn edit(a: &[u8], b: &[u8]) -> usize {
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for i in 1..=a.len() {
        cur[0] = i;
        for j in 1..=b.len() {
            cur[j] = (prev[j - 1] + (a[i - 1] != b[j - 1]) as usize).min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

/// genotype log10 likelihoods of a position from its reads per allele: gl[a][b]
fn genotype_lik(reads: &[u32], err: f64) -> Vec<Vec<f64>> {
    let n = reads.len();
    let p = |k: usize, a: usize| if k == a { 1.0 - err } else { err / (n - 1).max(1) as f64 };
    (0..n).map(|a| (0..n).map(|b| reads.iter().enumerate().map(|(k, &c)| c as f64 * (0.5 * p(k, a) + 0.5 * p(k, b)).log10()).sum()).collect()).collect()
}

fn contig_name(h: &input::Header, c: &str) -> Option<String> {
    let bare = c.trim_start_matches("chr");
    [format!("chr{bare}"), bare.to_string(), c.to_string()].into_iter().find(|n| h.contigs.iter().any(|x| &x.name == n))
}

/// a kept read: reference start, alignment, bases, name
type Kept = (usize, Vec<(Kind, usize)>, Vec<u8>, Vec<u8>);

/// LOCI_PGX_PHASE=0 scores diplotypes from the reads per position alone, without the read pairs
/// that tie positions on one chromosome
fn phase_by_pairs() -> bool {
    std::env::var("LOCI_PGX_PHASE").map(|v| v != "0").unwrap_or(true)
}

/// at one position: how much better a pair of haplotypes explains the reads when a haplotype that
/// is reference there may carry another allele at the cost NOVEL
fn novel_gain(gl: &[Vec<f64>], a: &[usize], b: &[usize]) -> f64 {
    let n = gl.len();
    let opts = |al: &[usize]| -> Vec<(usize, f64)> {
        let mut o: Vec<(usize, f64)> = al.iter().map(|&x| (x, 0.0)).collect();
        if al == [0] {
            o.extend((1..n).map(|x| (x, NOVEL)));
        }
        o
    };
    let (oa, ob) = (opts(a), opts(b));
    let plain = a.iter().flat_map(|&x| b.iter().map(move |&y| gl[x][y])).fold(f64::NEG_INFINITY, f64::max);
    let best = oa.iter().flat_map(|&(x, cx)| ob.iter().map(move |&(y, cy)| gl[x][y] - cx - cy)).fold(f64::NEG_INFINITY, f64::max);
    best - plain
}

/// one gene: reads per allele at each position, then the diplotype
fn call_gene(g: &defs::Gene, reads: &[Kept], refwin: &[u8], wstart: usize) -> GeneCall {
    // candidate sequences per position: the VCF allele between the reference flanks
    let mut obs = vec![];
    // per read pair the allele it shows at each position
    let mut frag: std::collections::BTreeMap<&[u8], Vec<(usize, usize)>> = std::collections::BTreeMap::new();
    for (vi, v) in g.variants.iter().enumerate() {
        let p0 = v.pos - 1;
        let rl = v.alleles[0].len();
        let (s, e) = (p0.saturating_sub(FLANK), p0 + rl + FLANK);
        let mut counts = vec![0u32; v.alleles.len()];
        if s >= wstart && e <= wstart + refwin.len() {
            let left = &refwin[s - wstart..p0 - wstart];
            let right = &refwin[p0 + rl - wstart..e - wstart];
            let cands: Vec<Vec<u8>> = v.alleles.iter().map(|a| [left, a.as_bytes(), right].concat()).collect();
            for (pos, cig, seq, qn) in reads {
                if *pos > s {
                    continue;
                }
                if let Some(seg) = segment(*pos, cig, seq, s, e) {
                    let d: Vec<usize> = cands.iter().map(|c| edit(&seg, c)).collect();
                    let m = *d.iter().min().unwrap();
                    // a read counts for one allele only when it fits that one best
                    if d.iter().filter(|&&x| x == m).count() == 1 && m <= 2 + seg.len() / 20 {
                        let k = d.iter().position(|&x| x == m).unwrap();
                        counts[k] += 1;
                        frag.entry(qn.as_slice()).or_default().push((vi, k));
                    }
                }
            }
        }
        obs.push(counts);
    }
    let gls: Vec<Vec<Vec<f64>>> = obs.iter().zip(&g.variants).map(|(c, v)| genotype_lik(c, error_at(v))).collect();
    // every pair of named alleles: at each position the best genotype the pair allows
    let na = g.alleles.len();
    let score = |i: usize, j: usize| -> f64 {
        let (a, b) = (&g.alleles[i], &g.alleles[j]);
        gls.iter().enumerate().map(|(v, gl)| a.allows[v].iter().flat_map(|&x| b.allows[v].iter().map(move |&y| gl[x][y])).fold(f64::NEG_INFINITY, f64::max)).sum()
    };
    // the same, but a haplotype that is reference at a position may carry another allele there
    // at the cost NOVEL; what that gains over `score` is added to each pair
    let novel = novel_variants();
    let gain = |i: usize, j: usize| -> f64 {
        if !novel {
            return 0.0;
        }
        let (a, b) = (&g.alleles[i], &g.alleles[j]);
        gls.iter().enumerate().map(|(v, gl)| novel_gain(gl, &a.allows[v], &b.allows[v])).sum()
    };
    let combination = COMBINATION.contains(&g.name.as_str());
    let mut all: Vec<(f64, usize, usize)> = vec![];
    if combination {
        // reported per variant below
    } else if phase_by_pairs() {
        // the two reads of a pair come from one chromosome: positions they both show are phased
        // (1000G trios: NAT2 341C and 803G 462 bases apart)
        let frags: Vec<Vec<(usize, usize)>> = frag
            .into_values()
            .filter_map(|mut f| {
                f.sort_unstable();
                f.dedup();
                // mates that overlap and disagree at a position say nothing about it
                let bad: Vec<usize> = f.windows(2).filter(|w| w[0].0 == w[1].0).map(|w| w[0].0).collect();
                f.retain(|x| !bad.contains(&x.0));
                (!f.is_empty()).then_some(f)
            })
            .collect();
        // a named allele that allows several alleles at a position (IUPAC, "A or B") is one
        // chromosome with one of them: each choice is a haplotype of its own, and a pair of
        // named alleles scores as its best pair of choices (1000G: NUDT15*3 with or without the
        // GAGTCG duplication must not take both in one sample)
        let mut haps: Vec<(usize, Vec<usize>)> = vec![];
        for (ai, a) in g.alleles.iter().enumerate() {
            let multi: Vec<usize> = (0..a.allows.len()).filter(|&v| a.allows[v].len() > 1).collect();
            let n: usize = multi.iter().map(|&v| a.allows[v].len()).product();
            if n > MAX_CHOICES {
                // too many choices: the allele keeps every option at once
                haps.push((ai, vec![]));
                continue;
            }
            for c in 0..n {
                let mut pick: Vec<usize> = a.allows.iter().map(|x| x[0]).collect();
                let mut r = c;
                for &v in &multi {
                    let m = a.allows[v].len();
                    pick[v] = a.allows[v][r % m];
                    r /= m;
                }
                haps.push((ai, pick));
            }
        }
        let p = |h: &(usize, Vec<usize>), v: usize, k: usize| {
            let n = g.variants[v].alleles.len();
            let e = error_at(&g.variants[v]);
            let hit = |x: usize| if x == k { 1.0 - e } else { e / (n - 1).max(1) as f64 };
            if h.1.is_empty() { g.alleles[h.0].allows[v].iter().map(|&x| hit(x)).fold(0.0, f64::max) } else { hit(h.1[v]) }
        };
        let prob: Vec<Vec<f64>> = haps.iter().map(|h| frags.iter().map(|f| f.iter().map(|&(v, k)| p(h, v, k)).product()).collect()).collect();
        let mut best = vec![vec![f64::NEG_INFINITY; na]; na];
        for x in 0..haps.len() {
            for y in x..haps.len() {
                let (i, j) = (haps[x].0.min(haps[y].0), haps[x].0.max(haps[y].0));
                let ll: f64 = prob[x].iter().zip(&prob[y]).map(|(a, b)| (0.5 * a + 0.5 * b).log10()).sum();
                if ll > best[i][j] {
                    best[i][j] = ll;
                }
            }
        }
        for (i, row) in best.iter().enumerate() {
            for (j, &ll) in row.iter().enumerate().skip(i) {
                all.push((ll + gain(i, j), i, j));
            }
        }
    } else {
        for i in 0..na {
            for j in i..na {
                all.push((score(i, j) + gain(i, j), i, j));
            }
        }
    }
    // best first; among equals the more specific pair (more defined positions), then by name
    let spec = |i: usize, j: usize| g.alleles[i].defined + g.alleles[j].defined;
    all.sort_by(|x, y| y.0.total_cmp(&x.0).then(spec(y.1, y.2).cmp(&spec(x.1, x.2))).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    let name = |i: usize, j: usize| [g.alleles[i].name.clone(), g.alleles[j].name.clone()];
    let tie = 1e-6;
    if prior() && !combination && !all.is_empty() {
        // among the pairs that explain the reads equally, the one of the more common alleles first
        let top = all[0].0;
        let k = all.iter().take_while(|x| top - x.0 < tie).count();
        if k > 1 {
            let n = allele_counts(&g.name);
            let f = |i: usize| n.get(g.alleles[i].name.as_str()).copied().unwrap_or(0.0) + 0.5;
            // stable: equal products keep the order above
            all[..k].sort_by(|x, y| (f(y.1) * f(y.2)).total_cmp(&(f(x.1) * f(x.2))));
        }
    }
    let (best_ll, bi, bj) = all.first().copied().unwrap_or((0.0, 0, 0));
    let equal: Vec<[String; 2]> = all.iter().skip(1).filter(|x| best_ll - x.0 < tie).take(20).map(|x| name(x.1, x.2)).collect();
    let next = all.iter().find(|x| best_ll - x.0 >= tie).map(|x| best_ll - x.0).unwrap_or(0.0);
    let alternatives: Vec<Alternative> = all.iter().filter(|x| best_ll - x.0 >= tie).take(5).map(|x| Alternative { diplotype: name(x.1, x.2), below_best: best_ll - x.0 }).collect();
    let label = |v: &defs::Variant| if v.rsid.is_empty() { v.hgvs.clone() } else { v.rsid.clone() };
    let mut unexplained = vec![];
    let mut low = vec![];
    let mut variants = vec![];
    for (v, (c, gl)) in g.variants.iter().zip(obs.iter().zip(&gls)) {
        let n = gl.len();
        let mut flat: Vec<(f64, usize, usize)> = (0..n).flat_map(|a| (a..n).map(move |b| (gl[a][b], a, b))).collect();
        flat.sort_by(|x, y| y.0.total_cmp(&x.0));
        let (top, a, b) = flat[0];
        let q = flat.get(1).map(|x| top - x.0).unwrap_or(0.0);
        if na > 0 && !combination {
            let (x, y) = (&g.alleles[bi], &g.alleles[bj]);
            let vi = variants.len();
            let fit = x.allows[vi].iter().flat_map(|&p| y.allows[vi].iter().map(move |&r| gl[p][r])).fold(f64::NEG_INFINITY, f64::max);
            if top - fit > 2.0 {
                unexplained.push(label(v));
            }
        }
        if c.iter().sum::<u32>() < MIN_READS {
            low.push(label(v));
        }
        variants.push(VariantObs { position: v.pos, rsid: v.rsid.clone(), hgvs: v.hgvs.clone(), alleles: v.alleles.clone(), reads: c.clone(), genotype: [a, b], quality: q });
    }
    let (mut diplotype, mut lod, mut equal, mut alternatives) = (if na > 0 { name(bi, bj) } else { [String::new(), String::new()] }, next, equal, alternatives);
    if combination {
        let (mut hom, mut het) = (vec![], vec![]);
        let mut q = f64::INFINITY;
        for a in g.alleles.iter().filter(|a| !a.reference) {
            // the variant this allele is named for and its alternative allele
            let Some((vi, alt)) = a.allows.iter().enumerate().find_map(|(i, x)| (x.len() == 1 && x[0] != 0).then(|| (i, x[0]))) else { continue };
            let gt = variants[vi].genotype;
            q = q.min(variants[vi].quality);
            match gt.iter().filter(|&&x| x == alt).count() {
                2 => hom.push(a.name.clone()),
                1 => het.push(a.name.clone()),
                _ => {}
            }
        }
        let join = |v: &[String]| if v.is_empty() { "Reference".to_string() } else { v.join(" + ") };
        diplotype = [join(&hom), join(&[hom.clone(), het].concat())];
        lod = if q.is_finite() { q } else { 0.0 };
        equal = vec![];
        alternatives = vec![];
    }
    GeneCall {
        gene: g.name.clone(),
        combination,
        chromosome: g.chrom.clone(),
        definitions: g.version.clone(),
        diplotype,
        lod,
        equal,
        alternatives,
        unexplained,
        low_coverage: low,
        variants,
    }
}

/// the definition files of a folder (`GENE_translation.json` or `GENE.json`), by gene name
pub fn load_defs(dir: &str) -> Result<Vec<defs::Gene>, String> {
    let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(dir).map_err(|e| format!("{dir}: {e}"))?.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
    files.sort();
    let mut genes = vec![];
    for f in files {
        let t = std::fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        // PharmCAT ships other JSON beside the definitions (exemptions.json, summary files):
        // only files with named alleles are definitions
        if serde_json::from_str::<serde_json::Value>(&t).ok().is_some_and(|v| v.get("namedAlleles").is_none()) {
            continue;
        }
        genes.push(defs::parse(&t).map_err(|e| format!("{}: {e}", f.display()))?);
    }
    if genes.is_empty() {
        return Err(format!("{dir}: no allele definition files (*.json)"));
    }
    Ok(genes)
}

pub fn run(o: &Options) -> Result<PgxResult, crate::errors::Fail> {
    let mut genes = load_defs(o.defs).map_err(|e| ("LO-E032", e))?;
    if let Some(want) = &o.genes {
        genes.retain(|g| want.iter().any(|w| w.eq_ignore_ascii_case(&g.name)));
    }
    let h = input::header(o.input, Some(o.reference)).map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    let mut regions = vec![];
    for g in &genes {
        let n = contig_name(&h, &g.chrom).ok_or_else(|| ("LO-E019", format!("{}: contig {} not in the input", g.name, g.chrom)))?;
        let lo = g.variants.iter().map(|v| v.pos).min().unwrap_or(1) - 1;
        let hi = g.variants.iter().map(|v| v.pos + v.alleles[0].len()).max().unwrap_or(1);
        regions.push(Region { contig: n, start: lo.saturating_sub(200), end: hi + 200 });
    }
    let step = runlog::begin("pgx_reads");
    let rids: Vec<usize> = regions.iter().map(|rg| h.contigs.iter().position(|c| c.name == rg.contig).unwrap_or(usize::MAX)).collect();
    let mut per: Vec<Vec<Kept>> = vec![vec![]; genes.len()];
    let (mut dropped, mut low_mapq) = (0u64, 0u64);
    let seen = input::for_each_read_in(o.input, Some(o.reference), &regions, o.threads, |r| {
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 {
            dropped += 1;
            return;
        }
        if r.mapq < MIN_MAPQ {
            low_mapq += 1;
            return;
        }
        let span: usize = r.cigar.iter().filter(|(k, _)| matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion)).map(|x| x.1).sum();
        for (i, rg) in regions.iter().enumerate() {
            if r.rid == rids[i] && r.pos < rg.end && r.pos + span.max(1) > rg.start {
                per[i].push((r.pos, r.cigar.clone(), r.seq.to_ascii_uppercase(), r.name.clone()));
            }
        }
    })
    .map_err(|e| input::fail_code(o.input, Some(o.reference), e))?;
    step.end(json!({"records": seen, "dropped_secondary_supplementary_duplicate_qcfail": dropped, "dropped_low_mapq": low_mapq, "reads_per_gene": per.iter().map(|v| v.len()).collect::<Vec<_>>()}));
    let step = runlog::begin("pgx_call");
    let mut out = vec![];
    for ((g, rg), reads) in genes.iter().zip(&regions).zip(&per) {
        let ws = rg.start.saturating_sub(FLANK + 50);
        let w = input::fasta_region(o.reference, &rg.contig, ws, rg.end + FLANK + 50).map_err(|e| ("LO-E017", format!("{}: {e}", o.reference)))?;
        let c = call_gene(g, reads, &w, ws);
        runlog::trace(&g.name, "diplotype", json!({"diplotype": c.diplotype, "lod": c.lod, "equal": c.equal, "unexplained": c.unexplained}));
        if !c.equal.is_empty() {
            runlog::decision("pgx_call", &g.name, &c.diplotype.join("/"), "diplotypes that explain the reads equally: the one with more defined positions", json!({"equal": c.equal}));
        }
        out.push(c);
    }
    step.end(json!({"genes": out.len()}));
    let version = genes.iter().map(|g| g.version.clone()).max().unwrap_or_default();
    Ok(PgxResult { schema: "genome.loci-wgs.pgx.v1", tool: format!("loci-wgs {}", env!("CARGO_PKG_VERSION")), definitions: format!("PharmCAT allele definitions {version} ({})", o.defs), genes: out })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_bases_over_an_indel() {
        // reference ACGTTTGCA, read with one T deleted: 3M 1D 5M from position 0
        let cig = vec![(Kind::Match, 3), (Kind::Deletion, 1), (Kind::Match, 5)];
        assert_eq!(segment(0, &cig, b"ACGTTGCA", 1, 8).unwrap(), b"CGTTGC".to_vec());
        assert_eq!(segment(2, &cig, b"ACGTTGCA", 1, 8), None);
        let ins = vec![(Kind::Match, 4), (Kind::Insertion, 2), (Kind::Match, 4)];
        assert_eq!(segment(0, &ins, b"ACGTAATTGC", 2, 6).unwrap(), b"GTAATT".to_vec());
        assert_eq!(edit(b"GTAATT", b"GTTT"), 2);
        // 10 reads of each allele: heterozygous
        let gl = genotype_lik(&[10, 10], READ_ERROR);
        assert!(gl[0][1] > gl[0][0] + 5.0 && gl[0][1] > gl[1][1] + 5.0);
    }

    #[test]
    fn a_variant_no_allele_names_costs_at_most_novel() {
        // 20 reference and 20 alt reads, both haplotypes reference by their definitions
        let gl = genotype_lik(&[20, 20], READ_ERROR);
        let g = novel_gain(&gl, &[0], &[0]);
        assert!((g - (gl[0][1] - NOVEL - gl[0][0])).abs() < 1e-9 && g > 10.0);
        // an allele that carries the alt explains it without cost
        assert_eq!(novel_gain(&gl, &[1], &[0]), 0.0);
        // an allele that needs the alt where the reads show none is not helped
        let gl = genotype_lik(&[30, 0], READ_ERROR);
        assert_eq!(novel_gain(&gl, &[1], &[0]), 0.0);
    }

    #[test]
    fn other_json_beside_the_definitions_is_left_out() {
        let d = std::env::temp_dir().join(format!("loci-defs-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("exemptions.json"), r#"[{"gene":"CYP2D6"}]"#).unwrap();
        let e = load_defs(d.to_str().unwrap()).unwrap_err();
        assert!(e.contains("no allele definition files"));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn common_alleles_come_first_among_equal_diplotypes() {
        // CYP2B6 *1/*6 and *4/*9 carry the same variants 15 kb apart; *6 is far more common
        let n = allele_counts("CYP2B6");
        assert!(n["*1"] * n["*6"] > n["*4"] * n["*9"]);
        assert!(allele_counts("NO_SUCH_GENE").is_empty());
    }

    #[test]
    fn slipped_repeat_reads_keep_a_homozygous_call() {
        // UGT1A1 TA6, TA5, TA7, TA8 (HG01507): 4 reads TA6, 23 reads TA7
        let reads = [4, 0, 23, 0];
        let gl = genotype_lik(&reads, INDEL_ERROR);
        assert!(gl[2][2] > gl[0][2]);
        let gl = genotype_lik(&reads, READ_ERROR);
        assert!(gl[0][2] > gl[2][2]);
    }
}
