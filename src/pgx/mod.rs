//! Star alleles of pharmacogenes (CYP2C19, CYP2C9, DPYD, TPMT, ...): every read over a position of
//! the allele definitions is compared base by base with each VCF allele placed into the reference
//! around it, so SNVs, indels and repeat lengths (UGT1A1 TA) are read the same way. From the reads
//! per allele every position gets genotype likelihoods; the diplotype is the pair of named alleles
//! that explains them best. Copy-number alleles (gene deletions, hybrids) are not called yet.

pub mod cyp2d6;
pub mod defs;
pub mod phenotype;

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
/// LOCI_PGX_PRIOR_D6=0: none for CYP2D6, as before: *2/*4 and *4/*65 explain the same reads, and the
/// one with more defined positions (*65, not once called alone) was named
fn allele_counts(gene: &str) -> HashMap<&'static str, f64> {
    if gene == "CYP2D6" && std::env::var("LOCI_PGX_PRIOR_D6").is_ok_and(|x| x == "0") {
        return HashMap::new();
    }
    ALLELE_COUNTS.lines().filter(|l| !l.starts_with('#')).filter_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f.len() == 3 && f[0] == gene).then(|| (f[1], f[2].parse().unwrap_or(0.0)))
    }).collect()
}

/// LOCI_PGX_ODDS=0: no `equal_odds`, as before
fn odds_on() -> bool {
    std::env::var("LOCI_PGX_ODDS").map(|v| v != "0").unwrap_or(true)
}

/// how many times more often the call is expected than each of its equals, from the allele counts
/// (two different alleles have two ways to be inherited); no odds when a diplotype carries copies
/// or hybrids, which the counts do not hold
fn equal_odds(gene: &str, call: &[String; 2], equal: &[[String; 2]]) -> Vec<f64> {
    let n = allele_counts(gene);
    let plain = |d: &[String; 2]| d.iter().all(|a| !a.contains(['x', '+']));
    if n.is_empty() || !plain(call) || !equal.iter().all(plain) {
        return vec![];
    }
    let f = |d: &[String; 2]| d.iter().map(|a| n.get(a.as_str()).copied().unwrap_or(0.0) + 0.5).product::<f64>() * if d[0] == d[1] { 1.0 } else { 2.0 };
    equal.iter().map(|e| (f(call) / f(e) * 10.0).round() / 10.0).collect()
}

/// rate at which a CYP2D6 read shows the CYP2D7 base at a position where the genes differ without
/// the sample carrying it there: reads of CYP2D7 and of hybrids (*68, *36) land on CYP2D6 with
/// mapping quality 10 or more (1000G NA12400, *4 with *68, 5 copies: 17 of 71 reads with the
/// CYP2D7 base at 42127526, 5 of 49 at 42127634; with the read error these made *4/*4 out of *4
/// and a second allele, as *4 leaves both positions open)
pub const PARALOG_ERROR: f64 = 0.15;

/// the same at a position not in cyp2d6::D7_NOISY. With 15 % everywhere, real variants in a third
/// of the reads were put down to CYP2D7 (1000G HG03797, three copies, 42126611: 41 and 20 reads,
/// called without it, the daughter has it on both chromosomes; NA19654 *35 as *2)
pub const PARALOG_LOW: f64 = 0.06;

/// LOCI_PGX_PARALOG=0: the CYP2D7 base counts as any other read error, as before.
/// LOCI_PGX_PARALOG_SITE=0: the same rate at every position, as before
fn paralog_error(pos: usize) -> f64 {
    let on = |k: &str| std::env::var(k).map(|v| v != "0").unwrap_or(true);
    if !on("LOCI_PGX_PARALOG") {
        READ_ERROR
    } else if cyp2d6::D7_NOISY.contains(&pos) || !on("LOCI_PGX_PARALOG_SITE") {
        PARALOG_ERROR
    } else {
        PARALOG_LOW
    }
}

/// LOCI_PGX_D7_COMMON=0: only the bases of the CYP2D7 reference count as misread, as before
fn d7_common() -> bool {
    std::env::var("LOCI_PGX_D7_COMMON").map(|v| v != "0").unwrap_or(true)
}

/// positions outside CYP2D6 where reads of a similar sequence show the other base, gene and
/// position (1-based): of 599 samples of 1000 Genomes 116, 5 and 4 show it in 10-30 % of the
/// reads and none in 35 % or more, so none carries it. rs4020346 was called in 14 samples and
/// made CYP4F2*17 of them in 9
const MISREAD: &[(&str, usize)] = &[("CYP4F2", 15_878_886), ("CYP4F2", 15_878_920), ("RYR1", 38_505_932)];

/// LOCI_PGX_MISREAD=0: the read error at these positions, as before
fn misread_on() -> bool {
    std::env::var("LOCI_PGX_MISREAD").map(|v| v != "0").unwrap_or(true)
}

/// the allele misread at a position and its rate
fn misread(g: &defs::Gene, v: &defs::Variant) -> Option<(usize, f64)> {
    if v.alleles.len() == 2 && MISREAD.contains(&(g.name.as_str(), v.pos)) {
        return misread_on().then_some((1, PARALOG_ERROR));
    }
    paralog_allele(g, v).map(|a| (a, paralog_error(v.pos)))
}

/// the allele of a CYP2D6 variant that is the CYP2D7 base there (None elsewhere or with
/// LOCI_PGX_PARALOG=0)
fn paralog_allele(g: &defs::Gene, v: &defs::Variant) -> Option<usize> {
    if g.name != "CYP2D6" || std::env::var("LOCI_PGX_PARALOG").is_ok_and(|x| x == "0") {
        return None;
    }
    let b = cyp2d6::d7_base(v.pos).or_else(|| if d7_common() { cyp2d6::D7_COMMON.iter().find(|x| x.0 == v.pos).map(|x| x.1) } else { None })?;
    v.alleles.iter().position(|a| a.len() == 1 && a.as_bytes()[0] == b)
}

/// a named allele with more choices than this at its open positions loses those with the fewest
/// reads (1000G 200 trios, CYP2D6: 160 consistent with 16, 171 with 64)
pub const MAX_CHOICES: usize = 64;
/// with LOCI_PGX_CHOICE_DROP=0: an allele with more choices keeps them all at once
const MAX_CHOICES_KEPT: usize = 16;

/// LOCI_PGX_WOBBLE_SEEN=0: every choice of an open position counts, also those no read shows, as
/// before. An option no read shows never scores better than one a read shows (each read then
/// costs the read error), so leaving it out keeps the best pair and only cuts the choices:
/// CYP2D6*4 leaves 20 positions open (2^20 choices) and kept them all at once, which let it
/// explain every read and named 1000G samples *4 without the splice variant (HG00403: 51 reads
/// 1847G, 0 1847A, called *4/*10; 200 trios Mendel 91/200)
fn wobble_seen() -> bool {
    std::env::var("LOCI_PGX_WOBBLE_SEEN").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_PGX_CHOICE_DROP=0: a named allele with more than 16 choices left keeps them all
/// at once, as before. Such an allele explains the reads of both chromosomes by itself at every
/// open position, which outweighed its own missing variant: 1000G HG02002 has 48 reads 1847G and
/// none 1847A, but single stray reads at 42126627 and 42126635 took CYP2D6*4 to 32 choices, and
/// the sample was named *4/*39 instead of *1/*2
fn choice_drop() -> bool {
    std::env::var("LOCI_PGX_CHOICE_DROP").map(|v| v != "0").unwrap_or(true)
}

/// leaves out the options with the fewest reads until at most MAX_CHOICES choices are left
/// (`obs`: reads per position and allele)
fn drop_choices(opts: &mut [Vec<usize>], obs: &[Vec<u32>]) {
    while opts.iter().map(|x| x.len() as f64).product::<f64>() > MAX_CHOICES as f64 {
        let least = (0..opts.len())
            .filter(|&v| opts[v].len() > 1)
            .flat_map(|v| opts[v].iter().map(move |&k| (v, k)))
            .min_by_key(|&(v, k)| obs[v][k]);
        let Some((v, k)) = least else { return };
        opts[v].retain(|&x| x != k);
    }
}

/// An allele of several variants (DPYD HapB3: c.1129-5923C>G and c.1236G>A) needs each of them, and
/// its variants are not counted again as the allele of one of them. Before, one HapB3 counted as
/// two alleles: activity score 1.0 instead of 1.5. LOCI_PGX_WHOLE=0: as before
fn whole() -> bool {
    std::env::var("LOCI_PGX_WHOLE").map(|v| v != "0").unwrap_or(true)
}

/// the alleles of a gene reported per variant, as names
struct Whole {
    both: Vec<String>,
    /// on one chromosome, and certainly not on the one of `one`
    apart: Vec<String>,
    one: Vec<String>,
    quality: f64,
    /// variants that are no part of a whole allele (c.1236G>A without c.1129-5923C>G)
    rest: Vec<String>,
}

/// index and name of an allele and the variants it is made of (position, VCF allele)
type Named<'a> = (usize, &'a str, Vec<(usize, usize)>);

fn whole_alleles(g: &defs::Gene, variants: &[VariantObs]) -> Whole {
    // per variant how often it is there and not yet part of an allele
    let mut left: Vec<Vec<usize>> = variants.iter().map(|v| (0..v.alleles.len()).map(|x| v.genotype.iter().filter(|&&g| g == x).count()).collect()).collect();
    let mut named: Vec<Named> = g.alleles.iter().enumerate().filter(|(_, a)| !a.reference).map(|(i, a)| (i, a.name.as_str(), a.allows.iter().enumerate().filter(|(_, x)| x.len() == 1 && x[0] != 0).map(|(v, x)| (v, x[0])).collect())).collect();
    // the alleles of most variants first
    named.sort_by_key(|x| (std::cmp::Reverse(x.2.len()), x.0));
    let mut r = Whole { both: vec![], apart: vec![], one: vec![], quality: f64::INFINITY, rest: vec![] };
    let mut found = vec![];
    for (i, name, own) in &named {
        let Some(n) = own.iter().map(|&(v, x)| left[v][x]).min() else { continue };
        r.quality = own.iter().map(|&(v, _)| variants[v].quality).fold(r.quality, f64::min);
        for &(v, x) in own {
            left[v][x] -= n;
        }
        // a variant on both chromosomes, on one of them within a larger allele: the two
        // alleles lie on different chromosomes
        let apart = n == 1 && own.len() == 1 && variants[own[0].0].genotype == [own[0].1; 2];
        if n > 0 {
            found.push((*i, name.to_string(), n, apart));
        }
    }
    found.sort_by_key(|x| x.0);
    for (_, name, n, apart) in found {
        match (n, apart) {
            (2, _) => r.both.push(name),
            (_, true) => r.apart.push(name),
            _ => r.one.push(name),
        }
    }
    for (v, l) in variants.iter().zip(&left) {
        if v.quality > 2.0 && l.iter().skip(1).any(|&n| n > 0) {
            r.rest.push(if v.rsid.is_empty() { v.hgvs.clone() } else { v.rsid.clone() });
        }
    }
    r
}

/// genes whose named alleles are single variants that combine on one chromosome (as PharmCAT)
pub const COMBINATION: &[&str] = &["CACNA1S", "CFTR", "DPYD", "RYR1"];
/// a position with fewer reads is reported as low coverage
pub const MIN_READS: u32 = 5;
/// the same for a gene with one copy, where every read shows the one allele: 3 reads leave a read
/// error (2 %) a chance of 1 in 100,000 (1000G HG02574, HG04036, CYP2D6 *5 on the other chromosome)
pub const MIN_READS_ONE: u32 = 3;
/// allele name of a gene that is not determined
pub const UNKNOWN: &str = "?";

pub struct Options<'a> {
    pub input: &'a str,
    pub reference: &'a str,
    pub defs: &'a str,
    pub genes: Option<Vec<String>>,
    pub threads: usize,
}

fn is_zero(n: &u32) -> bool {
    *n == 0
}

#[derive(Serialize, Clone, Debug)]
pub struct VariantObs {
    pub position: usize,
    pub rsid: String,
    pub hgvs: String,
    pub alleles: Vec<String>,
    /// reads per VCF allele
    pub reads: Vec<u32>,
    /// reads over the position that fit several alleles equally, as another base stands there
    /// (RYR1 c.7089C>G in samples with T: no read counts, yet G is ruled out)
    #[serde(skip_serializing_if = "is_zero")]
    pub other_reads: u32,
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
    /// per equal diplotype how many times more often the call is expected from the allele counts
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub equal_odds: Vec<f64>,
    pub alternatives: Vec<Alternative>,
    /// positions whose reads the diplotype does not explain (a variant no named allele has)
    pub unexplained: Vec<String>,
    /// positions with fewer than MIN_READS reads
    pub low_coverage: Vec<String>,
    /// alleles that would change the phenotype and whose own positions have too few reads to
    /// rule them out. With any of them the gene is not determined: `diplotype` is ?/?, there is
    /// no phenotype, and `read_as` holds what the remaining reads look like
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub untested: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_as: Option<[String; 2]>,
    pub variants: Vec<VariantObs>,
    /// CYP2D6: copies from depth and from the CYP2D6/CYP2D7 base shares (LOCI_PGX_CYP2D6_CN)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub copy_number: Option<cyp2d6::CopyNumber>,
    /// CYP2D6 with three or more whole genes: three different alleles that explain the reads far
    /// better than the diplotype, which can name only two. The phenotype is then left out
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub three: Vec<String>,
    #[serde(skip)]
    pub shares: Vec<Share>,
    /// phenotype after CPIC, when the folder of the definitions holds the tables (`phenotype/`)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phenotype: Option<phenotype::Phenotype>,
}

/// CYP2D6 beyond two genes: whole genes, *36 and *68
#[derive(Clone, Copy, Default)]
pub struct Dup {
    pub whole: usize,
    pub star36: u32,
    pub star68: u32,
}

/// CYP2D6 with three or more whole genes: how many of them each allele of the diplotype has
#[derive(Clone, Debug)]
pub struct Share {
    pub copies: [usize; 2],
    /// log10 likelihood of the reads with these copies
    pub ll: f64,
    /// the next share when the reads do not rule it out
    pub next: Option<[usize; 2]>,
}
/// log10 likelihood a share of the copies needs over the next one, else both are named
const SHARE_LOD: f64 = 2.0;

/// log10 likelihood three different alleles need over the best two (1000G: of 67 samples with
/// three or more whole CYP2D6 genes a mother and her child reach 8.6 and 5.3, no other 1.0)
const THREE_LOD: f64 = 3.0;

/// LOCI_PGX_THREE=0: a third allele goes unmentioned, as before
fn three_on() -> bool {
    std::env::var("LOCI_PGX_THREE").map(|v| v != "0").unwrap_or(true)
}

/// three alleles on `n` copies that explain the reads THREE_LOD better than any two; one of them
/// is an allele of the best pair. Empty when two are enough
fn third_allele(haps: &[(usize, Vec<usize>)], prob: &[Vec<f64>], frags: &[Vec<(usize, usize)>], n: usize) -> Vec<usize> {
    // read pairs that show the same count together, haplotypes that read the same count once
    let mut kinds: std::collections::BTreeMap<&Vec<(usize, usize)>, (usize, f64)> = Default::default();
    for (t, f) in frags.iter().enumerate() {
        kinds.entry(f).or_insert((t, 0.0)).1 += 1.0;
    }
    let kinds: Vec<(usize, f64)> = kinds.into_values().collect();
    let mut uniq: Vec<(usize, Vec<f64>)> = vec![];
    for (h, p) in haps.iter().zip(prob) {
        let v: Vec<f64> = kinds.iter().map(|k| p[k.0]).collect();
        if !uniq.iter().any(|u| u.1 == v) {
            uniq.push((h.0, v));
        }
    }
    let ll = |parts: &[(usize, usize)]| -> f64 {
        kinds.iter().enumerate().map(|(t, k)| k.1 * (parts.iter().map(|&(h, c)| c as f64 * uniq[h].1[t]).sum::<f64>() / n as f64).log10()).sum()
    };
    let m = uniq.len();
    let mut two = (f64::NEG_INFINITY, [0, 0]);
    for x in 0..m {
        for y in x..m {
            for a in 1..n {
                let l = ll(&[(x, a), (y, n - a)]);
                if l > two.0 {
                    two = (l, [x, y]);
                }
            }
        }
    }
    let mut best = (two.0 + THREE_LOD, vec![]);
    for i in two.1 {
        for x in 0..m {
            for y in x + 1..m {
                for a in 1..n - 1 {
                    for b in 1..n - a {
                        let l = ll(&[(i, a), (x, b), (y, n - a - b)]);
                        if l > best.0 {
                            best = (l, vec![uniq[i].0, uniq[x].0, uniq[y].0]);
                        }
                    }
                }
            }
        }
    }
    best.1.sort_unstable();
    best.1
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

/// reference bases an alignment covers
fn ref_span(cigar: &[(Kind, usize)]) -> usize {
    cigar.iter().filter(|(k, _)| matches!(k, Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip)).map(|x| x.1).sum()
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
/// `par`: the allele that is the CYP2D7 base at a position where CYP2D6 and CYP2D7 differ; a
/// read shows it without carrying it at the rate PARALOG_ERROR
fn genotype_lik(reads: &[u32], err: f64, par: Option<(usize, f64)>) -> Vec<Vec<f64>> {
    let n = reads.len();
    let p = |k: usize, a: usize| if k == a { 1.0 - err } else if let Some((_, e)) = par.filter(|x| x.0 == k) { e } else { err / (n - 1).max(1) as f64 };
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
/// `copies`: whole copies of the gene (2 except CYP2D6 with LOCI_PGX_CYP2D6_CN): 1 calls one
/// haplotype (the other chromosome *5), 3 or more a pair with one of them duplicated (*2x2)
/// `dup`: what the two alleles of the call share out: whole copies beyond two and hybrids.
/// The alleles are called as two copies first: calling three at once let rare alleles take up the
/// uneven shares (200 trios of 1000 Genomes, CYP2D6 consistent by allele: 197 against 183)
fn call_gene(g: &defs::Gene, reads: &[Kept], refwin: &[u8], wstart: usize, copies: usize, dup: Dup) -> GeneCall {
    // candidate sequences per position: the VCF allele between the reference flanks
    let mut obs = vec![];
    let mut others = vec![];
    // per read pair the allele it shows at each position
    let mut frag: std::collections::BTreeMap<&[u8], Vec<(usize, usize)>> = std::collections::BTreeMap::new();
    // only the reads that reach over a position are looked at (RYR1: 345 positions, 60,000 reads):
    // reads come in order of their start, so those too far left are skipped by bisection
    let ends: Vec<usize> = reads.iter().map(|(p, cig, _, _)| p + ref_span(cig)).collect();
    let longest = reads.iter().zip(&ends).map(|(r, e)| e - r.0).max().unwrap_or(0);
    let sorted = reads.windows(2).all(|w| w[0].0 <= w[1].0);
    for (vi, v) in g.variants.iter().enumerate() {
        let p0 = v.pos - 1;
        let rl = v.alleles[0].len();
        let (s, e) = (p0.saturating_sub(FLANK), p0 + rl + FLANK);
        let mut counts = vec![0u32; v.alleles.len()];
        let mut other = 0u32;
        if s >= wstart && e <= wstart + refwin.len() {
            let left = &refwin[s - wstart..p0 - wstart];
            let right = &refwin[p0 + rl - wstart..e - wstart];
            let cands: Vec<Vec<u8>> = v.alleles.iter().map(|a| [left, a.as_bytes(), right].concat()).collect();
            let from = if sorted { reads.partition_point(|r| r.0 + longest < e) } else { 0 };
            for ((pos, cig, seq, qn), &end) in reads[from..].iter().zip(&ends[from..]) {
                if *pos > s {
                    if sorted {
                        break;
                    }
                    continue;
                }
                if end < e {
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
                    } else if m <= 2 + seg.len() / 20 {
                        other += 1;
                    }
                }
            }
        }
        obs.push(counts);
        others.push(if untested_open() { other } else { 0 });
    }
    let par: Vec<Option<(usize, f64)>> = g.variants.iter().map(|v| misread(g, v)).collect();
    let gls: Vec<Vec<Vec<f64>>> = obs.iter().zip(&g.variants).zip(&par).map(|((c, v), &q)| genotype_lik(c, error_at(v), q)).collect();
    // every pair of named alleles: at each position the best genotype the pair allows
    let na = g.alleles.len();
    let score = |i: usize, j: usize| -> f64 {
        let (a, b) = (&g.alleles[i], &g.alleles[j]);
        gls.iter().enumerate().map(|(v, gl)| a.allows[v].iter().flat_map(|&x| b.allows[v].iter().map(move |&y| gl[x][y])).fold(f64::NEG_INFINITY, f64::max)).sum()
    };
    // the same, but a haplotype that is reference at a position may carry another allele there
    // at the cost NOVEL; what that gains over `score` is added to each pair
    // At a position the named alleles allow only a few different sets: worked out once per pair of
    // sets instead of per pair of alleles (a third of a run, callgrind, 1000G HG01510)
    let gains: Vec<(Vec<usize>, Vec<Vec<f64>>)> = if novel_variants() {
        gls.iter().enumerate().map(|(v, gl)| {
            let mut sets: Vec<&Vec<usize>> = vec![];
            let of = g.alleles.iter().map(|a| {
                let x = &a.allows[v];
                sets.iter().position(|y| *y == x).unwrap_or_else(|| {
                    sets.push(x);
                    sets.len() - 1
                })
            }).collect();
            (of, sets.iter().map(|a| sets.iter().map(|b| novel_gain(gl, a, b)).collect()).collect())
        }).collect()
    } else {
        vec![]
    };
    let gain = |i: usize, j: usize| -> f64 { gains.iter().map(|(of, t)| t[of[i]][of[j]]).sum() };
    let combination = COMBINATION.contains(&g.name.as_str());
    let mut all: Vec<(f64, usize, usize)> = vec![];
    // copies of the first allele of each pair (with more than two copies)
    let mut dose = vec![vec![1usize; na]; na];
    type Shares = Box<dyn Fn(usize, usize) -> Share>;
    let mut share: Option<Shares> = None;
    let mut three: Vec<String> = vec![];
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
            // the options of each open position (with LOCI_PGX_WOBBLE_SEEN those a read shows,
            // or the first when no read shows any)
            let mut opts: Vec<Vec<usize>> = a.allows.iter().enumerate().map(|(v, x)| {
                if !wobble_seen() || x.len() < 2 {
                    return x.clone();
                }
                let seen: Vec<usize> = x.iter().copied().filter(|&k| obs[v][k] > 0).collect();
                if seen.is_empty() { vec![x[0]] } else { seen }
            }).collect();
            if choice_drop() {
                drop_choices(&mut opts, &obs);
            }
            let multi: Vec<usize> = (0..opts.len()).filter(|&v| opts[v].len() > 1).collect();
            let n: usize = multi.iter().map(|&v| opts[v].len()).product();
            if n > if choice_drop() { MAX_CHOICES } else { MAX_CHOICES_KEPT } {
                // too many choices: the allele keeps every option at once
                haps.push((ai, vec![]));
                continue;
            }
            for c in 0..n {
                let mut pick: Vec<usize> = opts.iter().map(|x| x[0]).collect();
                let mut r = c;
                for &v in &multi {
                    let m = opts[v].len();
                    pick[v] = opts[v][r % m];
                    r /= m;
                }
                haps.push((ai, pick));
            }
        }
        let p = |h: &(usize, Vec<usize>), v: usize, k: usize| {
            let n = g.variants[v].alleles.len();
            let e = error_at(&g.variants[v]);
            let hit = |x: usize| if x == k { 1.0 - e } else if let Some((_, e)) = par[v].filter(|x| x.0 == k) { e } else { e / (n - 1).max(1) as f64 };
            if h.1.is_empty() { g.alleles[h.0].allows[v].iter().map(|&x| hit(x)).fold(0.0, f64::max) } else { hit(h.1[v]) }
        };
        let prob: Vec<Vec<f64>> = haps.iter().map(|h| frags.iter().map(|f| f.iter().map(|&(v, k)| p(h, v, k)).product()).collect()).collect();
        let mut best = vec![vec![f64::NEG_INFINITY; na]; na];
        let c = copies.max(1);
        for x in 0..haps.len() {
            for y in x..haps.len() {
                // one copy: a single haplotype
                if c == 1 && x != y {
                    continue;
                }
                let (i, j) = (haps[x].0.min(haps[y].0), haps[x].0.max(haps[y].0));
                // copies of haplotype x: one of two, or 1..c-1 of a duplication
                for m in if c > 2 { 1..c } else { 1..2 } {
                    let w = match c { 1 => 1.0, 2 => 0.5, _ => m as f64 / c as f64 };
                    let ll: f64 = prob[x].iter().zip(&prob[y]).map(|(a, b)| (w * a + (1.0 - w) * b).log10()).sum();
                    if ll > best[i][j] {
                        best[i][j] = ll;
                        dose[i][j] = if haps[x].0 <= haps[y].0 { m } else { c - m };
                    }
                }
            }
        }
        if three_on() && dup.whole > 2 && dup.star36 + dup.star68 == 0 {
            three = third_allele(&haps, &prob, &frags, dup.whole).iter().map(|&i| g.alleles[i].name.clone()).collect();
        }
        if dup.whole > 2 || dup.star36 + dup.star68 > 0 {
            // reads in exon 1 are also those of *68
            let counts: Vec<bool> = frags.iter().map(|f| dup.star68 == 0 || f.iter().all(|&(v, _)| g.variants[v].pos < cyp2d6::EXON1.0)).collect();
            let ten: Vec<bool> = g.alleles.iter().map(|a| a.name == "*10").collect();
            let n = dup.whole.max(2);
            // best share of the copies for each pair; the same allele twice shows no share, then
            // evenly
            share = Some(Box::new(move |i: usize, j: usize| {
                let mut l: Vec<(f64, usize)> = (1..n).map(|m| (f64::NEG_INFINITY, m)).collect();
                for (x, _) in haps.iter().enumerate().filter(|h| h.1 .0 == i) {
                    for (y, _) in haps.iter().enumerate().filter(|h| h.1 .0 == j) {
                        for t in l.iter_mut() {
                            // the body of *36 is that of *10
                            let (mut a, mut b) = (t.1 as f64, (n - t.1) as f64);
                            match (ten[i], ten[j]) {
                                (true, false) => a += dup.star36 as f64,
                                (false, true) => b += dup.star36 as f64,
                                _ => {}
                            }
                            let w = a / (a + b);
                            t.0 = t.0.max(prob[x].iter().zip(&prob[y]).zip(&counts).filter(|z| *z.1).map(|((a, b), _)| (w * a + (1.0 - w) * b).log10()).sum());
                        }
                    }
                }
                l.sort_by(|a, b| b.0.total_cmp(&a.0));
                let of = |m: usize| [m, n - m];
                if i == j {
                    Share { copies: of(n / 2), ll: l[0].0, next: (n > 3).then(|| of(1)) }
                } else {
                    Share { copies: of(l[0].1), ll: l[0].0, next: l.get(1).filter(|x| l[0].0 - x.0 < SHARE_LOD).map(|x| of(x.1)) }
                }
            }));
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
    let name = |i: usize, j: usize| {
        let (a, b) = (g.alleles[i].name.clone(), g.alleles[j].name.clone());
        let times = |n: &str, k: usize| if k >= 2 { format!("{n}x{k}") } else { n.to_string() };
        match copies {
            2 => [a, b],
            0 => ["*5".to_string(), "*5".to_string()],
            1 => [a, "*5".to_string()],
            c if i == j => [a.clone(), times(&a, c - 1)],
            c => [times(&a, dose[i][j]), times(&b, c - dose[i][j])],
        }
    };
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
    // shares of the call, then of its equals
    let shares: Vec<Share> = share.iter().flat_map(|f| all.iter().take(1).chain(all.iter().skip(1).filter(|x| best_ll - x.0 < tie).take(20)).map(|x| f(x.1, x.2))).collect();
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
        let other_reads = others[variants.len()];
        if c.iter().sum::<u32>() + other_reads < MIN_READS {
            low.push(label(v));
        }
        variants.push(VariantObs { position: v.pos, rsid: v.rsid.clone(), hgvs: v.hgvs.clone(), alleles: v.alleles.clone(), reads: c.clone(), other_reads, genotype: [a, b], quality: q });
    }
    let (mut diplotype, mut lod, mut equal, mut alternatives) = (if na > 0 { name(bi, bj) } else { [String::new(), String::new()] }, next, equal, alternatives);
    if combination {
        let (mut hom, mut het) = (vec![], vec![]);
        let mut q = f64::INFINITY;
        let mut other = vec![];
        if whole() {
            let r = whole_alleles(g, &variants);
            (hom, other, het, q) = (r.both, r.apart, r.one, r.quality);
            unexplained.extend(r.rest);
        } else {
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
        }
        let join = |v: &[String]| if v.is_empty() { "Reference".to_string() } else { v.join(" + ") };
        diplotype = [join(&[hom.clone(), other].concat()), join(&[hom, het].concat())];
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
        equal_odds: vec![],
        alternatives,
        unexplained,
        low_coverage: low,
        untested: vec![],
        read_as: None,
        variants,
        copy_number: None,
        shares,
        three,
        phenotype: None,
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

/// a gene called with one copy that shows two alleles at a position (at least a quarter of the
/// reads each): it has two, one of them a hybrid whose CYP2D7 part the copy number counts as
/// CYP2D7 (1000G HG03706: 17/9, 15/12 and 21/13 reads at the positions of *4, its child *1/*4).
/// LOCI_PGX_CYP2D6_HET=0: one copy all the same, as before
fn two_alleles(c: &GeneCall) -> bool {
    std::env::var("LOCI_PGX_CYP2D6_HET").map(|v| v != "0").unwrap_or(true)
        && c.variants.iter().any(|v| {
            let mut n = v.reads.clone();
            n.sort_unstable_by(|a, b| b.cmp(a));
            let all: u32 = n.iter().sum();
            c.unexplained.contains(if v.rsid.is_empty() { &v.hgvs } else { &v.rsid }) && all >= 2 * MIN_READS && n[1] * 4 >= all
        })
}

/// LOCI_PGX_UNTESTED=0: positions without reads are only counted, and the gene is named from the
/// other positions, as before
fn untested_open() -> bool {
    std::env::var("LOCI_PGX_UNTESTED").map(|v| v != "0").unwrap_or(true)
}

/// the named alleles the reads cannot rule out for lack of reads and that would change the
/// phenotype on either chromosome. A position without reads fits every allele, and the prior then
/// names the most common one: a file without chr10 read as CYP2C19 *1/*1, normal metabolizer. An
/// allele counts as tested when one of its own positions has MIN_READS reads and does not show it.
/// Without a phenotype table every such allele counts.
/// At full depth this hardly ever happens (599 samples of 1000 Genomes 30x, 19 genes)
fn untested(g: &defs::Gene, c: &GeneCall, t: Option<&phenotype::Table>, min: u32) -> Vec<String> {
    let depth = |v: usize| c.variants[v].reads.iter().sum::<u32>() + c.variants[v].other_reads;
    g.alleles.iter().filter(|a| {
        // an allele without a variant against the reference genome has no position of its own; the
        // gene's reference allele can have one (CYP3A5*1, the genome carries *3)
        let own = || a.allows.iter().enumerate().filter(|(_, x)| !x.contains(&0));
        let open = own().any(|(v, _)| depth(v) < min);
        let absent = own().any(|(v, x)| depth(v) >= min && !c.variants[v].genotype.iter().any(|k| x.contains(k)));
        if !open || absent {
            return false;
        }
        let Some(t) = t else { return true };
        let x = a.name.clone();
        if c.combination {
            let normal = "Reference".to_string();
            let p = |d: [String; 2]| t.of(&d, &[]).phenotype;
            return p([normal.clone(), x.clone()]) != p([normal.clone(), normal.clone()]) || p([x.clone(), x]) != p([normal.clone(), normal]);
        }
        let now = t.of(&c.diplotype, &[]).phenotype;
        // one copy (*5) stays one copy
        (0..2).filter(|&i| c.diplotype[i] != "*5" || g.name != "CYP2D6").any(|i| {
            let mut d = c.diplotype.clone();
            d[i] = x.clone();
            let p = t.of(&d, &[]).phenotype;
            p.is_none() || p != now
        })
    }).map(|a| a.name.clone()).collect()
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
    // CYP2D6 copy number: every read over CYP2D6, CYP2D7 and their flanks
    let d6 = genes.iter().any(|g| g.name == "CYP2D6") && cyp2d6::enabled();
    let d6_contig = if d6 { contig_name(&h, cyp2d6::CONTIG) } else { None };
    let d6_rid = d6_contig.as_ref().and_then(|n| h.contigs.iter().position(|c| &c.name == n));
    let mut d6_counts = cyp2d6::Counts::new();
    let mut read_regions = regions.clone();
    if let Some(n) = &d6_contig {
        read_regions.push(Region { contig: n.clone(), start: cyp2d6::WINDOW.0, end: cyp2d6::WINDOW.1 });
    }
    let step = runlog::begin("pgx_reads");
    let rids: Vec<usize> = regions.iter().map(|rg| h.contigs.iter().position(|c| c.name == rg.contig).unwrap_or(usize::MAX)).collect();
    let mut per: Vec<Vec<Kept>> = vec![vec![]; genes.len()];
    let (mut dropped, mut low_mapq) = (0u64, 0u64);
    let seen = input::reads_in(o.input, Some(o.reference), &read_regions, input::Take { mates: false, quals: false }, o.threads, |r| {
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL | FLAG_DUP | FLAG_QCFAIL) != 0 {
            dropped += 1;
            return;
        }
        if Some(r.rid) == d6_rid {
            d6_counts.add(r.pos, &r.cigar, &r.seq);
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
    let no_ref = |e| ("LO-E017", format!("{}: {e}", o.reference));
    let fasta = input::Fasta::open(o.reference).map_err(no_ref)?;
    for ((g, rg), reads) in genes.iter().zip(&regions).zip(&per) {
        let ws = rg.start.saturating_sub(FLANK + 50);
        let w = fasta.region(&rg.contig, ws, rg.end + FLANK + 50).map_err(no_ref)?;
        let cn = if g.name == "CYP2D6" && d6_rid.is_some() { cyp2d6::copy_number(&d6_counts) } else { None };
        // copies with the CYP2D6 body; LOCI_PGX_CYP2D6_HYBRID=0: at most two, as before (the
        // hybrids *36+*10 and *68+*4 then count as a third copy, and *10x2 or *4x2 lost trios)
        let copies = cn.as_ref().map(|c| (c.cyp2d6 as usize).min(2)).unwrap_or(2);
        let dup = cn.as_ref().filter(|_| cyp2d6::hybrids_on()).map(|n| Dup { whole: n.called() as usize, star36: n.hybrids().0, star68: n.hybrids().1 }).unwrap_or_default();
        let mut c = call_gene(g, reads, &w, ws, copies, dup);
        if copies == 1 && two_alleles(&c) {
            runlog::decision("pgx_call", &g.name, "two copies", "the depth gives one copy, the reads show two alleles", json!({"positions": c.unexplained}));
            c = call_gene(g, reads, &w, ws, 2, Dup::default());
        }
        if let Some(n) = &cn {
            runlog::decision("pgx_call", &g.name, &format!("{} CYP2D6 copies", n.cyp2d6), "copies of CYP2D6 + CYP2D7 from depth, CYP2D6 among them from the reads with CYP2D6 bases at positions where the genes differ", json!(n));
            if n.cyp2d6 == 0 {
                c.equal.clear();
                c.alternatives.clear();
                c.unexplained.clear();
            }
        }
        // the untested alleles are looked up by their plain names, hybrids and copies come after
        let (plain, plain_equal) = (c.diplotype.clone(), c.equal.clone());
        let mut cn = cn;
        if let Some(n) = cn.as_mut().filter(|n| cyp2d6::hybrids_on() && (n.called() > 2 || n.hybrids() != (0, 0) || n.star13() > 0)) {
            // the call and its equals: as two copies they explain the reads alike, with the copies
            // shared out often not (*1/*2x2 against *34/*39x2). One that leaves more hybrids
            // without a partner or falls behind by SHARE_LOD goes
            let mut all: Vec<([String; 2], u32, f64)> = vec![];
            for (k, d) in std::iter::once(&plain).chain(&plain_equal).enumerate() {
                let s = c.shares.get(k);
                for x in s.map(|s| std::iter::once(Some(s.copies)).chain(s.next.map(Some)).collect()).unwrap_or(vec![None]) {
                    let times = std::array::from_fn(|i| match x { Some(x) if x[i] > 1 => format!("{}x{}", d[i], x[i]), _ => d[i].clone() });
                    let (d, left) = cyp2d6::name_hybrids(times, n);
                    all.push((d, left, s.map_or(0.0, |s| s.ll)));
                }
            }
            let left = all.iter().map(|x| x.1).min().unwrap_or(0);
            all.retain(|x| x.1 == left);
            let top = all.iter().map(|x| x.2).fold(f64::NEG_INFINITY, f64::max);
            all.retain(|x| x.2 > top - SHARE_LOD);
            let mut all = all.into_iter().map(|x| x.0);
            c.diplotype = all.next().unwrap_or(plain.clone());
            c.equal = all.collect();
            n.unnamed = Some(left);
            runlog::decision("pgx_call", &g.name, &c.diplotype.join("/"), "copies shared out between the alleles, *36 named with *10 and *68 with *4", json!({"alleles": plain, "whole_genes": n.called(), "star36_star68": n.hybrids(), "unnamed": left}));
        }
        if cn.as_ref().is_some_and(|n| cyp2d6::hybrids_on() && n.single_star36()) {
            for d in std::iter::once(&c.diplotype).chain(&c.equal).cloned().collect::<Vec<_>>() {
                if let Some(i) = d.iter().position(|a| a == "*10") {
                    let mut e = d.clone();
                    e[i] = "*36".to_string();
                    c.equal.push(e);
                }
            }
        }
        // more than two copies that are not named leave the phenotype open
        let open = cn.as_ref().is_some_and(|n| n.unnamed.map_or(n.cyp2d6 > 2, |x| x > 0));
        c.phenotype = if open || !c.three.is_empty() { None } else { phenotype::Table::load(o.defs, &g.name).map(|t| if c.combination { t.of_variants(&c.diplotype) } else { t.of(&c.diplotype, &c.equal) }) };
        // a gene that is gone has no reads by itself
        if cn.as_ref().is_none_or(|n| n.cyp2d6 > 0) && untested_open() {
            let t = phenotype::Table::load(o.defs, &g.name);
            let min = if cn.as_ref().is_some_and(|n| n.cyp2d6 == 1) { MIN_READS_ONE } else { MIN_READS };
            let named = std::mem::replace(&mut c.diplotype, plain);
            c.untested = untested(g, &c, t.as_ref(), min);
            c.diplotype = named;
            if !c.untested.is_empty() {
                runlog::decision("pgx_call", &g.name, "not determined", "too few reads at positions of alleles that would change the phenotype", json!({"min_reads": min, "alleles": c.untested, "positions": c.low_coverage, "read_as": c.diplotype}));
                c.read_as = Some(std::mem::replace(&mut c.diplotype, [UNKNOWN.to_string(), UNKNOWN.to_string()]));
                c.phenotype = None;
                c.lod = 0.0;
                c.equal.clear();
                c.alternatives.clear();
            }
        }
        c.copy_number = cn;
        if prior() && odds_on() && !c.combination && !c.equal.is_empty() {
            // the counts hold no *36: they come last and get no odds
            let n = c.equal.iter().position(|d| d.iter().any(|a| a == "*36")).unwrap_or(c.equal.len());
            c.equal_odds = equal_odds(&g.name, &c.diplotype, &c.equal[..n]);
        }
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
        let gl = genotype_lik(&[10, 10], READ_ERROR, None);
        assert!(gl[0][1] > gl[0][0] + 5.0 && gl[0][1] > gl[1][1] + 5.0);
    }

    #[test]
    fn a_variant_no_allele_names_costs_at_most_novel() {
        // 20 reference and 20 alt reads, both haplotypes reference by their definitions
        let gl = genotype_lik(&[20, 20], READ_ERROR, None);
        let g = novel_gain(&gl, &[0], &[0]);
        assert!((g - (gl[0][1] - NOVEL - gl[0][0])).abs() < 1e-9 && g > 10.0);
        // an allele that carries the alt explains it without cost
        assert_eq!(novel_gain(&gl, &[1], &[0]), 0.0);
        // an allele that needs the alt where the reads show none is not helped
        let gl = genotype_lik(&[30, 0], READ_ERROR, None);
        assert_eq!(novel_gain(&gl, &[1], &[0]), 0.0);
    }

    #[test]
    fn an_allele_of_two_variants_counts_once() {
        let names = ["Reference", "A", "A,B", "C"];
        let allows: [[usize; 3]; 4] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 0, 1]];
        // a position an allele does not name allows everything
        let alleles = (0..4).map(|i| defs::Named { name: names[i].into(), reference: i == 0, defined: 0, allows: allows[i].iter().map(|&x| if i == 0 || x > 0 { vec![x] } else { vec![0, 1] }).collect() }).collect();
        let g = defs::Gene { name: "DPYD".into(), chrom: "chr1".into(), version: String::new(), variants: vec![], alleles };
        let f = |n: [usize; 3]| {
            let v: Vec<VariantObs> = n.iter().enumerate().map(|(i, &n)| VariantObs { position: i, rsid: format!("rs{i}"), hgvs: String::new(), alleles: vec!["C".into(), "T".into()], reads: vec![20, 20], other_reads: 0, genotype: [[0, 0], [0, 1], [1, 1]][n], quality: 5.0 }).collect();
            let r = whole_alleles(&g, &v);
            [r.both, r.apart, r.one, r.rest].map(|x| x.join(" "))
        };
        assert_eq!(f([0, 0, 0]), ["", "", "", ""]);
        // HapB3 on one chromosome, not c.1129-5923C>G beside it
        assert_eq!(f([1, 1, 1]), ["", "", "A,B C", ""]);
        assert_eq!(f([2, 2, 0]), ["A,B", "", "", ""]);
        assert_eq!(f([1, 0, 0]), ["", "", "A", ""]);
        // one of the two variants alone is not the allele
        assert_eq!(f([0, 1, 0]), ["", "", "", "rs1"]);
        // the second A lies on the other chromosome
        assert_eq!(f([2, 1, 0]), ["", "A", "A,B", ""]);
    }

    #[test]
    fn stray_reads_do_not_open_every_choice() {
        // seven open positions with two options each (128 choices): two of them rest on one read
        let mut opts = vec![vec![0, 1]; 7];
        let mut obs = vec![vec![20, 18]; 7];
        obs[2] = vec![41, 1];
        obs[5] = vec![0, 0];
        drop_choices(&mut opts, &obs);
        assert_eq!(opts.iter().map(|x| x.len()).product::<usize>(), MAX_CHOICES);
        assert_eq!(opts[5].len(), 1);
        obs[5] = vec![37, 2];
        let mut opts = vec![vec![0, 1]; 7];
        drop_choices(&mut opts, &obs);
        assert_eq!((&opts[2], &opts[5]), (&vec![0], &vec![0, 1]));
    }

    #[test]
    fn one_copy_with_two_alleles_is_two_copies() {
        let call = |reads: [u32; 2], open: bool| {
            let g = defs::Gene { name: "CYP2D6".into(), chrom: "chr22".into(), version: String::new(), variants: vec![], alleles: vec![defs::Named { name: "*1".into(), reference: true, defined: 0, allows: vec![] }] };
            let mut c = call_gene(&g, &[], b"", 0, 1, Dup::default());
            c.variants = vec![VariantObs { position: 42_128_945, rsid: "rs3892097".into(), hgvs: String::new(), alleles: vec!["C".into(), "T".into()], reads: reads.to_vec(), other_reads: 0, genotype: [0, 1], quality: 5.0 }];
            c.unexplained = if open { vec!["rs3892097".into()] } else { vec![] };
            c
        };
        assert!(two_alleles(&call([17, 9], true)));
        // a few CYP2D7 reads, or a position the call explains
        assert!(!two_alleles(&call([17, 2], true)) && !two_alleles(&call([17, 9], false)));
    }

    #[test]
    fn an_allele_without_reads_is_not_ruled_out() {
        let var = |pos| defs::Variant { pos, rsid: String::new(), hgvs: pos.to_string(), alleles: vec!["A".into(), "G".into()] };
        let named = |n: &str, allows: Vec<Vec<usize>>| defs::Named { name: n.into(), reference: n == "*1", defined: 1, allows };
        let g = defs::Gene {
            name: "G".into(),
            chrom: "chr1".into(),
            version: String::new(),
            variants: vec![var(100), var(200)],
            alleles: vec![named("*1", vec![vec![0], vec![0]]), named("*2", vec![vec![1], vec![0]]), named("*3", vec![vec![1], vec![1]]), named("*4", vec![vec![0], vec![1]])],
        };
        let t = phenotype::Table::parse("*1\t*1\tNormal\t\n*1\t*2\tPoor\t\n*1\t*3\tPoor\t\n*1\t*4\tNormal\t\n");
        let obs = |a: u32, b: u32| {
            let v = |n| VariantObs { position: 0, rsid: String::new(), hgvs: String::new(), alleles: vec!["A".into(), "G".into()], reads: vec![n, 0], other_reads: 0, genotype: [0, 0], quality: 0.0 };
            let mut c = call_gene(&g, &[], b"", 0, 2, Dup::default());
            c.diplotype = ["*1".into(), "*1".into()];
            c.variants = vec![v(a), v(b)];
            c
        };
        // every position read: nothing is open
        assert!(untested(&g, &obs(30, 30), Some(&t), 5).is_empty());
        // no reads at 100: *2 is open; *3 is ruled out at 200
        assert_eq!(untested(&g, &obs(0, 30), Some(&t), 5), ["*2"]);
        // no reads at 200: *4 is open but leaves the phenotype as it is, unless no table says so
        assert!(untested(&g, &obs(30, 4), Some(&t), 5).is_empty());
        assert_eq!(untested(&g, &obs(30, 4), None, 5), ["*4"]);
        // no reads at all
        assert_eq!(untested(&g, &obs(0, 0), Some(&t), 5), ["*2", "*3"]);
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
        let gl = genotype_lik(&reads, INDEL_ERROR, None);
        assert!(gl[2][2] > gl[0][2]);
        let gl = genotype_lik(&reads, READ_ERROR, None);
        assert!(gl[0][2] > gl[2][2]);
    }

    #[test]
    fn three_alleles_on_three_copies() {
        // three positions, alleles A, B, C each with a base of its own, pairs of reads that show
        // one position; every position in a third of the reads
        let hap = |i: usize| (i, (0..3).map(|v| usize::from(v == i)).collect::<Vec<_>>());
        let haps: Vec<(usize, Vec<usize>)> = (0..3).map(hap).collect();
        let frags = |counts: [(u32, u32); 3]| -> Vec<Vec<(usize, usize)>> {
            counts.iter().enumerate().flat_map(|(v, &(r, a))| (0..r).map(move |_| vec![(v, 0)]).chain((0..a).map(move |_| vec![(v, 1)]))).collect()
        };
        let prob = |f: &[Vec<(usize, usize)>]| -> Vec<Vec<f64>> {
            haps.iter().map(|h| f.iter().map(|x| x.iter().map(|&(v, k)| if h.1[v] == k { 0.98 } else { 0.02 }).product()).collect()).collect()
        };
        let f = frags([(40, 20), (40, 20), (40, 20)]);
        assert_eq!(third_allele(&haps, &prob(&f), &f, 3), vec![0, 1, 2]);
        // A twice and B once: two are enough
        let f = frags([(20, 40), (40, 20), (60, 0)]);
        assert!(third_allele(&haps, &prob(&f), &f, 3).is_empty());
    }

    #[test]
    fn a_third_of_the_reads_is_a_variant_where_cyp2d7_is_rare() {
        // 1000G HG03797, 42126611: 41 and 20 reads
        let het = |e: f64| { let l = genotype_lik(&[41, 20], READ_ERROR, Some((1, e))); l[0][1] > l[0][0] };
        assert!(het(PARALOG_LOW) && !het(PARALOG_ERROR));
        assert_eq!((paralog_error(42_126_611), paralog_error(42_127_526)), (PARALOG_LOW, PARALOG_ERROR));
        // CYP4F2 rs4020346, 1000G HG00502: 32 and 10 reads, neither parent carries it
        let l = genotype_lik(&[32, 10], READ_ERROR, Some((1, PARALOG_ERROR)));
        assert!(l[0][0] > l[0][1]);
    }

    #[test]
    fn cyp2d7_base_reads_do_not_make_a_heterozygote() {
        // NA12400 (*4 with *68): 54 reads CYP2D6 base, 17 CYP2D7 base at 42127526
        let reads = [54, 17];
        let gl = genotype_lik(&reads, READ_ERROR, Some((1, PARALOG_ERROR)));
        assert!(gl[0][0] > gl[0][1]);
        let gl = genotype_lik(&reads, READ_ERROR, None);
        assert!(gl[0][1] > gl[0][0]);
        // a real heterozygote stays one: 21 and 22 reads (42128945 in the same sample)
        let gl = genotype_lik(&[22, 21], READ_ERROR, Some((1, PARALOG_ERROR)));
        assert!(gl[0][1] > gl[0][0] + 5.0);
        assert_eq!(cyp2d6::d7_base(42127526), Some(b'T'));
        assert_eq!(cyp2d6::d7_base(42128945), None);
    }

    #[test]
    fn equals_carry_their_odds() {
        let d = |a: &str, b: &str| [a.to_string(), b.to_string()];
        // *4 and *9 are rare: *1/*6 is hundreds of times more common
        let o = equal_odds("CYP2B6", &d("*1", "*6"), &[d("*4", "*9"), d("*1", "*1")]);
        assert!(o[0] > 100.0 && o[1] < 10.0, "{o:?}");
        assert!(equal_odds("CYP2D6", &d("*1", "*2x2"), &[d("*4", "*9")]).is_empty());
        assert!(equal_odds("NONE", &d("*1", "*2"), &[d("*4", "*9")]).is_empty());
    }

    #[test]
    fn an_open_allele_takes_one_base_per_position() {
        // an allele open at 20 positions (CYP2D6*4: 2^20 choices) against a fixed one; the reads
        // show the reference at the position that defines the open allele, so it must lose
        let n = 21;
        let variants: Vec<defs::Variant> = (0..n).map(|i| defs::Variant { pos: 1000 + 10 * i, rsid: format!("rs{i}"), hgvs: String::new(), alleles: vec!["C".into(), "T".into()] }).collect();
        let open = |core: usize| (0..n).map(|i| if i == 0 { vec![core] } else { vec![0, 1] }).collect::<Vec<_>>();
        let fixed = (0..n).map(|i| vec![usize::from((1..4).contains(&i))]).collect::<Vec<_>>();
        let alleles = vec![
            defs::Named { name: "*1".into(), allows: (0..n).map(|_| vec![0]).collect(), defined: n, reference: true },
            defs::Named { name: "*4".into(), allows: open(1), defined: 1, reference: false },
            defs::Named { name: "*9".into(), allows: fixed.clone(), defined: n, reference: false },
        ];
        let g = defs::Gene { name: "TEST".into(), chrom: "chr1".into(), version: String::new(), variants, alleles };
        // *1 and *9: heterozygous at 3 positions, 15 reads per chromosome and position; the open
        // allele has 2^3 choices where the reads show both bases
        let refwin = vec![b'A'; 1400];
        let mut w = refwin.clone();
        for v in &g.variants { w[v.pos - 1] = b'C'; }
        let mut reads = vec![];
        for (k, hap) in [vec![0usize; n], (0..n).map(|i| usize::from((1..4).contains(&i))).collect()].iter().enumerate() {
            let mut s = w.clone();
            for (i, v) in g.variants.iter().enumerate() { s[v.pos - 1] = if hap[i] == 1 { b'T' } else { b'C' }; }
            // short reads over one position each: no read links two positions
            for (i, v) in g.variants.iter().enumerate() {
                let p0 = v.pos - 1 - 14;
                for r in 0..15 {
                    reads.push((p0, vec![(Kind::Match, 30)], s[p0..p0 + 30].to_vec(), format!("r{k}_{i}_{r}").into_bytes()));
                }
            }
        }
        let c = call_gene(&g, &reads, &w, 0, 2, Dup::default());
        assert_eq!(c.diplotype, ["*1".to_string(), "*9".to_string()]);
        assert!(c.shares.is_empty());
        // three copies, *9 twice: twice as many reads of it
        let more: Vec<Kept> = reads.iter().filter(|r| r.3.starts_with(b"r1_")).map(|r| { let mut r = r.clone(); r.3.push(b'b'); r }).collect();
        let reads = [reads, more].concat();
        let c = call_gene(&g, &reads, &w, 0, 2, Dup { whole: 3, ..Dup::default() });
        assert_eq!(c.diplotype, ["*1".to_string(), "*9".to_string()]);
        assert_eq!((c.shares[0].copies, c.shares[0].next), ([1, 2], None));
    }
}
