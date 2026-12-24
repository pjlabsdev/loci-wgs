//! CYP2D6 copy number: how many whole CYP2D6 genes a sample carries (0 = *5/*5, 1 = one
//! chromosome without the gene (*5), 3 or more = duplication).
//!
//! CYP2D6 and its pseudogene CYP2D7 (13.7 kb upstream on GRCh38) are 94-97 % identical, so reads
//! of one land on the other with low mapping quality. Counting both genes together (every read,
//! any mapping quality) gives the total number of CYP2D6 + CYP2D7 copies; at the 130 positions
//! where the two reference genes differ, the share of reads with the CYP2D6 base then gives how
//! many of them are CYP2D6 (the approach of Cyrius, Chen et al. 2021).
use super::Kind;
use std::collections::HashMap;

/// contig and window read for the copy number (GRCh38, 0-based, end exclusive)
pub const CONTIG: &str = "chr22";
pub const WINDOW: (usize, usize) = (42_060_000, 42_200_000);
/// 1 kb bins (read starts) of single-copy sequence on both sides, as reference depth
const FLANK_BINS: [(usize, usize); 2] = [(42_062, 42_110), (42_160, 42_198)];
/// 1 kb bins over the CYP2D6 body and the CYP2D7 body
const GENE_BINS: [usize; 10] = [42_126, 42_127, 42_128, 42_129, 42_130, 42_140, 42_141, 42_142, 42_143, 42_144];
/// depth of each gene bin relative to the flank median in a sample with 2 + 2 copies: the median
/// over 599 1000 Genomes 30x samples (GC-rich CYP2D6 is read ~20 % deeper than the flanks)
const GENE_BIN_DEPTH: [f64; 10] = [1.205, 1.275, 1.146, 1.302, 1.04, 1.079, 1.131, 1.209, 1.187, 1.088];
/// positions (1-based) where the CYP2D6 and the CYP2D7 reference differ: CYP2D6 position and
/// base, CYP2D7 position and base (reference sequences aligned against each other)
const SITES: &str = include_str!("cyp2d6_sites.tsv");
/// a base CYP2D7 often carries though its reference does not (CYP2D6 position, base), read on CYP2D6
/// as those above. 42127512T defines *122: of 437 samples of 1000 Genomes with two copies 124 show
/// it in 6-25 % of the reads, 5 in 25-35 % and none in more, so none carries it on CYP2D6; it was
/// called in 8, none of them passed on in the 200 trios
pub const D7_COMMON: &[(usize, u8)] = &[(42_127_512, b'T')];
/// three stretches of CYP2D6 (1-based, the gene runs on the minus strand): exon 9 with its 3'
/// side, the body, and exon 1 with the 5' side. Hybrids with CYP2D7 carry CYP2D7 sequence in one
/// end: *36 in exon 9, *68 everywhere but exon 1, *13 at the 5' side
const EXON9: (usize, usize) = (42_126_000, 42_127_300);
const BODY: (usize, usize) = (42_127_300, 42_130_400);
pub const EXON1: (usize, usize) = (42_130_400, 42_132_000);
/// the body with LOCI_PGX_CYP2D6_HYBRID=0
const BODY_BEFORE: (usize, usize) = (42_127_000, 42_130_400);
/// log10 likelihood an end of the gene needs over the body copy number to count as a hybrid
const HYBRID_LOD: f64 = 2.0;

/// LOCI_PGX_CYP2D6_CN=0: CYP2D6 called as two copies, as before
pub fn enabled() -> bool {
    std::env::var("LOCI_PGX_CYP2D6_CN").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_PGX_CYP2D6_HYBRID=0: at most two copies in the diplotype and no hybrid names, as before
pub fn hybrids_on() -> bool {
    std::env::var("LOCI_PGX_CYP2D6_HYBRID").map(|v| v != "0").unwrap_or(true)
}

fn sites() -> Vec<(usize, u8, usize, u8)> {
    sites_with_use().into_iter().map(|s| (s.0, s.1, s.2, s.3)).collect()
}

/// the sites and whether they count for the copy number: 83 of 130, those where 1000G samples
/// with 2 + 2 copies show half the reads with the CYP2D6 base (median 0.47-0.53, 5 % and 95 %
/// quantile 0.36-0.62) and 42126022, which *36 carriers among them pull low; at the others a
/// common variant of CYP2D6 or CYP2D7 is the other gene's base (CYP2D6 4180G>C at 42126611: CYP2D6 base in 24 % of the reads)
fn sites_with_use() -> Vec<(usize, u8, usize, u8, bool)> {
    SITES.lines().filter_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        Some((f.first()?.parse().ok()?, *f.get(1)?.as_bytes().first()?, f.get(2)?.parse().ok()?, *f.get(3)?.as_bytes().first()?, f.get(4) == Some(&"1")))
    }).collect()
}

/// the CYP2D7 base at a CYP2D6 position (1-based) where the reference genes differ
pub fn d7_base(pos: usize) -> Option<u8> {
    sites().into_iter().find(|s| s.0 == pos).map(|s| s.3)
}

/// read counts gathered in one pass
#[derive(Default)]
pub struct Counts {
    bins: HashMap<usize, u32>,
    bases: HashMap<usize, [u32; 4]>,
}

impl Counts {
    pub fn new() -> Counts {
        let mut c = Counts::default();
        for (a, _, b, _) in sites() {
            c.bases.insert(a, [0; 4]);
            c.bases.insert(b, [0; 4]);
        }
        c
    }
    /// one primary, non-duplicate read on the contig (any mapping quality)
    pub fn add(&mut self, pos: usize, cigar: &[(Kind, usize)], seq: &[u8]) {
        if pos < WINDOW.0 || pos >= WINDOW.1 {
            return;
        }
        *self.bins.entry(pos / 1000).or_default() += 1;
        let (mut rp, mut qp) = (pos + 1, 0usize);
        for &(k, n) in cigar {
            match k {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for i in 0..n {
                        if let Some(c) = self.bases.get_mut(&(rp + i)) {
                            if let Some(j) = seq.get(qp + i).and_then(|b| b"ACGT".iter().position(|x| x == &b.to_ascii_uppercase())) {
                                c[j] += 1;
                            }
                        }
                    }
                    rp += n;
                    qp += n;
                }
                Kind::Insertion | Kind::SoftClip => qp += n,
                Kind::Deletion | Kind::Skip => rp += n,
                _ => {}
            }
        }
    }
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct CopyNumber {
    /// CYP2D6 + CYP2D7 copies from depth, and its nearest whole number
    pub total_depth: f64,
    pub total: u32,
    /// reads with the CYP2D6 base and with the CYP2D7 base at the differing positions of the body
    pub body_reads: [u32; 2],
    /// copies with the CYP2D6 body (whole genes and *36)
    pub cyp2d6: u32,
    /// copies with CYP2D6 exon 9 (fewer than the body: *36) and with CYP2D6 exon 1 (more: *68,
    /// fewer: *13)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exon9: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exon1: Option<u32>,
    /// hybrid copies the diplotype does not name: *36 without a *10, *68 without a *4
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unnamed: Option<u32>,
}

impl CopyNumber {
    /// hybrid copies *36 (CYP2D7 exon 9) and *68 (CYP2D6 exon 1 only), only with more than 4
    /// copies in all (the tandems *36+*10 and *68+*4): exon 9 and exon 1 have 3 and 18 sites, a
    /// single copy off there at 4 copies was mostly noise (1000G: *2/*36 beside parents without
    /// *36). *13 (CYP2D7 5' side) is not named
    pub fn hybrids(&self) -> (u32, u32) {
        if self.total < 5 {
            return (0, 0);
        }
        (self.cyp2d6.saturating_sub(self.exon9.unwrap_or(self.cyp2d6)), self.exon1.unwrap_or(self.cyp2d6).saturating_sub(self.cyp2d6))
    }
    /// whole genes: copies with the CYP2D6 body without *36
    pub fn called(&self) -> u32 {
        self.cyp2d6 - self.hybrids().0
    }
}

/// a diplotype with the hybrids named: *36 takes copies of *10 (*36+*10, the tandem of East
/// Asia), *68 goes in front of *4 (*68+*4); duplicated alleles are written *2x2. Also how many
/// hybrid copies found no partner. The partner is no assumption of the count: of 599 samples of
/// 1000 Genomes 42 of 43 with *36 carry a *10 and 16 of 17 with *68 a *4
pub fn name_hybrids(d: [String; 2], c: &CopyNumber) -> ([String; 2], u32) {
    let (n36, n68) = c.hybrids();
    let mut left = 0;
    let split = |a: &str| -> (String, u32) {
        match a.rsplit_once('x') {
            Some((n, k)) if k.parse::<u32>().is_ok() => (n.to_string(), k.parse().unwrap()),
            _ => (a.to_string(), 1),
        }
    };
    let times = |n: &str, k: u32| if k >= 2 { format!("{n}x{k}") } else { n.to_string() };
    let mut out = d.clone();
    // *36 sits in tandem with *10: one per *10 haplotype in turn (1000G KHV trios with *36+*10
    // from each parent); without a *10 the shortfall in exon 9 stays unnamed
    let tens: Vec<usize> = (0..2).filter(|&i| split(&out[i]).0 == "*10").collect();
    if !tens.is_empty() {
        let mut add = [0u32; 2];
        for k in 0..n36 as usize {
            add[tens[k % tens.len()]] += 1;
        }
        for i in 0..2 {
            if add[i] > 0 {
                out[i] = format!("{}+{}", times("*36", add[i]), out[i]);
            }
        }
    } else {
        left += n36;
    }
    // *68 sits in tandem with *4; elsewhere it is left unnamed
    if n68 > 0 {
        if let Some(i) = out.iter().position(|a| split(a).0 == "*4") {
            out[i] = format!("{}+{}", times("*68", n68), out[i]);
        } else {
            left += n68;
        }
    }
    (out, left)
}

/// copies from the counts; None when the flanks have no reads
pub fn copy_number(c: &Counts) -> Option<CopyNumber> {
    let mut flank: Vec<u32> = FLANK_BINS.iter().flat_map(|&(a, b)| (a..b).map(|k| c.bins.get(&k).copied().unwrap_or(0))).collect();
    flank.sort_unstable();
    let m = flank[flank.len() / 2] as f64;
    if m < 1.0 {
        return None;
    }
    let total_depth = 4.0 * GENE_BINS.iter().zip(GENE_BIN_DEPTH).map(|(b, e)| c.bins.get(b).copied().unwrap_or(0) as f64 / (m * e)).sum::<f64>() / GENE_BINS.len() as f64;
    let total = total_depth.round().max(0.0) as u32;
    let idx = |b: u8| b"ACGT".iter().position(|&x| x == b).unwrap_or(0);
    let (mut d6, mut d7) = (0u32, 0u32);
    let mut per: [Vec<(u32, u32)>; 3] = [vec![], vec![], vec![]];
    let on = hybrids_on();
    for (a, ba, b, bb, used) in sites_with_use() {
        let parts = if on { [EXON9, BODY, EXON1] } else { [(0, 0), BODY_BEFORE, (0, 0)] };
        let Some(r) = parts.iter().position(|&(lo, hi)| a >= lo && a < hi) else { continue };
        if on && !used {
            continue;
        }
        let (x, y) = (c.bases[&a], c.bases[&b]);
        let s6 = x[idx(ba)] + y[idx(ba)];
        let s7 = x[idx(bb)] + y[idx(bb)];
        if r == 1 {
            d6 += s6;
            d7 += s7;
        }
        per[r].push((s6, s7));
    }
    // log10 likelihood of k CYP2D6 copies among `total` for the base counts of a stretch
    let ll = |per: &[(u32, u32)], k: u32| -> f64 {
        let p = if total == 0 { 0.02 } else { (k as f64 / total as f64).clamp(0.02, 0.98) };
        per.iter().map(|&(a, b)| a as f64 * p.log10() + b as f64 * (1.0 - p).log10()).sum()
    };
    let copies = |per: &[(u32, u32)]| (0..=total).fold((f64::NEG_INFINITY, 0u32), |m, k| if ll(per, k) > m.0 { (ll(per, k), k) } else { m }).1;
    let body = copies(&per[1]);
    // an end differs from the body only when that is 100 times likelier (exon 9 has 4 sites:
    // 1000G NA19190, 6 copies, was 3 at exon 9 against 4 in the body by 3.6 with 3 sites and
    // 0.6 with 4, and its son showed no *36)
    let end = |per: &[(u32, u32)]| {
        let k = copies(per);
        if ll(per, k) - ll(per, body) >= HYBRID_LOD { k } else { body }
    };
    Some(CopyNumber { total_depth, total, body_reads: [d6, d7], cyp2d6: body, exon9: on.then(|| end(&per[0])), exon1: on.then(|| end(&per[2])), unnamed: None })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(flank: u32, gene: f64, d6_share: f64) -> Counts {
        let mut c = Counts::new();
        for &(a, b) in &FLANK_BINS {
            for k in a..b {
                c.bins.insert(k, flank);
            }
        }
        for (b, e) in GENE_BINS.iter().zip(GENE_BIN_DEPTH) {
            c.bins.insert(*b, (flank as f64 * e * gene).round() as u32);
        }
        let idx = |b: u8| b"ACGT".iter().position(|&x| x == b).unwrap();
        for (a, ba, _, bb) in sites() {
            let n = 40.0;
            let e = c.bases.get_mut(&a).unwrap();
            e[idx(ba)] = (n * d6_share).round() as u32;
            e[idx(bb)] = (n * (1.0 - d6_share)).round() as u32;
        }
        c
    }

    #[test]
    fn deletion_and_duplication_are_counted() {
        // 2 + 2 copies: depth as the flanks (times the GC factor), half the reads CYP2D6
        let c = copy_number(&sample(500, 1.0, 0.5)).unwrap();
        assert_eq!((c.total, c.cyp2d6), (4, 2));
        // *5 on one chromosome: 1 + 2 copies
        let c = copy_number(&sample(500, 0.75, 1.0 / 3.0)).unwrap();
        assert_eq!((c.total, c.cyp2d6), (3, 1));
        // *5/*5: only CYP2D7
        let c = copy_number(&sample(500, 0.5, 0.0)).unwrap();
        assert_eq!((c.total, c.cyp2d6), (2, 0));
        // a duplication: 3 + 2
        let c = copy_number(&sample(500, 1.25, 0.6)).unwrap();
        assert_eq!((c.total, c.cyp2d6), (5, 3));
        assert_eq!(c.hybrids(), (0, 0));
    }

    #[test]
    fn hybrids_are_named() {
        let cn = |cyp2d6, exon9, exon1| CopyNumber { total_depth: 5.0, total: 5, body_reads: [0, 0], cyp2d6, exon9: Some(exon9), exon1: Some(exon1), unnamed: None };
        let d = |a: &str, b: &str| [a.to_string(), b.to_string()];
        // *36+*10 with *1: three body copies, two with CYP2D6 exon 9
        assert_eq!(cn(3, 2, 3).called(), 2);
        assert_eq!(name_hybrids(d("*1", "*10"), &cn(3, 2, 3)), (d("*1", "*36+*10"), 0));
        // *68+*4 with *9: two body copies, three with CYP2D6 exon 1
        assert_eq!(name_hybrids(d("*4", "*9"), &cn(2, 2, 3)), (d("*68+*4", "*9"), 0));
        // one *36 for each *10, none without *10, *68 only with *4
        assert_eq!(name_hybrids(d("*10", "*10"), &cn(4, 2, 4)), (d("*36+*10", "*36+*10"), 0));
        assert_eq!(name_hybrids(d("*1", "*1"), &cn(3, 2, 3)), (d("*1", "*1"), 1));
        assert_eq!(name_hybrids(d("*2", "*9"), &cn(2, 2, 3)), (d("*2", "*9"), 1));
        // a whole duplication stays
        assert_eq!(name_hybrids(d("*1", "*2x2"), &cn(3, 3, 3)), (d("*1", "*2x2"), 0));
    }

    #[test]
    fn no_flank_reads_no_copy_number() {
        assert!(copy_number(&Counts::new()).is_none());
    }
}
