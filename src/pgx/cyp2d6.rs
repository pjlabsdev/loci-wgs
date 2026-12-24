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
/// the gene body between exon 9 and exon 1 (1-based positions of the CYP2D6 sites): the part that
/// hybrids with CYP2D7 (*36 exon 9, *68 and *13 at the 5' end) leave whole
const BODY: (usize, usize) = (42_127_000, 42_130_400);

/// LOCI_PGX_CYP2D6_CN=0: CYP2D6 called as two copies, as before
pub fn enabled() -> bool {
    std::env::var("LOCI_PGX_CYP2D6_CN").map(|v| v != "0").unwrap_or(true)
}

fn sites() -> Vec<(usize, u8, usize, u8)> {
    SITES.lines().filter_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        Some((f.first()?.parse().ok()?, *f.get(1)?.as_bytes().first()?, f.get(2)?.parse().ok()?, *f.get(3)?.as_bytes().first()?))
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
    /// whole CYP2D6 genes
    pub cyp2d6: u32,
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
    let mut per: Vec<(u32, u32)> = vec![];
    for (a, ba, b, bb) in sites() {
        if a < BODY.0 || a >= BODY.1 {
            continue;
        }
        let (x, y) = (c.bases[&a], c.bases[&b]);
        let s6 = x[idx(ba)] + y[idx(ba)];
        let s7 = x[idx(bb)] + y[idx(bb)];
        d6 += s6;
        d7 += s7;
        per.push((s6, s7));
    }
    // the number of CYP2D6 copies among `total` that explains the base counts best
    let mut best = (f64::NEG_INFINITY, 0u32);
    for k in 0..=total {
        let p = if total == 0 { 0.02 } else { (k as f64 / total as f64).clamp(0.02, 0.98) };
        let ll: f64 = per.iter().map(|&(a, b)| a as f64 * p.ln() + b as f64 * (1.0 - p).ln()).sum();
        if ll > best.0 {
            best = (ll, k);
        }
    }
    Some(CopyNumber { total_depth, total, body_reads: [d6, d7], cyp2d6: best.1 })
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
    }

    #[test]
    fn no_flank_reads_no_copy_number() {
        assert!(copy_number(&Counts::new()).is_none());
    }
}
