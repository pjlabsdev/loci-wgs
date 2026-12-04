//! Base counts at a sparse set of known positions (Y markers, pharmacogene sites) along a contig.
//! Positions are 0-based and sorted; every aligned block of a read is matched against them by
//! binary search, so a whole chromosome with a few hundred thousand sites costs one pass.

use crate::input::{Read, FLAG_DUP, FLAG_QCFAIL, FLAG_REVERSE, FLAG_SECONDARY, FLAG_SUPPL};
use crate::pileup::{base_index, Filters, ReadCounts};
use noodles::sam::alignment::record::cigar::op::Kind;

pub struct SitePileup {
    /// sorted, unique, 0-based
    pub pos: Vec<u32>,
    /// [site][strand][A, C, G, T]
    pub counts: Vec<[[u32; 4]; 2]>,
    pub reads: ReadCounts,
}

impl SitePileup {
    pub fn new(mut pos: Vec<u32>) -> Self {
        pos.sort_unstable();
        pos.dedup();
        let n = pos.len();
        SitePileup { pos, counts: vec![[[0; 4]; 2]; n], reads: ReadCounts::default() }
    }

    pub fn index(&self, p: u32) -> Option<usize> {
        self.pos.binary_search(&p).ok()
    }

    /// reads per base at site `i`, both strands together
    pub fn bases(&self, i: usize) -> [u32; 4] {
        let c = &self.counts[i];
        [c[0][0] + c[1][0], c[0][1] + c[1][1], c[0][2] + c[1][2], c[0][3] + c[1][3]]
    }

    pub fn add(&mut self, r: &Read, f: &Filters) {
        self.reads.seen += 1;
        if r.flags & (FLAG_SECONDARY | FLAG_SUPPL) != 0 {
            self.reads.secondary_or_supplementary += 1;
            return;
        }
        if r.flags & FLAG_DUP != 0 {
            self.reads.duplicate += 1;
            return;
        }
        if r.flags & FLAG_QCFAIL != 0 {
            self.reads.qc_fail += 1;
            return;
        }
        if r.mapq < f.min_mapq {
            self.reads.low_mapq += 1;
            return;
        }
        self.reads.used += 1;
        let strand = usize::from(r.flags & FLAG_REVERSE != 0);
        let mut rp = r.pos;
        let mut qp = 0usize;
        for &(k, len) in &r.cigar {
            match k {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    let lo = self.pos.partition_point(|&p| (p as usize) < rp);
                    let mut i = lo;
                    while i < self.pos.len() && (self.pos[i] as usize) < rp + len {
                        let off = self.pos[i] as usize - rp;
                        if r.qual.get(qp + off).is_some_and(|&q| q >= f.min_baseq) {
                            if let Some(b) = base_index(r.seq[qp + off]) {
                                self.counts[i][strand][b] += 1;
                            }
                        }
                        i += 1;
                    }
                    rp += len;
                    qp += len;
                }
                Kind::Deletion | Kind::Skip => rp += len,
                Kind::Insertion | Kind::SoftClip => qp += len,
                Kind::HardClip | Kind::Pad => {}
            }
        }
    }
}
