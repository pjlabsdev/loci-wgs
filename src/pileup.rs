//! Pileup over one short contig (chrM) or a window: per position and strand the count of A, C, G,
//! T and deletions, plus every insertion and deletion event with its exact place and content, so
//! that callers can normalise them. Reads are filtered first; each filter is counted.

use crate::input::{Read, FLAG_DUP, FLAG_QCFAIL, FLAG_REVERSE, FLAG_SECONDARY, FLAG_SUPPL};
use noodles::sam::alignment::record::cigar::op::Kind;
use std::collections::BTreeMap;

pub const A: usize = 0;
pub const C: usize = 1;
pub const G: usize = 2;
pub const T: usize = 3;
pub const DEL: usize = 4;

pub fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(A),
        b'C' | b'c' => Some(C),
        b'G' | b'g' => Some(G),
        b'T' | b't' => Some(T),
        _ => None,
    }
}

pub const BASES: [u8; 4] = *b"ACGT";

#[derive(Clone, Copy, Debug)]
pub struct Filters {
    pub min_mapq: u8,
    pub min_baseq: u8,
}

/// an insertion or deletion as the aligner placed it (0-based reference coordinates)
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Event {
    /// `len` reference bases from `pos` are missing
    Del { pos: usize, len: usize },
    /// `seq` is inserted after reference position `pos`
    Ins { pos: usize, seq: Vec<u8> },
}

#[derive(Default, Clone, Debug, serde::Serialize)]
pub struct ReadCounts {
    pub seen: u64,
    pub secondary_or_supplementary: u64,
    pub duplicate: u64,
    pub qc_fail: u64,
    pub low_mapq: u64,
    pub used: u64,
}

pub struct Pileup {
    pub start: usize,
    /// [position - start][strand][A, C, G, T, DEL]
    pub counts: Vec<[[u32; 5]; 2]>,
    /// events with their count per strand
    pub events: BTreeMap<Event, [u32; 2]>,
    pub reads: ReadCounts,
}

impl Pileup {
    pub fn new(start: usize, len: usize) -> Self {
        Pileup { start, counts: vec![[[0; 5]; 2]; len], events: BTreeMap::new(), reads: ReadCounts::default() }
    }

    /// depth at a position: bases that passed the quality filter plus deletions
    pub fn depth(&self, pos: usize) -> u32 {
        let c = &self.counts[pos - self.start];
        c[0].iter().sum::<u32>() + c[1].iter().sum::<u32>()
    }

    pub fn allele(&self, pos: usize, a: usize) -> [u32; 2] {
        let c = &self.counts[pos - self.start];
        [c[0][a], c[1][a]]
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
        let end = self.start + self.counts.len();
        let mut rp = r.pos;
        let mut qp = 0usize;
        let n = r.cigar.len();
        for (i, &(k, len)) in r.cigar.iter().enumerate() {
            match k {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for j in 0..len {
                        let p = rp + j;
                        if p >= self.start && p < end && r.qual.get(qp + j).is_some_and(|&q| q >= f.min_baseq) {
                            if let Some(b) = base_index(r.seq[qp + j]) {
                                self.counts[p - self.start][strand][b] += 1;
                            }
                        }
                    }
                    rp += len;
                    qp += len;
                }
                Kind::Deletion => {
                    // an indel at the very end of a read is not trusted (no anchor on one side)
                    let anchored = i > 0 && i + 1 < n;
                    for j in 0..len {
                        let p = rp + j;
                        if p >= self.start && p < end {
                            self.counts[p - self.start][strand][DEL] += 1;
                        }
                    }
                    if anchored && rp >= self.start && rp + len <= end {
                        self.events.entry(Event::Del { pos: rp, len }).or_insert([0, 0])[strand] += 1;
                    }
                    rp += len;
                }
                Kind::Insertion => {
                    let anchored = i > 0 && i + 1 < n && qp > 0;
                    let good = r.qual[qp..qp + len].iter().all(|&q| q >= f.min_baseq);
                    if anchored && good && rp > self.start && rp <= end {
                        let seq = r.seq[qp..qp + len].to_ascii_uppercase();
                        self.events.entry(Event::Ins { pos: rp - 1, seq }).or_insert([0, 0])[strand] += 1;
                    }
                    qp += len;
                }
                Kind::SoftClip => qp += len,
                Kind::Skip => rp += len,
                Kind::HardClip | Kind::Pad => {}
            }
        }
    }
}
