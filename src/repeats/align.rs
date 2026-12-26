//! A read stretch against the structure of a locus (`(CAG)*CAACAG(CCG)*`): edit distance against
//! the cyclic graph of the units (mismatch, insertion and deletion cost 1 each), counting how
//! often each repeat unit is passed. The read stretch is what lies between the flanks (spanning
//! read) or after one flank (flanking read; the end is free and gives a lower bound).

use super::catalog::{fits, Segment};

/// a segment for the graph: letters, repeat, at least one copy
type Spec = (Vec<u8>, bool, bool);

#[derive(Clone, Debug, PartialEq)]
pub struct Parse {
    /// copies per repeat segment of the structure (full units passed)
    pub copies: Vec<u32>,
    /// edit cost of the best path
    pub cost: u32,
    /// for a free end: index (among the repeats) of the repeat the stretch ends in; its copies
    /// are a lower bound
    pub open: Option<usize>,
}

struct Graph {
    /// expected letter, segment index, position in the segment
    letter: Vec<u8>,
    seg: Vec<usize>,
    last: Vec<bool>,
    start_of: Vec<usize>,
    nseg: usize,
    repeat: Vec<bool>,
    skippable: Vec<bool>,
}

impl Graph {
    fn new(segs: &[Spec]) -> Graph {
        let mut g = Graph { letter: vec![], seg: vec![], last: vec![], start_of: vec![], nseg: segs.len(), repeat: vec![], skippable: vec![] };
        for (i, (seq, rep, plus)) in segs.iter().enumerate() {
            g.start_of.push(g.letter.len());
            g.repeat.push(*rep);
            g.skippable.push((*rep && !*plus) || seq.is_empty());
            for (j, &b) in seq.iter().enumerate() {
                g.letter.push(b);
                g.seg.push(i);
                g.last.push(j + 1 == seq.len());
            }
        }
        g
    }

    fn end(&self) -> usize {
        self.letter.len()
    }

    /// states reachable at the start of segment i without reading (empty repeats are skipped)
    fn entry(&self, mut i: usize) -> Vec<usize> {
        let mut v = vec![];
        loop {
            if i == self.nseg {
                v.push(self.end());
                return v;
            }
            if self.start_of.get(i).is_some_and(|&s| s < self.end() && self.seg[s] == i) {
                v.push(self.start_of[i]);
            }
            if !self.skippable[i] {
                return v;
            }
            i += 1;
        }
    }

    /// states after state s has been read (or deleted); the flag says a unit was completed
    fn next(&self, s: usize) -> Vec<(usize, bool)> {
        let i = self.seg[s];
        if !self.last[s] {
            return vec![(s + 1, false)];
        }
        let mut v: Vec<(usize, bool)> = vec![];
        if self.repeat[i] {
            v.push((self.start_of[i], true));
        }
        v.extend(self.entry(i + 1).into_iter().map(|t| (t, self.repeat[i])));
        v
    }
}

#[derive(Clone)]
struct Cell {
    cost: u32,
    copies: [u32; 4],
}

const INF: u32 = u32::MAX / 4;

/// cheaper, or as cheap with more copies in the earlier repeats: equal parses of an interrupted
/// repeat (a CAGA among CAGG in CNBP) are then split the same way in every read
fn better(c: u32, copies: &[u32; 4], cell: &Cell, rev: Option<usize>) -> bool {
    c < cell.cost
        || (c == cell.cost
            && match rev {
                // a stretch read backwards: the same preference in the order of the structure
                // (1000G HG02018 CNBP: CAGTCAGACAGACA from the right flank, the CAGT a read error,
                // was 3 CAGA where reads from the left and spanning reads gave 2)
                Some(n) => copies[..n].iter().rev().cmp(cell.copies[..n].iter().rev()) == std::cmp::Ordering::Greater,
                None => copies > &cell.copies,
            })
}

/// LOCI_STR_TIE_ORDER=0: a stretch read backwards prefers copies in the later repeats on a tie,
/// as before
fn tie_order() -> bool {
    std::env::var("LOCI_STR_TIE_ORDER").map(|v| v != "0").unwrap_or(true)
}

/// cheapest cell per state after the whole stretch is read. The successors of a state are worked
/// out once and two columns are kept: asking the graph at every cell and keeping every column was
/// a seventh of a repeats run (callgrind, 1000G HG00189)
fn run(g: &Graph, seq: &[u8], init: &[usize], rep_index: &[Option<usize>], rev: Option<usize>) -> Vec<Cell> {
    let n = g.end() + 1;
    // per state the next states, with the repeat whose unit is then complete
    let next: Vec<Vec<(usize, Option<usize>)>> = (0..g.end()).map(|s| g.next(s).into_iter().map(|(t, done)| (t, rep_index[g.seg[s]].filter(|&k| done && k < 4))).collect()).collect();
    let mut cur = vec![Cell { cost: INF, copies: [0; 4] }; n];
    let mut nx = cur.clone();
    for &s in init {
        cur[s].cost = 0;
    }
    let bump = |copies: &[u32; 4], done: Option<usize>| {
        let mut x = *copies;
        if let Some(k) = done {
            x[k] += 1;
        }
        x
    };
    for p in 0..=seq.len() {
        // deletions inside the column (repeat until nothing improves: cycles have positive cost)
        for _ in 0..4 {
            let mut changed = false;
            for s in 0..g.end() {
                if cur[s].cost >= INF {
                    continue;
                }
                for &(t, done) in &next[s] {
                    let c = cur[s].cost + 1;
                    if c > cur[t].cost {
                        continue;
                    }
                    let copies = bump(&cur[s].copies, done);
                    if better(c, &copies, &cur[t], rev) {
                        cur[t] = Cell { cost: c, copies };
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        if p == seq.len() {
            break;
        }
        let b = seq[p];
        nx.fill(Cell { cost: INF, copies: [0; 4] });
        for s in 0..g.end() {
            let here = &cur[s];
            if here.cost >= INF {
                continue;
            }
            // insertion: read a base, stay
            if better(here.cost + 1, &here.copies, &nx[s], rev) {
                nx[s] = Cell { cost: here.cost + 1, copies: here.copies };
            }
            let c = here.cost + if fits(g.letter[s], b) { 0 } else { 1 };
            for &(t, done) in &next[s] {
                if c > nx[t].cost {
                    continue;
                }
                let copies = bump(&here.copies, done);
                if better(c, &copies, &nx[t], rev) {
                    nx[t] = Cell { cost: c, copies };
                }
            }
        }
        std::mem::swap(&mut cur, &mut nx);
    }
    cur
}

fn segs_of(segments: &[Segment]) -> (Vec<Spec>, Vec<Option<usize>>) {
    let mut k = 0;
    let mut idx = vec![];
    let v = segments
        .iter()
        .map(|s| {
            idx.push(if s.repeat {
                k += 1;
                Some(k - 1)
            } else {
                None
            });
            (s.seq.clone(), s.repeat, s.at_least_one)
        })
        .collect();
    (v, idx)
}

/// a stretch between the two flanks: every base is explained by the structure
pub fn spanning(segments: &[Segment], seq: &[u8]) -> Option<Parse> {
    let (s, idx) = segs_of(segments);
    let g = Graph::new(&s);
    let d = run(&g, seq, &g.entry(0), &idx, None);
    let c = &d[g.end()];
    let nrep = idx.iter().flatten().count();
    (c.cost < INF).then(|| Parse { copies: c.copies[..nrep].to_vec(), cost: c.cost, open: None })
}

/// a stretch after the left flank that runs out inside the structure (free end)
pub fn from_left(segments: &[Segment], seq: &[u8]) -> Option<Parse> {
    free_end(segments, seq, false)
}

fn free_end(segments: &[Segment], seq: &[u8], backwards: bool) -> Option<Parse> {
    let (s, idx) = segs_of(segments);
    let g = Graph::new(&s);
    let nrep = idx.iter().flatten().count();
    let d = run(&g, seq, &g.entry(0), &idx, (backwards && tie_order()).then_some(nrep.min(4)));
    // the cheapest end; on a tie the one furthest into the structure
    let (best, cell) = d.iter().enumerate().take(g.end()).min_by(|a, b| a.1.cost.cmp(&b.1.cost).then(b.0.cmp(&a.0)))?;
    if cell.cost >= INF {
        return None;
    }
    let open = idx[g.seg[best]].or_else(|| (0..g.seg[best]).rev().find_map(|i| idx[i]));
    Some(Parse { copies: cell.copies[..nrep].to_vec(), cost: cell.cost, open })
}

/// a stretch before the right flank that starts inside the structure: the structure and the
/// stretch read backwards
pub fn from_right(segments: &[Segment], seq: &[u8]) -> Option<Parse> {
    let rev: Vec<Segment> = segments
        .iter()
        .rev()
        .map(|s| {
            let mut x = s.clone();
            x.seq.reverse();
            x
        })
        .collect();
    let r: Vec<u8> = seq.iter().rev().copied().collect();
    let mut p = free_end(&rev, &r, true)?;
    let nrep = p.copies.len();
    p.copies.reverse();
    p.open = p.open.map(|k| nrep - 1 - k);
    Some(p)
}

/// a read made of one repeat unit only (any start in the unit): edit cost against it
pub fn in_repeat(unit: &[u8], seq: &[u8]) -> u32 {
    in_repeat_within(unit, seq, INF)
}

/// the same, given up as soon as the cost is certain to exceed `limit` (then any value over it):
/// most reads near a locus do not lie in the repeat and show it after a few dozen bases
pub fn in_repeat_within(unit: &[u8], seq: &[u8], limit: u32) -> u32 {
    if unit.is_empty() || !irr_dp() {
        return in_repeat_graph(unit, seq);
    }
    // the same alignment with costs only on the u states of the unit cycle: the general graph
    // run carries copy counts for every cell and was half of a repeats run (callgrind, 1000G
    // HG00189: 9.2 of 17.6 G instructions, reads near a locus with neither flank)
    let u = unit.len();
    let next = |s: usize| if s + 1 < u { s + 1 } else { 0 };
    let mut cur = vec![0u32; u];
    let mut nx = vec![INF; u];
    for p in 0..=seq.len() {
        // deletions inside the column, as many passes as the graph run makes
        for _ in 0..4 {
            let mut changed = false;
            for s in 0..u {
                if cur[s] >= INF {
                    continue;
                }
                let (t, c) = (next(s), cur[s] + 1);
                if c < cur[t] {
                    cur[t] = c;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        if p == seq.len() {
            break;
        }
        // no step lowers the cost
        if limit < INF && cur.iter().all(|&c| c > limit) {
            return INF;
        }
        nx.iter_mut().for_each(|x| *x = INF);
        for s in 0..u {
            if cur[s] >= INF {
                continue;
            }
            nx[s] = nx[s].min(cur[s] + 1);
            let m = if fits(unit[s], seq[p]) { 0 } else { 1 };
            let t = next(s);
            nx[t] = nx[t].min(cur[s] + m);
        }
        std::mem::swap(&mut cur, &mut nx);
    }
    cur.into_iter().min().unwrap_or(INF)
}

/// LOCI_STR_IRR_DP=0: reads inside a repeat are aligned with the general graph run, as before
fn irr_dp() -> bool {
    std::env::var("LOCI_STR_IRR_DP").map(|v| v != "0").unwrap_or(true)
}

fn in_repeat_graph(unit: &[u8], seq: &[u8]) -> u32 {
    let s = vec![(unit.to_vec(), true, false)];
    let g = Graph::new(&s);
    let all: Vec<usize> = (0..unit.len()).collect();
    let d = run(&g, seq, &all, &[Some(0)], None);
    d.iter().take(g.end()).map(|c| c.cost).min().unwrap_or(INF)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seg(seq: &str, repeat: bool) -> Segment {
        Segment { seq: seq.as_bytes().to_vec(), repeat, at_least_one: false, id: String::new(), ref_start: 0, ref_end: 0, rare: false }
    }

    #[test]
    fn counts_units_of_htt() {
        let s = vec![seg("CAG", true), seg("CAACAG", false), seg("CCG", true)];
        let x = format!("{}CAACAG{}", "CAG".repeat(19), "CCG".repeat(7));
        assert_eq!(spanning(&s, x.as_bytes()).unwrap(), Parse { copies: vec![19, 7], cost: 0, open: None });
        // one sequencing error does not change the count
        let y = x.replacen("CAGCAGCAG", "CAGCTGCAG", 1);
        assert_eq!(spanning(&s, y.as_bytes()).unwrap().copies, vec![19, 7]);
        // a read that ends in the CAG run gives a lower bound on it
        let z = "CAG".repeat(30);
        let p = from_left(&s, z.as_bytes()).unwrap();
        assert_eq!((p.copies[0], p.open), (30, Some(0)));
        let p = from_right(&s, format!("{}CAACAG{}", "AG".to_string() + &"CAG".repeat(10), "CCG".repeat(8)).as_bytes()).unwrap();
        assert_eq!((p.copies[1], p.open), (8, Some(0)));
        assert_eq!(in_repeat(b"CAG", "AGCAGCAGCAGCAGCAGCA".as_bytes()), 0);
        assert!(in_repeat(b"CAG", b"ACGTTGCAAGTCCGATGCA") > 5);
    }

    #[test]
    fn a_tie_read_backwards_is_split_as_read_forwards() {
        // CNBP from the right flank: CA run, 2 CAGA, then CAGT (a read error, one off CAGG and
        // CAGA): the tie goes to the earlier repeat as in reads from the left
        let s = vec![seg("CAGG", true), seg("CAGA", true), seg("CA", true)];
        let x = format!("CAGGCAGTCAGACAGA{}", "CA".repeat(20));
        assert_eq!(from_right(&s, x.as_bytes()).unwrap().copies[1], 2);
    }

    #[test]
    fn in_repeat_matches_the_graph_run() {
        // pseudo-random reads with and without the unit, every unit of the catalog kinds
        let mut x: u64 = 12345;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for unit in ["CAG", "GGGGCC", "AAGGG", "CA", "A", "GCN", "AARRG", "CAGG"] {
            for _ in 0..300 {
                let n = 20 + (rnd() % 140) as usize;
                let pure = rnd() % 2 == 0;
                let seq: Vec<u8> = (0..n)
                    .map(|i| {
                        let r = rnd();
                        if pure && r % 10 != 0 {
                            let b = unit.as_bytes()[i % unit.len()];
                            if b"ACGT".contains(&b) { b } else { b"ACGT"[(r >> 8) as usize % 4] }
                        } else {
                            b"ACGT"[(r >> 8) as usize % 4]
                        }
                    })
                    .collect();
                let cost = in_repeat_graph(unit.as_bytes(), &seq);
                assert_eq!(in_repeat(unit.as_bytes(), &seq), cost, "{unit} {}", String::from_utf8_lossy(&seq));
                for limit in [0, 1, n as u32 / 12] {
                    let c = in_repeat_within(unit.as_bytes(), &seq, limit);
                    assert!(if cost <= limit { c == cost } else { c > limit });
                }
            }
        }
    }

    #[test]
    fn empty_repeat_and_iupac_units() {
        let s = vec![seg("A", true), seg("GAA", true)];
        assert_eq!(spanning(&s, "GAA".repeat(9).as_bytes()).unwrap().copies, vec![0, 9]);
        let r = vec![seg("AARRG", true)];
        assert_eq!(spanning(&r, b"AAAGGAAGAGAAAGG").unwrap().copies, vec![3]);
        let n = vec![seg("GCN", true)];
        assert_eq!(spanning(&n, b"GCAGCGGCTGCC").unwrap().copies, vec![4]);
    }
}
