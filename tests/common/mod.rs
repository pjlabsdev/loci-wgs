//! Test data made on the fly: reads simulated from the rCRS (GenBank NC_012920, public domain) with
//! known variants, written as a BAM, and a small tree in the PhyloTree layout.

#![allow(dead_code)]

use noodles::sam::alignment::record::cigar::op::{Kind, Op};
use noodles::sam::alignment::record_buf::{Cigar, QualityScores, Sequence};
use noodles::sam::alignment::RecordBuf;
use std::path::{Path, PathBuf};

pub fn rcrs() -> Vec<u8> {
    let s = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/rcrs.fasta")).unwrap();
    s.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.trim().bytes()).collect()
}

pub enum Ev {
    /// 1-based position, new base
    Snv(usize, u8),
    /// delete `len` bases starting at 1-based position
    Del(usize, usize),
    /// insert bases after 1-based position
    Ins(usize, &'static [u8]),
}

/// the haplotype and, for each of its bases, the 0-based reference position (None = inserted)
fn haplotype(r: &[u8], evs: &[Ev]) -> (Vec<u8>, Vec<Option<usize>>) {
    let mut seq = Vec::new();
    let mut map = Vec::new();
    let mut i = 0;
    while i < r.len() {
        let p1 = i + 1;
        if let Some(Ev::Del(_, l)) = evs.iter().find(|e| matches!(e, Ev::Del(p, _) if *p == p1)) {
            i += l;
            continue;
        }
        let b = evs.iter().find_map(|e| match e {
            Ev::Snv(p, b) if *p == p1 => Some(*b),
            _ => None,
        });
        seq.push(b.unwrap_or(r[i]));
        map.push(Some(i));
        if let Some(Ev::Ins(_, s)) = evs.iter().find(|e| matches!(e, Ev::Ins(p, _) if *p == p1)) {
            for &c in s.iter() {
                seq.push(c);
                map.push(None);
            }
        }
        i += 1;
    }
    (seq, map)
}

fn cigar_of(map: &[Option<usize>]) -> (usize, Vec<Op>) {
    let start = map.iter().find_map(|x| *x).unwrap();
    let mut ops: Vec<Op> = Vec::new();
    let push = |k: Kind, n: usize, ops: &mut Vec<Op>| {
        if let Some(last) = ops.last_mut() {
            if last.kind() == k {
                *last = Op::new(k, last.len() + n);
                return;
            }
        }
        ops.push(Op::new(k, n));
    };
    let mut prev: Option<usize> = None;
    for m in map {
        match m {
            Some(p) => {
                if let Some(q) = prev {
                    if *p > q + 1 {
                        push(Kind::Deletion, p - q - 1, &mut ops);
                    }
                }
                push(Kind::Match, 1, &mut ops);
                prev = Some(*p);
            }
            None => push(Kind::Insertion, 1, &mut ops),
        }
    }
    (start, ops)
}

/// write a BAM of 150-base reads every `step` bases on both strands; `minor` = (1-based position,
/// base, every k-th read) gives a heteroplasmy
pub fn write_bam(path: &Path, evs: &[Ev], step: usize, minor: Option<(usize, u8, usize)>) {
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::header::record::value::{map::ReferenceSequence, Map};
    let r = rcrs();
    let (hap, map) = haplotype(&r, evs);
    let header = noodles::sam::Header::builder()
        .add_reference_sequence("chrM", Map::<ReferenceSequence>::new(std::num::NonZeroUsize::new(16569).unwrap()))
        .build();
    let mut w = noodles::bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&header).unwrap();
    let len = 150;
    let mut n = 0usize;
    let mut s = 0;
    while s + len <= hap.len() {
        for rev in [false, true] {
            n += 1;
            let mut seq = hap[s..s + len].to_vec();
            let m = &map[s..s + len];
            // reads must start and end on a reference base
            if m[0].is_none() || m[len - 1].is_none() {
                continue;
            }
            if let Some((p, b, k)) = minor {
                if n.is_multiple_of(k) {
                    if let Some(j) = m.iter().position(|x| *x == Some(p - 1)) {
                        seq[j] = b;
                    }
                }
            }
            let (start, ops) = cigar_of(m);
            let mut flags = noodles::sam::alignment::record::Flags::empty();
            if rev {
                flags |= noodles::sam::alignment::record::Flags::REVERSE_COMPLEMENTED;
            }
            let rec = RecordBuf::builder()
                .set_name(format!("r{n}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(noodles::core::Position::new(start + 1).unwrap())
                .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
                .set_cigar(Cigar::from(ops))
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(vec![35u8; len]))
                .build();
            w.write_alignment_record(&header, &rec).unwrap();
        }
        s += step;
    }
    w.try_finish().unwrap();
}

/// a small tree in the PhyloTree layout, with the rCRS
pub fn write_tree(dir: &Path) {
    std::fs::create_dir_all(dir).unwrap();
    let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<phylotree>
<haplogroup name="H2a2a1">
 <details accessionNr="" reference=""></details>
 <haplogroup name="H2a2a1a"><details><poly>15314A</poly></details></haplogroup>
 <haplogroup name="H2a2a"><details><poly>263G</poly></details>
  <haplogroup name="H2a2"><details><poly>8860G</poly><poly>15326G</poly></details>
   <haplogroup name="H2a"><details><poly>750G</poly></details>
    <haplogroup name="H1"><details><poly>3010A</poly></details></haplogroup>
    <haplogroup name="H"><details><poly>1438G</poly><poly>4769G</poly></details>
     <haplogroup name="HV"><details><poly>2706G</poly><poly>7028T</poly></details></haplogroup>
    </haplogroup>
   </haplogroup>
  </haplogroup>
 </haplogroup>
</haplogroup>
</phylotree>
"#;
    std::fs::write(dir.join("tree.xml"), xml).unwrap();
    let w: String = ["15314A", "263G", "8860G", "15326G", "750G", "3010A", "1438G", "4769G", "2706G", "7028T"].iter().map(|p| format!("{p}\t1.0\t1.0\t1.0\t1.0\t1.0\n")).collect();
    std::fs::write(dir.join("weights.txt"), w).unwrap();
    std::fs::write(dir.join("rules.csv"), "error,expected\n").unwrap();
    std::fs::write(dir.join("tree.yaml"), "id: test-tree\nversion: 1\nhotspots:\n  - \"315.1C\"\n  - \"309.1C\"\n  - \"523d\"\n  - \"524d\"\n").unwrap();
    std::fs::copy(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/rcrs.fasta"), dir.join("rcrs.fasta")).unwrap();
}

pub fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("lociwgs_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// the sample of the tests: haplogroup H of the small tree, plus an AC deletion placed at the
/// 5' end of its repeat, a C insertion at the 5' end of the C run and a 20 % heteroplasmy
pub fn sample(dir: &Path) -> (PathBuf, PathBuf) {
    let bam = dir.join("s.bam");
    let evs = [
        Ev::Snv(73, b'G'),
        Ev::Snv(263, b'G'),
        Ev::Snv(750, b'G'),
        Ev::Snv(1438, b'G'),
        Ev::Snv(4769, b'G'),
        Ev::Snv(8860, b'G'),
        Ev::Snv(15326, b'G'),
        Ev::Del(515, 2),
        Ev::Ins(303, b"C"),
    ];
    write_bam(&bam, &evs, 3, Some((16093, b'C', 5)));
    let tree = dir.join("tree");
    write_tree(&tree);
    (bam, tree)
}
