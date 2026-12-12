//! CRAM with index: decoding with a reference stretch per container (LOCI_REF_STRETCH, the
//! default) gives the same reads as the reference of whole contigs (LOCI_REF_STRETCH=0).
//! Regression for vendor/noodles-cram, which places a stretch by its offset.

use std::io::Write as _;
use std::num::NonZero;

use lociwgs::input::{for_each_read_in, Region};
use noodles::core::Position;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::{op::Kind, Op};
use noodles::sam::alignment::RecordBuf;
use noodles::{cram, fasta, sam};

fn bases(n: usize, seed: &mut u64) -> Vec<u8> {
    (0..n)
        .map(|_| {
            *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(*seed >> 33) as usize % 4]
        })
        .collect()
}

fn reads(path: &str, fa: &str, regions: &[Region], stretch: &str) -> Vec<(usize, usize, Vec<u8>)> {
    std::env::set_var("LOCI_REF_STRETCH", stretch);
    let mut out = Vec::new();
    for_each_read_in(path, Some(fa), regions, 1, |r| out.push((r.rid, r.pos, r.seq))).unwrap();
    out
}

#[test]
fn stretch_reference_gives_the_same_reads() {
    let dir = std::env::temp_dir().join(format!("loci_stretch_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut seed = 7u64;
    let contigs = [("chrA", bases(300_000, &mut seed)), ("chrB", bases(80_000, &mut seed))];

    // reference FASTA (60 bases per line) and its .fai
    let fa = dir.join("ref.fa");
    let mut f = std::fs::File::create(&fa).unwrap();
    let mut fai = String::new();
    let mut off = 0usize;
    for (name, seq) in &contigs {
        let head = format!(">{name}\n");
        off += head.len();
        f.write_all(head.as_bytes()).unwrap();
        fai.push_str(&format!("{name}\t{}\t{off}\t60\t61\n", seq.len()));
        for line in seq.chunks(60) {
            f.write_all(line).unwrap();
            f.write_all(b"\n").unwrap();
            off += line.len() + 1;
        }
    }
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();

    // reads far from the contig start, with one mismatch each, in several containers
    let mut builder = sam::Header::builder();
    for (name, seq) in &contigs {
        let m = sam::header::record::value::Map::<sam::header::record::value::map::ReferenceSequence>::new(NonZero::new(seq.len()).unwrap());
        builder = builder.add_reference_sequence(*name, m);
    }
    let header = builder.build();
    let refs: Vec<fasta::Record> = contigs
        .iter()
        .map(|(n, s)| fasta::Record::new(fasta::record::Definition::new(*n, None), fasta::record::Sequence::from(s.clone())))
        .collect();
    let cram_path = dir.join("x.cram");
    let mut w = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(fasta::Repository::new(refs))
        .build_from_path(&cram_path)
        .unwrap();
    w.write_header(&header).unwrap();
    let mut want = Vec::new();
    // one contig only: the noodles writer puts reads of two contigs into one multi-reference
    // slice, which noodles cannot index without a reference; 11,000 reads make two containers
    for (rid, starts) in [(0usize, (150_000..170_000).step_by(2).chain(250_000..251_000).collect::<Vec<_>>())] {
        for (k, &p) in starts.iter().enumerate() {
            let mut s = contigs[rid].1[p..p + 100].to_vec();
            s[k % 100] = if s[k % 100] == b'A' { b'C' } else { b'A' };
            let rec = RecordBuf::builder()
                .set_name(format!("r{rid}_{k}"))
                .set_flags(sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(rid)
                .set_alignment_start(Position::new(p + 1).unwrap())
                .set_mapping_quality(sam::alignment::record::MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
                .set_sequence(sam::alignment::record_buf::Sequence::from(s.clone()))
                .set_quality_scores(vec![30u8; 100].into_iter().collect())
                .build();
            w.write_alignment_record(&header, &rec).unwrap();
            want.push((rid, p, s));
        }
    }
    w.try_finish(&header).unwrap();
    drop(w);
    let index = cram::fs::index(&cram_path).unwrap();
    let crai = std::fs::File::create(dir.join("x.cram.crai")).unwrap();
    cram::crai::io::Writer::new(crai).write_index(&index).unwrap();
    assert!(index.len() > 1, "several containers");

    let (p, r) = (cram_path.to_str().unwrap(), fa.to_str().unwrap());
    let regions = [
        Region { contig: "chrA".into(), start: 155_000, end: 155_200 },
        Region { contig: "chrA".into(), start: 250_500, end: 250_600 },
    ];
    let a = reads(p, r, &regions, "1");
    let b = reads(p, r, &regions, "0");
    std::env::remove_var("LOCI_REF_STRETCH");
    assert!(!a.is_empty());
    assert_eq!(a, b);
    // and the bases are the ones written
    for x in &a {
        assert!(want.contains(x), "read {} {} decoded wrong", x.0, x.1);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
