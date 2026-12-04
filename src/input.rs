//! Reading the reads of one contig (chrM, chrY, ...) from an indexed BAM or CRAM.
//! With an index only the contig is read; without one the whole file is scanned (fine for the
//! small extracts used in tests, slow for a whole genome, so it is logged).

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::Cigar as _;

/// one aligned read, reduced to what the pileups need
#[derive(Clone, Debug)]
pub struct Read {
    /// reference id (index in the header)
    pub rid: usize,
    pub flags: u16,
    pub mapq: u8,
    /// 0-based leftmost reference position
    pub pos: usize,
    pub cigar: Vec<(Kind, usize)>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    /// read name (mates share it)
    pub name: Vec<u8>,
}

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QCFAIL: u16 = 0x200;
pub const FLAG_DUP: u16 = 0x400;
pub const FLAG_SUPPL: u16 = 0x800;

/// a contig as named in the input header
#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub len: usize,
}

pub struct Header {
    pub contigs: Vec<Contig>,
}

fn other<E: std::fmt::Display>(e: E) -> std::io::Error {
    std::io::Error::other(e.to_string())
}

fn is_cram(path: &str) -> bool {
    path.to_ascii_lowercase().ends_with(".cram")
}

fn has_index(path: &str) -> bool {
    let p = std::path::Path::new;
    if is_cram(path) {
        return p(&format!("{path}.crai")).is_file();
    }
    let stem = path.strip_suffix(".bam").unwrap_or(path);
    p(&format!("{path}.bai")).is_file() || p(&format!("{path}.csi")).is_file() || p(&format!("{stem}.bai")).is_file()
}

fn cram_repo(reference: Option<&str>) -> std::io::Result<noodles::fasta::Repository> {
    use noodles::fasta;
    Ok(match reference {
        Some(src) => {
            let rd = fasta::io::indexed_reader::Builder::default().build_from_path(src)?;
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(rd))
        }
        None => fasta::Repository::default(),
    })
}

/// the contigs of the input header
pub fn header(path: &str, reference: Option<&str>) -> std::io::Result<Header> {
    let contigs = if is_cram(path) {
        let repo = cram_repo(reference)?;
        let mut rd = noodles::cram::io::reader::Builder::default().set_reference_sequence_repository(repo).build_from_path(path)?;
        let h = rd.read_header()?;
        h.reference_sequences().iter().map(|(n, m)| Contig { name: n.to_string(), len: m.length().get() }).collect()
    } else {
        let mut rd = noodles::bam::io::reader::Builder.build_from_path(path)?;
        let h = rd.read_header()?;
        h.reference_sequences().iter().map(|(n, m)| Contig { name: n.to_string(), len: m.length().get() }).collect()
    };
    Ok(Header { contigs })
}

/// which reads to keep: (reference id, 0-based start, end) ranges; a read is kept when it overlaps one
type Sel = Vec<(usize, usize, usize)>;

fn convert<R: noodles::sam::alignment::Record>(r: &R, sel: &Sel, header: &noodles::sam::Header) -> std::io::Result<Option<Read>> {
    let flags = r.flags()?.bits();
    let Some(rid) = r.reference_sequence_id(header).transpose()? else { return Ok(None) };
    if !sel.iter().any(|x| x.0 == rid) || flags & FLAG_UNMAPPED != 0 {
        return Ok(None);
    }
    let Some(start) = r.alignment_start().transpose()? else { return Ok(None) };
    if sel.len() > 1 || sel[0].1 > 0 || sel[0].2 < usize::MAX {
        let a = start.get() - 1;
        let span = r.cigar().iter().filter_map(|o| o.ok()).filter(|o| matches!(o.kind(), Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip)).map(|o| o.len()).sum::<usize>().max(1);
        if !sel.iter().any(|x| x.0 == rid && a < x.2 && a + span > x.1) {
            return Ok(None);
        }
    }
    let mapq = r.mapping_quality().transpose()?.map(|q| q.get()).unwrap_or(255);
    let mut cigar = Vec::new();
    for op in r.cigar().iter() {
        let op = op?;
        cigar.push((op.kind(), op.len()));
    }
    let seq: Vec<u8> = r.sequence().iter().collect();
    let qual: Vec<u8> = r.quality_scores().iter().collect::<std::io::Result<Vec<u8>>>()?;
    let name = r.name().map(|n| n.to_vec()).unwrap_or_default();
    Ok(Some(Read { rid, flags, mapq, pos: start.get() - 1, cigar, seq, qual, name }))
}

/// call `f` for every mapped read of contig `name`; returns the number of records looked at.
/// CRAM containers are decoded on `threads` threads; reads reach `f` in file order, so the result
/// does not depend on the number of threads.
pub fn for_each_read(path: &str, reference: Option<&str>, name: &str, threads: usize, f: impl FnMut(Read)) -> std::io::Result<u64> {
    for_each_read_in(path, reference, &[Region { contig: name.to_string(), start: 0, end: usize::MAX }], threads, f)
}

/// a stretch of a contig, 0-based, end exclusive
#[derive(Clone, Debug)]
pub struct Region {
    pub contig: String,
    pub start: usize,
    pub end: usize,
}

/// call `f` for every mapped read that overlaps one of the regions, in file order (each read once)
pub fn for_each_read_in(path: &str, reference: Option<&str>, regions: &[Region], threads: usize, mut f: impl FnMut(Read)) -> std::io::Result<u64> {
    let indexed = has_index(path);
    let mut seen = 0u64;
    if is_cram(path) {
        return cram_parallel(path, reference, regions, indexed, threads.max(1), f);
    }
    let workers = std::num::NonZero::new(threads.clamp(1, 8)).unwrap();
    let file = std::fs::File::open(path)?;
    let mut rd = noodles::bam::io::Reader::from(noodles::bgzf::io::MultithreadedReader::with_worker_count(workers, std::io::BufReader::with_capacity(4 << 20, file)));
    let h = rd.read_header()?;
    let sel = selector(&h, regions)?;
    if indexed {
        let index = noodles::bam::fs::read_associated_index(path).or_else(|_| {
            let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
            noodles::bam::bai::fs::read(&alt).map(noodles::bam::Index::Bai)
        })?;
        // regions in file order, merged when less than 10 kb apart, so that no read (short or
        // long) can overlap two queries and come twice
        let mut qs: Vec<(usize, usize, usize)> = sel.clone();
        qs.sort();
        let mut merged: Vec<(usize, usize, usize)> = vec![];
        for q in qs {
            match merged.last_mut() {
                Some(m) if m.0 == q.0 && q.1 <= m.2.saturating_add(10_000) => m.2 = m.2.max(q.2),
                _ => merged.push(q),
            }
        }
        for (rid, a, b) in merged {
            let name = String::from_utf8_lossy(h.reference_sequences().get_index(rid).unwrap().0).to_string();
            let region: noodles::core::Region = if a == 0 && b == usize::MAX { name.parse().map_err(other)? } else { format!("{name}:{}-{}", a + 1, b).parse().map_err(other)? };
            for r in rd.query(&h, &index, &region)?.records() {
                let r = r?;
                seen += 1;
                if let Some(x) = convert(&r, &vec![(rid, a, b)], &h)? {
                    f(x);
                }
            }
        }
    } else {
        for r in rd.records() {
            let r = r?;
            seen += 1;
            if let Some(x) = convert(&r, &sel, &h)? {
                f(x);
            }
        }
    }
    Ok(seen)
}

/// the regions as reference ids of the header
fn selector(h: &noodles::sam::Header, regions: &[Region]) -> std::io::Result<Sel> {
    regions
        .iter()
        .map(|r| {
            let id = h.reference_sequences().get_index_of(r.contig.as_bytes()).ok_or_else(|| other(format!("contig {} not in header", r.contig)))?;
            Ok((id, r.start, r.end))
        })
        .collect()
}

fn decode_container(c: &noodles::cram::io::reader::Container, repo: &noodles::fasta::Repository, h: &noodles::sam::Header, want: &Sel) -> std::io::Result<(u64, Vec<Read>)> {
    let ch = c.compression_header()?;
    let mut out = Vec::new();
    let mut n = 0u64;
    for slice in c.slices() {
        let slice = slice?;
        let (core, ext) = slice.decode_blocks()?;
        for r in slice.records(repo.clone(), h, &ch, &core, &ext)? {
            n += 1;
            if let Some(x) = convert(&r, want, h)? {
                out.push(x);
            }
        }
    }
    Ok((n, out))
}

fn cram_parallel(path: &str, reference: Option<&str>, regions: &[Region], indexed: bool, threads: usize, mut f: impl FnMut(Read)) -> std::io::Result<u64> {
    use std::io::{Seek, SeekFrom};
    let repo = cram_repo(reference)?;
    let file = std::fs::File::open(path)?;
    let mut rd = noodles::cram::io::Reader::new(std::io::BufReader::with_capacity(4 << 20, file));
    let h = rd.read_header()?;
    let want = selector(&h, regions)?;
    // container offsets of the regions (with index), or every container (without)
    let offsets: Option<Vec<u64>> = if indexed {
        let index = noodles::cram::fs::read_associated_index(path)?;
        let hit = |r: &noodles::cram::crai::Record| {
            let Some(id) = r.reference_sequence_id() else { return false };
            let a = r.alignment_start().map(|p| p.get() - 1).unwrap_or(0);
            let b = a + r.alignment_span();
            want.iter().any(|w| w.0 == id && (w.1 == 0 && w.2 == usize::MAX || (a < w.2 && b > w.1)))
        };
        let mut v: Vec<u64> = index.iter().filter(|r| hit(r)).map(|r| r.offset()).collect();
        v.sort_unstable();
        v.dedup();
        Some(v)
    } else {
        None
    };
    let (tx, rx) = std::sync::mpsc::sync_channel::<(usize, noodles::cram::io::reader::Container)>(threads * 2);
    let rx = std::sync::Mutex::new(rx);
    let (otx, orx) = std::sync::mpsc::channel::<(usize, std::io::Result<(u64, Vec<Read>)>)>();
    let mut seen = 0u64;
    std::thread::scope(|s| -> std::io::Result<()> {
        for _ in 0..threads {
            let otx = otx.clone();
            let (rx, repo, h, want) = (&rx, &repo, &h, &want);
            s.spawn(move || loop {
                let job = { rx.lock().unwrap().recv() };
                let Ok((i, c)) = job else { break };
                if otx.send((i, decode_container(&c, repo, h, want))).is_err() {
                    break;
                }
            });
        }
        drop(otx);
        // a reader thread sends containers; this thread hands the reads on in file order
        let offsets = &offsets;
        let reader = s.spawn(move || -> std::io::Result<()> {
            let mut i = 0usize;
            let mut send = |c| -> bool {
                let ok = tx.send((i, c)).is_ok();
                i += 1;
                ok
            };
            match offsets {
                Some(offs) => {
                    for &o in offs {
                        rd.get_mut().seek(SeekFrom::Start(o))?;
                        let mut c = noodles::cram::io::reader::Container::default();
                        if rd.read_container(&mut c)? == 0 || !send(c) {
                            break;
                        }
                    }
                }
                None => loop {
                    let mut c = noodles::cram::io::reader::Container::default();
                    if rd.read_container(&mut c)? == 0 || !send(c) {
                        break;
                    }
                },
            }
            Ok(())
        });
        let mut pending: std::collections::BTreeMap<usize, Vec<Read>> = std::collections::BTreeMap::new();
        let mut next = 0usize;
        let mut err = None;
        for (i, r) in orx.iter() {
            match r {
                Ok((k, v)) => {
                    seen += k;
                    pending.insert(i, v);
                }
                Err(e) => {
                    err.get_or_insert(e);
                }
            }
            while let Some(v) = pending.remove(&next) {
                for x in v {
                    f(x);
                }
                next += 1;
            }
        }
        reader.join().expect("reader thread")?;
        match err {
            Some(e) => Err(e),
            None => Ok(()),
        }
    })?;
    Ok(seen)
}

/// read one sequence from a FASTA with .fai index, upper case
/// bases start..end (0-based, end exclusive) of one sequence of a FASTA with .fai index, upper case
pub fn fasta_region(path: &str, name: &str, start: usize, end: usize) -> std::io::Result<Vec<u8>> {
    let mut rd = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
    let region = format!("{name}:{}-{}", start + 1, end).parse().map_err(other)?;
    let rec = rd.query(&region)?;
    Ok(rec.sequence().as_ref().iter().map(|b| b.to_ascii_uppercase()).collect())
}

pub fn fasta_seq(path: &str, name: &str) -> std::io::Result<Vec<u8>> {
    let mut rd = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
    let region = name.parse().map_err(other)?;
    let rec = rd.query(&region)?;
    Ok(rec.sequence().as_ref().iter().map(|b| b.to_ascii_uppercase()).collect())
}

/// error code for a failed read of the input: missing file, missing reference, damaged file
pub fn fail_code(path: &str, reference: Option<&str>, e: std::io::Error) -> crate::errors::Fail {
    if !std::path::Path::new(path).exists() {
        return ("LO-E010", format!("{path}: not found"));
    }
    if let Some(r) = reference {
        if !std::path::Path::new(r).exists() {
            return ("LO-E010", format!("{r}: not found"));
        }
    } else if is_cram(path) {
        return ("LO-E017", format!("{path}: {e}"));
    }
    ("LO-E013", format!("{path}: {e}"))
}
