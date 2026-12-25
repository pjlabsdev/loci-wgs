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
    /// reference id and 0-based position of the mate
    pub mate: Option<(usize, usize)>,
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
pub const FLAG_MATE_UNMAPPED: u16 = 0x8;
pub const FLAG_MATE_REVERSE: u16 = 0x20;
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

use std::collections::HashMap;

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
struct Sel {
    at: Vec<(usize, usize, usize)>,
    /// also unmapped reads, which stand at the position of their mapped mate
    mates: bool,
}

fn convert<R: noodles::sam::alignment::Record>(r: &R, sel: &Sel, header: &noodles::sam::Header) -> std::io::Result<Option<Read>> {
    let flags = r.flags()?.bits();
    let Some(rid) = r.reference_sequence_id(header).transpose()? else { return Ok(None) };
    if !sel.at.iter().any(|x| x.0 == rid) || flags & FLAG_UNMAPPED != 0 && !sel.mates {
        return Ok(None);
    }
    let Some(start) = r.alignment_start().transpose()? else { return Ok(None) };
    if sel.at.len() > 1 || sel.at[0].1 > 0 || sel.at[0].2 < usize::MAX {
        let a = start.get() - 1;
        let span = r.cigar().iter().filter_map(|o| o.ok()).filter(|o| matches!(o.kind(), Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip)).map(|o| o.len()).sum::<usize>().max(1);
        if !sel.at.iter().any(|x| x.0 == rid && a < x.2 && a + span > x.1) {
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
    let mate = match (r.mate_reference_sequence_id(header).transpose()?, r.mate_alignment_start().transpose()?) {
        (Some(m), Some(p)) => Some((m, p.get() - 1)),
        _ => None,
    };
    Ok(Some(Read { rid, flags, mate, mapq, pos: start.get() - 1, cigar, seq, qual, name }))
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
pub fn for_each_read_in(path: &str, reference: Option<&str>, regions: &[Region], threads: usize, f: impl FnMut(Read)) -> std::io::Result<u64> {
    reads_in(path, reference, regions, false, threads, f)
}

/// as `for_each_read_in`, and with `mates` also the unmapped reads whose mate lies in a region
pub fn reads_in(path: &str, reference: Option<&str>, regions: &[Region], mates: bool, threads: usize, mut f: impl FnMut(Read)) -> std::io::Result<u64> {
    let indexed = has_index(path);
    let mut seen = 0u64;
    if is_cram(path) {
        return cram_parallel(path, reference, regions, mates, indexed, threads.max(1), f);
    }
    let workers = std::num::NonZero::new(threads.clamp(1, 8)).unwrap();
    let file = std::fs::File::open(path)?;
    let mut rd = noodles::bam::io::Reader::from(noodles::bgzf::io::MultithreadedReader::with_worker_count(workers, std::io::BufReader::with_capacity(4 << 20, file)));
    let h = rd.read_header()?;
    let sel = selector(&h, regions, mates)?;
    if indexed {
        let index = noodles::bam::fs::read_associated_index(path).or_else(|_| {
            let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
            noodles::bam::bai::fs::read(&alt).map(noodles::bam::Index::Bai)
        })?;
        // regions in file order, merged when less than 10 kb apart, so that no read (short or
        // long) can overlap two queries and come twice
        let mut qs: Vec<(usize, usize, usize)> = sel.at.clone();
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
                if let Some(x) = convert(&r, &Sel { at: vec![(rid, a, b)], mates }, &h)? {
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
fn selector(h: &noodles::sam::Header, regions: &[Region], mates: bool) -> std::io::Result<Sel> {
    let at = regions
        .iter()
        .map(|r| {
            let id = h.reference_sequences().get_index_of(r.contig.as_bytes()).ok_or_else(|| other(format!("contig {} not in header", r.contig)))?;
            Ok((id, r.start, r.end))
        })
        .collect::<std::io::Result<Vec<_>>>()?;
    Ok(Sel { at, mates })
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

/// LOCI_REF_WINDOWS=0: the whole reference sequence of each contig is read, as before
fn ref_windows() -> bool {
    std::env::var("LOCI_REF_WINDOWS").map(|v| v != "0").unwrap_or(true)
}

/// LOCI_REF_STRETCH=0: one reference per run that spans each contig up to its last stretch, as
/// before. That buffer (chr1 247 MB for the repeat catalogue) holds data only in the stretches and
/// zeros elsewhere that Linux never maps, but macOS made most of it resident (Mac 1000G 30x
/// repeats, -t 1: 556 MB peak, Linux 26 MB). 1: every container gets a reference of its own that
/// holds only the stretch its slices cover, placed by its offset (vendor/noodles-cram)
fn ref_stretch() -> bool {
    std::env::var("LOCI_REF_STRETCH").map(|v| v != "0").unwrap_or(true)
}

/// reference of one CRAM container: for each contig its slices name, the bases from the first
/// slice start to the last slice end; other contigs whole
struct Stretch {
    path: String,
    index: noodles::fasta::fai::Index,
    win: HashMap<Vec<u8>, (usize, usize)>,
}

impl noodles::fasta::repository::Adapter for Stretch {
    fn get(&mut self, name: &[u8]) -> Option<std::io::Result<noodles::fasta::Record>> {
        use noodles::fasta::record::{Definition, Sequence};
        let rec = self.index.as_ref().iter().find(|r| r.name() == name)?;
        let len = rec.length() as usize;
        Some((|| {
            let mut rd = noodles::fasta::io::indexed_reader::Builder::default().set_index(self.index.clone()).build_from_path(&self.path)?;
            let Some(&(a, b)) = self.win.get(name) else {
                let region = String::from_utf8_lossy(name).parse().map_err(other)?;
                return rd.query(&region);
            };
            let b = b.min(len);
            if a >= b {
                return Ok(noodles::fasta::Record::new(Definition::new(name.to_vec(), None), Sequence::with_offset(Vec::new(), a.min(len))));
            }
            let region = format!("{}:{}-{}", String::from_utf8_lossy(name), a + 1, b).parse().map_err(other)?;
            let seq: Vec<u8> = rd.query(&region)?.sequence().as_ref().to_vec();
            Ok(noodles::fasta::Record::new(Definition::new(name.to_vec(), None), Sequence::with_offset(seq, a)))
        })())
    }
}

/// reference for CRAM decoding that reads only the stretches the chosen slices cover, zero
/// elsewhere and ending with the last stretch; the cache is emptied when the containers move to
/// the next contig (1000G 30x, 31 repeat loci on 18 contigs: whole contigs 2.5 GB and 2.8 s
/// reading). The slice MD5 that noodles checks guards every stretch that is used
struct Windows {
    path: String,
    lens: HashMap<Vec<u8>, usize>,
    win: HashMap<Vec<u8>, Vec<(usize, usize)>>,
}

impl noodles::fasta::repository::Adapter for Windows {
    fn get(&mut self, name: &[u8]) -> Option<std::io::Result<noodles::fasta::Record>> {
        use noodles::fasta::record::{Definition, Sequence};
        let len = *self.lens.get(name)?;
        Some((|| {
            let mut rd = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(&self.path)?;
            let Some(win) = self.win.get(name) else {
                // a contig no chosen slice names: read it whole
                let region = String::from_utf8_lossy(name).parse().map_err(other)?;
                return rd.query(&region);
            };
            // up to the end of the last stretch only: noodles copies the sequence into its cache
            let end = win.iter().map(|w| w.1).max().unwrap_or(0).min(len);
            let mut seq = vec![0u8; end];
            for &(a, b) in win {
                let region = format!("{}:{}-{}", String::from_utf8_lossy(name), a + 1, b).parse().map_err(other)?;
                let rec = rd.query(&region)?;
                let s = rec.sequence().as_ref();
                seq[a..a + s.len()].copy_from_slice(s);
            }
            Ok(noodles::fasta::Record::new(Definition::new(name.to_vec(), None), Sequence::from(seq)))
        })())
    }
}

fn cram_parallel(path: &str, reference: Option<&str>, regions: &[Region], mates: bool, indexed: bool, threads: usize, mut f: impl FnMut(Read)) -> std::io::Result<u64> {
    use std::io::{Seek, SeekFrom};
    let file = std::fs::File::open(path)?;
    let mut rd = noodles::cram::io::Reader::new(std::io::BufReader::with_capacity(4 << 20, file));
    let h = rd.read_header()?;
    let want = selector(&h, regions, mates)?;
    // container offsets of the regions (with index), or every container (without)
    let mut spans: HashMap<Vec<u8>, Vec<(usize, usize)>> = HashMap::new();
    let mut contig_of: HashMap<u64, usize> = HashMap::new();
    // per container: the stretch of each contig its slices cover (LOCI_REF_STRETCH)
    let mut stretch_of: HashMap<u64, HashMap<Vec<u8>, (usize, usize)>> = HashMap::new();
    let offsets: Option<Vec<u64>> = if indexed {
        let index = noodles::cram::fs::read_associated_index(path)?;
        let hit = |r: &noodles::cram::crai::Record| {
            let Some(id) = r.reference_sequence_id() else { return false };
            let a = r.alignment_start().map(|p| p.get() - 1).unwrap_or(0);
            let b = a + r.alignment_span();
            want.at.iter().any(|w| w.0 == id && (w.1 == 0 && w.2 == usize::MAX || (a < w.2 && b > w.1)))
        };
        let chosen: Vec<&noodles::cram::crai::Record> = index.iter().filter(|r| hit(r)).collect();
        let offs: std::collections::BTreeSet<u64> = chosen.iter().map(|r| r.offset()).collect();
        for r in &chosen {
            if let Some(id) = r.reference_sequence_id() {
                contig_of.entry(r.offset()).or_insert(id);
            }
        }
        // every slice of a chosen container is decoded: its span is needed
        for r in index.iter().filter(|r| offs.contains(&r.offset())) {
            let (Some(id), Some(st)) = (r.reference_sequence_id(), r.alignment_start()) else { continue };
            if let Some((name, _)) = h.reference_sequences().get_index(id) {
                let a = st.get() - 1;
                spans.entry(name.to_vec()).or_default().push((a, a + r.alignment_span()));
                let w = stretch_of.entry(r.offset()).or_default().entry(name.to_vec()).or_insert((a, a + r.alignment_span()));
                *w = (w.0.min(a), w.1.max(a + r.alignment_span()));
            }
        }
        Some(offs.into_iter().collect())
    } else {
        None
    };
    let windowed = indexed && reference.is_some() && ref_windows();
    let stretched = windowed && ref_stretch();
    let repo = match reference {
        Some(src) if windowed => {
            let mut lens = HashMap::new();
            for l in std::fs::read_to_string(format!("{src}.fai"))?.lines() {
                let mut it = l.split('\t');
                if let (Some(n), Some(x)) = (it.next(), it.next()) {
                    lens.insert(n.as_bytes().to_vec(), x.parse::<usize>().map_err(other)?);
                }
            }
            for v in spans.values_mut() {
                v.sort_unstable();
                let mut m: Vec<(usize, usize)> = vec![];
                for &(a, b) in v.iter() {
                    match m.last_mut() {
                        Some(l) if a <= l.1 => l.1 = l.1.max(b),
                        _ => m.push((a, b)),
                    }
                }
                *v = m;
            }
            // clamp to the contig
            for (n, v) in spans.iter_mut() {
                let len = lens.get(n).copied().unwrap_or(0);
                v.retain(|x| x.0 < len);
                for x in v.iter_mut() {
                    x.1 = x.1.min(len);
                }
            }
            noodles::fasta::Repository::new(Windows { path: src.to_string(), lens, win: spans })
        }
        _ => cram_repo(reference)?,
    };
    let fai = match reference {
        Some(src) if stretched => Some(noodles::fasta::fai::fs::read(format!("{src}.fai"))?),
        _ => None,
    };
    let (tx, rx) = std::sync::mpsc::sync_channel::<(usize, u64, noodles::cram::io::reader::Container)>(threads * 2);
    let rx = std::sync::Mutex::new(rx);
    let (otx, orx) = std::sync::mpsc::channel::<(usize, std::io::Result<(u64, Vec<Read>)>)>();
    let mut seen = 0u64;
    std::thread::scope(|s| -> std::io::Result<()> {
        for _ in 0..threads {
            let otx = otx.clone();
            let (rx, repo, h, want, fai, stretch_of) = (&rx, &repo, &h, &want, &fai, &stretch_of);
            s.spawn(move || loop {
                let job = { rx.lock().unwrap().recv() };
                let Ok((i, o, c)) = job else { break };
                let res = match (fai, reference) {
                    // a reference of its own for each container, holding only the stretches its
                    // slices cover
                    (Some(fai), Some(src)) => {
                        let ad = Stretch { path: src.to_string(), index: fai.clone(), win: stretch_of.get(&o).cloned().unwrap_or_default() };
                        decode_container(&c, &noodles::fasta::Repository::new(ad), h, want)
                    }
                    _ => decode_container(&c, repo, h, want),
                };
                if otx.send((i, res)).is_err() {
                    break;
                }
            });
        }
        drop(otx);
        // a reader thread sends containers; this thread hands the reads on in file order
        let offsets = &offsets;
        let (repo_r, contig_of) = (&repo, &contig_of);
        let reader = s.spawn(move || -> std::io::Result<()> {
            let mut i = 0usize;
            let mut last: Option<usize> = None;
            let mut send = |o: u64, c: noodles::cram::io::reader::Container, contig: Option<usize>| -> bool {
                // the containers come by position: a contig once left is not needed again
                if let Some(x) = contig {
                    if last.is_some_and(|l| l != x) {
                        repo_r.clear();
                    }
                    last = Some(x);
                }
                let ok = tx.send((i, o, c)).is_ok();
                i += 1;
                ok
            };
            match offsets {
                Some(offs) => {
                    for &o in offs {
                        rd.get_mut().seek(SeekFrom::Start(o))?;
                        let mut c = noodles::cram::io::reader::Container::default();
                        if rd.read_container(&mut c)? == 0 || !send(o, c, if windowed && !stretched { contig_of.get(&o).copied() } else { None }) {
                            break;
                        }
                    }
                }
                None => loop {
                    let mut c = noodles::cram::io::reader::Container::default();
                    if rd.read_container(&mut c)? == 0 || !send(0, c, None) {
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

/// names and lengths of the sequences of a FASTA, from its .fai index
pub fn fasta_contigs(path: &str) -> std::io::Result<std::collections::HashMap<String, usize>> {
    let rd = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
    Ok(rd.index().as_ref().iter().map(|r| (String::from_utf8_lossy(r.name().as_ref()).into_owned(), r.length() as usize)).collect())
}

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
