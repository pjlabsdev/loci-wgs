//! `loci-wgs setup DIR`: downloads the trees, marker lists and allele definitions once into a data
//! folder (`DIR/mt`, `DIR/y`, `DIR/pgx`), each at a fixed commit of its repository and checked by its
//! SHA-256. Files that are there and right are kept, so an interrupted setup goes on where it
//! stopped. Nothing about the user or the data is sent; `loci-wgs all` never goes to the network.
use crate::errors::Fail;
use crate::sha256;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Mutex;

const FILES: &str = include_str!("data_files.tsv");
/// what was stored, written by setup: path, bytes, SHA-256
const STORED: &str = "loci-data.tsv";

pub struct File {
    pub path: &'static str,
    /// the PharmCAT phenotype file, stored as TSV
    pub phenotype: bool,
    pub bytes: u64,
    pub sha256: &'static str,
    pub url: &'static str,
}

pub fn files() -> Vec<File> {
    FILES.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        File { path: f[0], phenotype: f[1] == "phenotype", bytes: f[2].parse().unwrap_or(0), sha256: f[3], url: f[4] }
    }).collect()
}

/// the stored files by path: bytes and SHA-256 as setup wrote them
fn stored(dir: &Path) -> std::collections::HashMap<String, (u64, String)> {
    std::fs::read_to_string(dir.join(STORED)).unwrap_or_default().lines().filter_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f.len() == 4).then(|| (f[0].to_string(), (f[1].parse().unwrap_or(0), f[2].to_string())))
    }).collect()
}

/// is the file there with the bytes setup stored? `full`: also its SHA-256
fn good(dir: &Path, f: &File, st: &std::collections::HashMap<String, (u64, String)>, full: bool) -> bool {
    let p = dir.join(f.path);
    let Ok(m) = std::fs::metadata(&p) else { return false };
    let (bytes, sha) = match st.get(f.path) {
        Some((b, s)) => (*b, s.clone()),
        // copied by hand: the download itself is known
        None if !f.phenotype => (f.bytes, f.sha256.to_string()),
        None => return false,
    };
    // the content of an unchanged file must be the one this version was built for
    if !f.phenotype && sha != f.sha256 {
        return false;
    }
    m.len() == bytes && (!full || std::fs::read(&p).is_ok_and(|b| sha256::hex(&b) == sha))
}

/// paths of the data folder that are missing or wrong
pub fn missing(dir: &str, full: bool) -> Vec<File> {
    let d = Path::new(dir);
    let st = stored(d);
    files().into_iter().filter(|f| !good(d, f, &st, full)).collect()
}

/// HTTP GET into a file with curl (macOS, Windows 10+, most Linux) or wget
fn get(url: &str, out: &Path) -> Result<(), String> {
    let curl = if cfg!(windows) { "curl.exe" } else { "curl" };
    match Command::new(curl).args(["-fsSL", "--retry", "3", "--connect-timeout", "20", "--max-time", "900", "-A", "loci-wgs-setup", "-o"]).arg(out).arg(url).output() {
        Ok(o) if o.status.success() => return Ok(()),
        Ok(o) => return Err(format!("{url}: {}", String::from_utf8_lossy(&o.stderr).trim())),
        Err(_) => {}
    }
    match Command::new("wget").args(["-q", "-T", "60", "-t", "3", "-O"]).arg(out).arg(url).output() {
        Ok(o) if o.status.success() => Ok(()),
        Ok(o) => Err(format!("{url}: {}", String::from_utf8_lossy(&o.stderr).trim())),
        Err(_) => Err("neither curl nor wget found".into()),
    }
}

/// one file: downloaded beside its place, checked, converted and only then renamed
fn fetch(dir: &Path, f: &File) -> Result<(u64, String), Fail> {
    let dest = dir.join(f.path);
    let part = PathBuf::from(format!("{}.part", dest.display()));
    let io = |e: std::io::Error| ("LO-E020", format!("{}: {e}", dest.display()));
    std::fs::create_dir_all(dest.parent().unwrap_or(dir)).map_err(io)?;
    get(f.url, &part).map_err(|e| ("LO-E033", e))?;
    let mut b = std::fs::read(&part).map_err(io)?;
    let sha = sha256::hex(&b);
    if sha != f.sha256 {
        let _ = std::fs::remove_file(&part);
        return Err(("LO-E033", format!("{}: SHA-256 {sha}, expected {}", f.url, f.sha256)));
    }
    if f.phenotype {
        b = crate::pgx::phenotype::table(&String::from_utf8_lossy(&b)).map_err(|e| ("LO-E033", format!("{}: {e}", f.url)))?.into_bytes();
        std::fs::write(&part, &b).map_err(io)?;
    }
    std::fs::rename(&part, &dest).map_err(io)?;
    Ok((b.len() as u64, sha256::hex(&b)))
}

/// download what is missing; the number of files loaded
pub fn load(dir: &str) -> Result<usize, Fail> {
    let d = Path::new(dir);
    std::fs::create_dir_all(d).map_err(|e| ("LO-E020", format!("{dir}: {e}")))?;
    let todo = missing(dir, true);
    let n = todo.len();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let done: Mutex<Vec<(&'static str, u64, String, &'static str)>> = Mutex::new(vec![]);
    let failed: Mutex<Option<Fail>> = Mutex::new(None);
    std::thread::scope(|s| {
        for _ in 0..4 {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(f) = todo.get(i) else { break };
                if failed.lock().unwrap().is_some() {
                    break;
                }
                match fetch(d, f) {
                    Ok((b, sha)) => {
                        let mut v = done.lock().unwrap();
                        v.push((f.path, b, sha, f.url));
                        eprintln!("[setup] {}/{n} {}", v.len(), f.path);
                    }
                    Err(e) => *failed.lock().unwrap() = Some(e),
                }
            });
        }
    });
    // also after a failure: what is there stays valid
    let done = done.into_inner().unwrap();
    let mut st = stored(d);
    for (p, b, sha, _) in &done {
        st.insert(p.to_string(), (*b, sha.clone()));
    }
    let mut t = String::from("# written by loci-wgs setup: path, bytes, SHA-256 of the stored file, source\n");
    for f in files() {
        if let Some((b, sha)) = st.get(f.path) {
            t.push_str(&format!("{}\t{b}\t{sha}\t{}\n", f.path, f.url));
        }
    }
    std::fs::write(d.join(STORED), t).map_err(|e| ("LO-E020", format!("{dir}/{STORED}: {e}")))?;
    match failed.into_inner().unwrap() {
        Some(e) => Err(e),
        None => Ok(done.len()),
    }
}

/// `loci-wgs setup DIR [--check]`: --check only looks (exit code 0 = complete, 10 = files missing)
pub fn run(args: &[String]) {
    let check = args.iter().any(|a| a == "--check");
    let dirs: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    if dirs.len() != 1 || args.iter().any(|a| a.starts_with("--") && a != "--check") {
        crate::errors::fail("LO-E001", "usage: loci-wgs setup DIR [--check]");
    }
    let dir = dirs[0].as_str();
    if check {
        let m = missing(dir, true);
        for f in &m {
            println!("{}\t{}\t{}", f.path, f.bytes, f.url);
        }
        eprintln!("[setup] {} of {} files missing in {dir}, {:.0} MB to download", m.len(), files().len(), m.iter().map(|f| f.bytes).sum::<u64>() as f64 / 1e6);
        std::process::exit(if m.is_empty() { 0 } else { 10 });
    }
    match load(dir) {
        Ok(n) => eprintln!("[setup] {dir} complete: {n} files downloaded, {} already there", files().len() - n),
        Err((c, m)) => crate::errors::fail(c, &m),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_list_is_whole_and_pinned() {
        let f = files();
        assert_eq!(f.len(), 46);
        // Factor V Leiden and prothrombin 20210A were missing up to December 2026
        assert!(["pgx/F2.json", "pgx/F5.json"].iter().all(|p| f.iter().any(|x| x.path == *p)));
        for x in &f {
            assert!(x.bytes > 0 && x.sha256.len() == 64, "{}", x.path);
            // a commit, not a branch: the content behind the address never changes
            assert!(x.url.split('/').any(|p| p.len() == 40 && p.bytes().all(|b| b.is_ascii_hexdigit())), "{}", x.url);
            assert_eq!(x.phenotype, x.path.starts_with("pgx/phenotype/"));
        }
    }

    #[test]
    fn missing_and_changed_files_are_found() {
        let d = std::env::temp_dir().join(format!("loci-setup-{}", std::process::id()));
        std::fs::create_dir_all(d.join("mt")).unwrap();
        let dir = d.to_str().unwrap();
        assert_eq!(missing(dir, true).len(), 46);
        // the right size alone is not enough
        let f = files().into_iter().find(|f| f.path == "mt/rules.csv").unwrap();
        std::fs::write(d.join(f.path), vec![b'x'; f.bytes as usize]).unwrap();
        assert_eq!(missing(dir, false).len(), 45);
        assert_eq!(missing(dir, true).len(), 46);
        std::fs::remove_dir_all(&d).unwrap();
    }
}
