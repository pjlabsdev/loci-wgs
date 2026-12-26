//! Run log, schema genome.log.v1: one event stream per run, written line by line at once as
//! PREFIX.log.jsonl (for programs) and PREFIX.log.txt (for people), so that an interrupted run stays
//! readable. Header with version, commit, platform, all parameters and the inputs with size and
//! checksum; every step with start, end, time, memory and counts; every automatic decision with its
//! reason and the measured value; progress with an estimate of the time left; errors with their code.
//! The log never holds read sequences or base qualities.

use serde_json::{Value, json};
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub const SCHEMA: &str = "genome.log.v1";

struct Sink {
    json: std::fs::File,
    txt: std::fs::File,
    seq: u64,
}

static SINK: Mutex<Option<Sink>> = Mutex::new(None);
static T0: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
/// subjects followed in detail (LOCI_TRACE=16189C,M269 or --trace)
static TRACE: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();

pub fn secs() -> f64 {
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// open PREFIX.log.jsonl and PREFIX.log.txt (replacing older ones); loci-wgs passes PREFIX.mt or PREFIX.y
pub fn start(prefix: &str) -> std::io::Result<()> {
    secs();
    let json = std::fs::File::create(format!("{prefix}.log.jsonl"))?;
    let txt = std::fs::File::create(format!("{prefix}.log.txt"))?;
    *SINK.lock().unwrap() = Some(Sink { json, txt, seq: 0 });
    Ok(())
}

pub fn active() -> bool {
    SINK.lock().map(|s| s.is_some()).unwrap_or(false)
}

pub fn set_trace(genes: Vec<String>) {
    let _ = TRACE.set(genes);
}

pub fn traced(g: &str) -> bool {
    TRACE.get().is_some_and(|v| v.iter().any(|x| x == g))
}

/// one event: `kind` plus the fields of `v` (an object) in the JSON line, `text` in the text line
pub fn emit(kind: &str, v: Value, text: &str) {
    let Ok(mut guard) = SINK.lock() else { return };
    let Some(s) = guard.as_mut() else { return };
    s.seq += 1;
    let t = secs();
    let mut o = json!({"schema": SCHEMA, "seq": s.seq, "t": (t * 1000.0).round() / 1000.0, "kind": kind});
    if let (Some(m), Value::Object(add)) = (o.as_object_mut(), v) {
        for (k, x) in add {
            m.insert(k, x);
        }
    }
    let _ = s.json.write_all(format!("{o}\n").as_bytes());
    let _ = s.txt.write_all(format!("[{t:8.1}s] {kind:<8} {text}\n").as_bytes());
}

/// free text of a step (what the program also prints on stderr)
pub fn note(step: &str, text: &str) {
    emit("note", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn warn(step: &str, text: &str) {
    emit("warn", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn error(code: &str, msg: &str) {
    let c = crate::errors::find(code);
    emit(
        "error",
        json!({"code": code, "message": msg, "what": c.map(|c| c.what), "cause": c.map(|c| c.cause), "fix": c.map(|c| c.fix)}),
        &format!("{code} {msg}{}", c.map(|c| format!(" | what to do: {}", c.fix)).unwrap_or_default()),
    );
}

/// a decision the program took on its own: what, the reason and the measured values
pub fn decision(step: &str, subject: &str, what: &str, reason: &str, values: Value) {
    emit("decision", json!({"step": step, "subject": subject, "decision": what, "reason": reason, "values": values}), &format!("{step} {subject}: {what} ({reason})"));
}

/// detail for a traced subject only
pub fn trace(subject: &str, what: &str, values: Value) {
    if traced(subject) {
        emit("trace", json!({"subject": subject, "what": what, "values": values}), &format!("{subject} {what} {values}"));
    }
}

/// `since`: start of the step in seconds of the run (secs()), for the estimate of the time left
pub fn progress(step: &str, done: usize, total: usize, since: f64) {
    let t = secs() - since;
    let left = if done > 0 && done < total { Some(((t / done as f64) * (total - done) as f64 * 10.0).round() / 10.0) } else { None };
    emit(
        "progress",
        json!({"step": step, "done": done, "total": total, "eta_s": left}),
        &format!("{step} {done}/{total}{}", left.map(|l| format!(", about {l:.0}s left")).unwrap_or_default()),
    );
}

/// peak resident memory in MB where the system tells it without extra libraries (Linux)
pub fn peak_mb() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let l = s.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = l.split_whitespace().nth(1)?.parse().ok()?;
    Some((kb / 1024.0).round())
}

/// a step: `begin` writes its start, `end` its duration, peak memory and counts
pub struct Step {
    name: String,
    t: f64,
}

pub fn begin(name: &str) -> Step {
    emit("begin", json!({"step": name}), name);
    Step { name: name.to_string(), t: secs() }
}

impl Step {
    pub fn end(self, counts: Value) {
        let d = secs() - self.t;
        let mem = peak_mb();
        let txt = match &counts {
            Value::Object(m) if !m.is_empty() => format!("{} {:.1}s {}", self.name, d, m.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" ")),
            _ => format!("{} {:.1}s", self.name, d),
        };
        emit("end", json!({"step": self.name, "seconds": (d * 1000.0).round() / 1000.0, "peak_mb": mem, "counts": counts}), &txt);
    }
}

/// CRC-32 of a file; above 2 GiB only of the first and last 64 MiB (named in `scope`), so that a
/// whole-genome BAM is not read twice
pub fn checksum(p: &str) -> Option<(u64, String, &'static str)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(p).ok()?;
    let size = f.metadata().ok()?.len();
    let mut c = flate2::Crc::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut feed = |f: &mut std::fs::File, mut n: u64| -> Option<()> {
        while n > 0 {
            let k = f.read(&mut buf[..(n.min(1 << 20)) as usize]).ok()?;
            if k == 0 {
                break;
            }
            c.update(&buf[..k]);
            n -= k as u64;
        }
        Some(())
    };
    let part: u64 = 64 << 20;
    let scope = if size > (2u64 << 30) {
        feed(&mut f, part)?;
        f.seek(SeekFrom::Start(size - part)).ok()?;
        feed(&mut f, part)?;
        "first and last 64 MiB"
    } else {
        feed(&mut f, size)?;
        "whole file"
    };
    Some((size, format!("{:08x}", c.sum()), scope))
}

/// description of a file for the header: name without folders, size, CRC-32
pub fn file_info(p: &str) -> Value {
    let name = std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    match checksum(p) {
        Some((size, crc, scope)) => json!({"name": name, "bytes": size, "crc32": crc, "crc32_scope": scope}),
        None => json!({"name": name, "bytes": Value::Null}),
    }
}

/// every switch the program reads, with its default; the header lists them all and which are set
pub const KNOBS: &[(&str, &str)] = &[
    ("LOCI_TRACE", "none (subjects followed in detail: mtDNA polymorphisms such as 16189C, Y markers such as M269)"),
    ("LOCI_LANG", "from LANG (first language of the page PREFIX.html: de or en)"),
    ("LOCI_NO_UPDATE", "unset (1: no check for a newer release at the start)"),
    ("LOCI_CRAM_QUAL", "0 (1: base qualities of a CRAM are unpacked for repeats and pharmacogenes too, which do not use them)"),
    ("LOCI_REF_STRETCH", "1 (0: one reference per run spanning each contig up to its last stretch; 1: each CRAM container gets only the stretch its slices cover)"),
    ("LOCI_REF_WINDOWS", "1 (0: CRAM decoding reads the whole reference contig; 1: with an index only the stretches of the chosen slices)"),
    ("LOCI_MT_WINDOWS", "unset (0: the hard mtDNA regions are read from the pileup alone, not as read sequences)"),
    ("LOCI_STR_SEX", "unset (0: sex for the chrX repeats from the reads holding a flank instead of all reads)"),
    ("LOCI_STR_STABLE", "1 (0: copies of the repeats a flanking read passed count as exact without the trimming check)"),
    ("LOCI_STR_PARTIAL", "1 (0: a partial flank at a read end is checked only against the repeat next to it)"),
    ("LOCI_STR_INTERRUPTED", "1 (0: a known interruption inside ATXN7 counts as mismatches; 1: as the unit)"),
    ("LOCI_STR_MOTIF", "1 (0: RFC1 by its length only; 1: also the unit its reads repeat)"),
    ("LOCI_STR_SHORT", "1 (0: a flanking read too short for the trimming check keeps the copies of the repeats it passed)"),
    ("LOCI_STR_CI_ALL", "1 (0: the 95 % interval of a repeat allele only over the lengths allowed for the call)"),
    ("LOCI_STR_STUTTER", "1 (0: the same stutter for every repeat instead of the rates measured per repeat)"),
    ("LOCI_STR_FOREIGN", "1 (0: flanking reads count alike whatever their sequence; 1: at a single repeat, flanking reads that fit no spanning read come from an allele no read spans)"),
    ("LOCI_STR_SPLIT_UPPER", "1 (0: the interval of TBP and ATXN2 reaches up to the sum of the upper ends of their stretches)"),
    ("LOCI_STR_OPEN_END", "1 (0: an interval that reaches lengths no read can span is not marked as open)"),
    ("LOCI_STR_LOST_ALLELE", "1 (0: the other allele stays open up to 4 spanning reads; 1: up to 7)"),
    ("LOCI_STR_FEW_SPAN", "1 (0: the 95 % interval threshold is 0.83 log10 for every call; 1: a homozygous call from n <= 4 spanning reads adds n log10 2 for the other allele)"),
    ("LOCI_STR_TIE_ORDER", "1 (0: a stretch read backwards prefers copies in the later repeats on a tie; 1: in the earlier, as reads read forwards)"),
    ("LOCI_STR_IRR_DP", "1 (0: reads inside a repeat are aligned with the general graph run; 1: with a run on the unit cycle, same costs)"),
    ("LOCI_STR_SPAN_LIMIT", "1 (0: lengths up to 3 past the longest read evidence; 1: also up to the length no read can span)"),
    ("LOCI_STR_FLANK_EDIT", "1 (0: a flank is found in a read with up to 2 mismatches only; 1: also with up to 2 edits including insertions and deletions)"),
    ("LOCI_STR_CTX_CALLED", "1 (0: the other repeats of a locus take room in the read at reference length; 1: at the mean length called in the sample)"),
    ("LOCI_STR_CTX_PHASE", "1 (0: the other repeats of a locus take the same room on both alleles; 1: their shorter and longer length, paired with the alleles both ways)"),
    ("LOCI_STR_SPLIT", "1 (0: TBP is called as one GCA repeat; 1: also as the three stretches between its fixed interruptions, added up)"),
    ("LOCI_STR_SPLIT_FMR1", "1 (0: only TBP is split and its interval is the sum of the stretches; 1: FMR1 too, and the interval also spans that of the whole repeat)"),
    ("LOCI_STR_SPLIT_ATXN", "1 (0: ATXN1 and ATXN2 are called as one repeat; 1: also as the stretches between their fixed interruptions, added up)"),
    ("LOCI_STR_HET_PRIOR", "1 (0: flat prior over genotypes; 1: Hardy-Weinberg with equal allele frequencies, a heterozygote log10 2 above a homozygote)"),
    ("LOCI_STR_BOUND_CAP", "1 (0: flanking reads of a long allele expected up to its length; 1: up to the length a read can show beside its flank)"),
    ("LOCI_STR_CI_BOTH", "1 (0: the interval of an allele with the other allele at its call; 1: with reads inside the repeat over all pairs of lengths that fit)"),
    ("LOCI_STR_MATES", "1 (0: only reads placed at the locus; 1: also reads placed at another locus, or unmapped, whose mate lies at the locus)"),
    ("LOCI_STR_MATES_FAR", "1 (0: such reads only from the places of the catalog; 1: also from every place that holds a mate and, in the reference, the unit of the repeat)"),
    ("LOCI_STR_LONE", "1 (0: a second allele of a single spanning read is not called however well it fits; 1: when it explains the reads 10 times better, not for homopolymers)"),
    ("LOCI_STR_SHORT_FLANKS", "1 (0: a read counts for a repeat only with 20 bases of a flank, or as one inside it; 1: 8 bases at an end of the read are enough)"),
    ("LOCI_STR_IRR_PAIRS", "1 (0: pairs of two reads made only of the unit count for every repeat they lie at; 1: only beside a read inside the repeat whose mate holds a flank)"),
    ("LOCI_STR_MORE", "1 (0: lengths beside the genotype that several spanning reads show are not named)"),
    ("LOCI_STR_PASSED", "1 (0: a flanking read that ends just past a repeat counts as one that ends inside it, one unit too long; 1: the allele has at least the copies shown)"),
    ("LOCI_STR_IRR_PAIRED", "1 (0: every read made only of the unit counts; 1: only those in a proper pair, single-end reads all)"),
    ("LOCI_STR_SEX_OPEN", "1 (0: a sex also without reads of chrX or of the autosomes; 1: unknown then)"),
    ("LOCI_PGX_PHASE", "unset (0: pharmacogene diplotypes from the reads per position alone, without read pairs)"),
    ("LOCI_PGX_INDEL_ERR", "1 (0: read error 2 % at every position; 1: 6 % at indels whose alleles differ in length)"),
    ("LOCI_PGX_NOVEL", "1 (0: every alt read the pair does not carry costs the read error; 1: a variant no named allele of the pair carries costs at most 5 log10)"),
    ("LOCI_PGX_WOBBLE_SEEN", "1 (0: every choice of an open position counts, also those no read shows; 1: only bases a read shows)"),
    ("LOCI_PGX_CHOICE_DROP", "1 (0: an allele with more than 16 choices at its open positions keeps them all at once; 1: it loses those with the fewest reads down to 64)"),
    ("LOCI_PGX_D7_COMMON", "1 (0: only bases of the CYP2D7 reference count as misread; 1: also 42127512T, common in CYP2D7)"),
    ("LOCI_PGX_PRIOR_D6", "1 (0: no allele counts for CYP2D6 among diplotypes that explain the reads equally)"),
    ("LOCI_PGX_CYP2D6_HET", "1 (0: one copy after the depth also when the reads show two alleles; 1: two copies then)"),
    ("LOCI_PGX_WHOLE", "1 (0: DPYD HapB3 counts as two alleles, activity score 1.0 instead of 1.5)"),
    ("LOCI_PGX_ODDS", "1 (0: no odds from allele frequencies beside the diplotypes that explain the reads equally)"),
    ("LOCI_PGX_CYP2D6_HYBRID", "1 (0: CYP2D6 with at most two copies in the diplotype, no *36 and *68; 1: copies shared out between the alleles, *36+*10 and *68+*4 named)"),
    ("LOCI_PGX_CYP2D6_CN", "1 (0: CYP2D6 as two copies; 1: copies from depth and CYP2D6/CYP2D7 base shares, one copy = *5)"),
    ("LOCI_PGX_CYP2D6_JOINT", "1 (0: CYP2D6 + CYP2D7 copies from the depth alone; 1: from depth and share of CYP2D6 bases together)"),
    ("LOCI_PGX_CYP2D6_STAR13", "1 (0: CYP2D7 exon 1 on a CYP2D6 body goes unmentioned; 1: *13, no phenotype)"),
    ("LOCI_PGX_CYP2D6_STAR36", "1 (0: *36 alone on its chromosome reads as *10; 1: named beside it)"),
    ("LOCI_PGX_THREE", "1 (0: three different CYP2D6 alleles go unmentioned; 1: named, no phenotype)"),
    ("LOCI_PGX_PARALOG_SITE", "1 (0: 15 % CYP2D7 reads at every differing position; 1: only at 4, else 6 %)"),
    ("LOCI_PGX_MISREAD", "1 (0: the read error at 3 positions of CYP4F2 and RYR1 where foreign reads land; 1: 15 %)"),
    ("LOCI_PGX_PARALOG", "1 (0: the CYP2D7 base at a CYP2D6/CYP2D7 difference costs the read error 2 %; 1: 15 %)"),
    ("LOCI_PGX_PRIOR", "1 (0: among diplotypes that explain the reads equally the more specific first; 1: the one of the more common alleles, counts from 1000 Genomes)"),
    ("LOCI_PGX_UNTESTED", "1 (0: a gene is named also when positions of alleles that change the phenotype have no reads; 1: such a gene is not determined)"),
    ("LOCI_Y_ABSENT", "1 (0: a Y haplogroup from any derived marker; 1: none when under 10 % of the markers are covered, as in women)"),
    ("LOCI_PAGE", "1 (0: mt, y, repeats and pgx do not write PREFIX.html; loci-wgs all writes it once at the end)"),
    ("LOCI_STR_POS", "unset (0: repeat genotypes from the spanning reads first, without the read-position model)"),
];

/// header of a run: tool, version, commit, platform, command, parameters, inputs, reference
pub fn header(mode: &str, args: &[String], params: Value, inputs: Vec<Value>, reference: Value) {
    let set: serde_json::Map<String, Value> = std::env::vars().filter(|(k, _)| k.starts_with("LOCI_")).map(|(k, v)| (k, json!(v))).collect();
    let defaults: serde_json::Map<String, Value> = KNOBS.iter().map(|(k, d)| (k.to_string(), json!(d))).collect();
    let v = json!({
        "tool": "loci-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"),
        "platform": {"os": std::env::consts::OS, "arch": std::env::consts::ARCH, "cpus": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)},
        "mode": mode,
        // file names only, no folders
        "command": args.iter().enumerate().map(|(i, a)| if i == 0 { "loci-wgs".to_string() } else { a.rsplit(['/', '\\']).next().unwrap_or(a).to_string() }).collect::<Vec<_>>(),
        "parameters": params, "environment_set": set, "defaults": defaults,
        "inputs": inputs, "reference": reference,
    });
    let text = format!(
        "loci-wgs {} ({}) {} {}/{}, inputs: {}",
        env!("CARGO_PKG_VERSION"),
        option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"),
        mode,
        std::env::consts::OS,
        std::env::consts::ARCH,
        v["inputs"].as_array().map(|a| a.iter().map(|x| format!("{} {} B crc32 {}", x["name"].as_str().unwrap_or("?"), x["bytes"], x["crc32"].as_str().unwrap_or("-"))).collect::<Vec<_>>().join(", ")).unwrap_or_default()
    );
    emit("header", v, &text);
}

pub fn finish(ok: bool, outputs: Vec<String>) {
    emit("end_run", json!({"ok": ok, "seconds": (secs() * 1000.0).round() / 1000.0, "peak_mb": peak_mb(), "outputs": outputs}), &format!("run {} after {:.1}s", if ok { "finished" } else { "failed" }, secs()));
}

/// `loci-wgs diag PREFIX`: PREFIX.diag.tar with the run log and the program version, no results and
/// no reads, for a bug report
pub fn diag(args: &[String]) {
    let Some(prefix) = args.first() else { crate::errors::fail("LO-E001", "usage: loci-wgs diag PREFIX") };
    let prefix = prefix.trim_end_matches(".json").trim_end_matches(".log.jsonl").trim_end_matches(".mt").trim_end_matches(".y").trim_end_matches(".repeats").trim_end_matches(".pgx");
    let mut files: Vec<(String, Vec<u8>)> = vec![];
    // the logs of all parts, as far as they were run, and the one of `loci-wgs all`
    for part in ["", ".mt", ".y", ".repeats", ".pgx"] {
        for ext in ["log.jsonl", "log.txt"] {
            if let Ok(b) = std::fs::read(format!("{prefix}{part}.{ext}")) {
                files.push((format!("diag{part}.{ext}"), b));
            }
        }
    }
    if files.is_empty() {
        crate::errors::fail("LO-E021", &format!("{prefix}.*.log.jsonl: no run log found"));
    }
    let ver = format!("loci-wgs {}\ncommit {}\nos {} {}\n", env!("CARGO_PKG_VERSION"), option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"), std::env::consts::OS, std::env::consts::ARCH);
    files.push(("version.txt".into(), ver.into_bytes()));
    let out = format!("{prefix}.diag.tar");
    std::fs::write(&out, tar(&files)).unwrap_or_else(|e| crate::errors::fail("LO-E020", &format!("{out}: {e}")));
    println!("{out}");
}

/// a plain ustar archive (readable by tar, 7-Zip, Windows Explorer)
pub fn tar(files: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = vec![];
    for (name, data) in files {
        let mut h = [0u8; 512];
        h[..name.len().min(100)].copy_from_slice(&name.as_bytes()[..name.len().min(100)]);
        let put = |h: &mut [u8; 512], at: usize, len: usize, s: &str| h[at..at + s.len().min(len)].copy_from_slice(&s.as_bytes()[..s.len().min(len)]);
        put(&mut h, 100, 8, "0000644\0");
        put(&mut h, 108, 8, "0000000\0");
        put(&mut h, 116, 8, "0000000\0");
        put(&mut h, 124, 12, &format!("{:011o}\0", data.len()));
        put(&mut h, 136, 12, &format!("{:011o}\0", std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)));
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        put(&mut h, 257, 6, "ustar\0");
        put(&mut h, 263, 2, "00");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        put(&mut h, 148, 8, &format!("{sum:06o}\0 "));
        o.extend_from_slice(&h);
        o.extend_from_slice(data);
        o.resize(o.len().div_ceil(512) * 512, 0);
    }
    o.resize(o.len() + 1024, 0);
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_lines_and_tar() {
        let d = std::env::temp_dir().join(format!("lociwgs_log_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let pre = d.join("s").to_string_lossy().into_owned();
        start(&pre).unwrap();
        header("test", &["x".into()], json!({"threads": 1}), vec![file_info(&format!("{pre}.log.txt"))], json!({}));
        let s = begin("panel");
        s.end(json!({"pairs_in": 3, "kept": 2, "dropped_no_kmer": 1}));
        decision("mt", "haplogroup", "H2a2a1", "highest score", json!({"score": 1.0}));
        error("LO-E099", "test");
        finish(true, vec![]);
        let j = std::fs::read_to_string(format!("{pre}.log.jsonl")).unwrap();
        let lines: Vec<Value> = j.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines.len(), 6);
        assert!(lines.iter().all(|l| l["schema"] == SCHEMA));
        assert_eq!(lines[0]["kind"], "header");
        assert_eq!(lines[2]["counts"]["kept"], 2);
        assert_eq!(lines[4]["fix"], crate::errors::find("LO-E099").unwrap().fix);
        let t = std::fs::read_to_string(format!("{pre}.log.txt")).unwrap();
        assert_eq!(t.lines().count(), 6);
        let a = tar(&[("a.txt".into(), b"hello".to_vec())]);
        assert_eq!(a.len() % 512, 0);
        assert_eq!(&a[257..262], b"ustar");
        let _ = std::fs::remove_dir_all(&d);
    }
}
