//! `loci-wgs all`: every part (mt, y, repeats, pgx) with one call. Each part runs as its own process
//! of this program, so that a part that fails does not take the others with it. At the end one
//! summary `PREFIX.json`, the report part `PREFIX.report.json` and the page `PREFIX.html`.
//! Exit code 0 = every part finished, 3 = report written but a part failed, 1 = no part finished.
use crate::errors::{self, fail};
use crate::{html, report, runlog, setup};
use serde_json::{json, Map, Value};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

pub const SCHEMA: &str = "genome.loci-wgs.v1";
pub const PARTS: [&str; 4] = ["mt", "y", "repeats", "pgx"];
pub const USAGE: &str = "loci-wgs all INPUT.bam|INPUT.cram OUTPREFIX --ref REF.fa --data DATA_DIR [--sex male|female] [--parts mt,y,repeats,pgx] [-t N]";

pub struct Options {
    pub input: String,
    pub prefix: String,
    pub reference: String,
    pub data: String,
    pub sex: Option<String>,
    pub parts: Vec<String>,
    pub threads: usize,
}

/// positions, or --bam/--cram and --out
pub fn parse(args: &[String]) -> Result<Options, String> {
    let mut o = Options { input: String::new(), prefix: String::new(), reference: String::new(), data: std::env::var("LOCI_DATA").unwrap_or_default(), sex: None, parts: PARTS.iter().map(|p| p.to_string()).collect(), threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1) };
    let mut pos: Vec<&String> = vec![];
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if !a.starts_with('-') {
            pos.push(a);
            continue;
        }
        let v = it.next().ok_or(format!("{a} without a value"))?.clone();
        match a.as_str() {
            "--bam" | "--cram" => o.input = v,
            "--out" => o.prefix = v,
            "--ref" => o.reference = v,
            "--data" => o.data = v,
            "--sex" if v == "male" || v == "female" => o.sex = Some(v),
            "--sex" => return Err("--sex is male or female".into()),
            "--parts" => {
                o.parts = v.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect();
                if let Some(x) = o.parts.iter().find(|p| !PARTS.contains(&p.as_str())) {
                    return Err(format!("unknown part {x} (mt, y, repeats, pgx)"));
                }
            }
            "-t" | "--threads" => o.threads = v.parse().ok().filter(|n| *n > 0).ok_or(format!("{a} {v}: not a number of threads"))?,
            _ => return Err(format!("unknown option {a}")),
        }
    }
    let mut pos = pos.into_iter();
    for x in [&mut o.input, &mut o.prefix] {
        if x.is_empty() {
            *x = pos.next().cloned().unwrap_or_default();
        }
    }
    if pos.next().is_some() {
        return Err("too many arguments".into());
    }
    for (x, what) in [(&o.input, "INPUT"), (&o.prefix, "OUTPREFIX"), (&o.reference, "--ref"), (&o.data, "--data")] {
        if x.is_empty() {
            return Err(format!("{what} missing"));
        }
    }
    if o.parts.is_empty() {
        return Err("--parts is empty".into());
    }
    Ok(o)
}

fn has_index(input: &str) -> bool {
    let bare = input.rsplit_once('.').map(|x| x.0).unwrap_or(input);
    [format!("{input}.bai"), format!("{input}.csi"), format!("{input}.crai"), format!("{bare}.bai"), format!("{bare}.crai")].iter().any(|p| std::path::Path::new(p).is_file())
}

fn part_args(o: &Options, part: &str, threads: usize) -> Vec<String> {
    let d = |p: &str| std::path::Path::new(&o.data).join(p).to_string_lossy().into_owned();
    let mut a = vec![part.to_string(), o.input.clone()];
    match part {
        "mt" => a.push(d("mt")),
        "y" => a.extend([d("y/tree.json"), d("y/new_positions.txt")]),
        "pgx" => a.push(d("pgx")),
        _ => {}
    }
    a.extend([o.prefix.clone(), "--ref".into(), o.reference.clone(), "-t".into(), threads.to_string()]);
    if let ("repeats", Some(s)) = (part, &o.sex) {
        a.extend(["--sex".into(), s.clone()]);
    }
    a
}

/// one part as a process; its entry in the summary
fn run_part(o: &Options, part: &str, threads: usize) -> Value {
    let step = runlog::begin(part);
    let t = runlog::secs();
    let st = std::env::current_exe().and_then(|exe| Command::new(exe).args(part_args(o, part, threads)).env("LOCI_PAGE", "0").stdin(Stdio::null()).stdout(Stdio::null()).status());
    let seconds = ((runlog::secs() - t) * 10.0).round() / 10.0;
    let name = std::path::Path::new(&o.prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let log = std::fs::read_to_string(format!("{}.{part}.log.jsonl", o.prefix)).unwrap_or_default();
    let out = match st {
        Ok(s) if s.success() => json!({"state": "done", "seconds": seconds, "result": format!("{name}.{part}.json"), "log": format!("{name}.{part}.log.jsonl")}),
        other => {
            let e = log.lines().rev().filter_map(|l| serde_json::from_str::<Value>(l).ok()).find(|e| e["kind"] == "error");
            let error = e.map(|e| json!({"code": e["code"], "message": e["message"], "cause": e["cause"], "action": e["fix"]})).unwrap_or_else(|| {
                let c = errors::find("LO-E099").unwrap();
                json!({"code": c.code, "message": other.map(|s| format!("{part} ended with {s}")).unwrap_or_else(|e| format!("{part} could not be started: {e}")), "cause": c.cause, "action": c.fix})
            });
            runlog::warn(part, &format!("part failed: {} {}", error["code"].as_str().unwrap_or(""), error["message"].as_str().unwrap_or("")));
            json!({"state": "failed", "seconds": seconds, "error": error, "log": format!("{name}.{part}.log.jsonl")})
        }
    };
    step.end(json!({"state": out["state"]}));
    out
}

fn read(p: &str) -> Value {
    std::fs::read_to_string(p).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null)
}

pub fn run(args: &[String]) {
    let o = parse(args).unwrap_or_else(|e| fail("LO-E001", &format!("{e}\nusage:\n  {USAGE}")));
    if let Err(e) = runlog::start(&o.prefix) {
        fail("LO-E020", &format!("{}.log.jsonl: {e}", o.prefix));
    }
    // results of an earlier run under this prefix must not end up in this report
    for p in PARTS {
        for ext in ["json", "tsv", "hsd", "log.jsonl", "log.txt"] {
            let _ = std::fs::remove_file(format!("{}.{p}.{ext}", o.prefix));
        }
    }
    for ext in ["json", "report.json", "html"] {
        let _ = std::fs::remove_file(format!("{}.{ext}", o.prefix));
    }
    let mut cmd = vec!["loci-wgs all".to_string()];
    cmd.extend(args.iter().cloned());
    runlog::header("all", &cmd, json!({"threads": o.threads, "parts": o.parts, "sex": o.sex}), vec![runlog::file_info(&o.input)], runlog::file_info(&o.reference));
    for p in [&o.input, &o.reference] {
        if !std::path::Path::new(p).is_file() {
            fail("LO-E010", p);
        }
    }
    let gone: Vec<&str> = setup::missing(&o.data, false).iter().map(|f| f.path).filter(|p| o.parts.iter().any(|x| p.starts_with(&format!("{x}/")))).collect();
    if !gone.is_empty() {
        fail("LO-E034", &format!("{}: {} files missing or not of this version ({}{})", o.data, gone.len(), gone[..gone.len().min(3)].join(", "), if gone.len() > 3 { ", ..." } else { "" }));
    }
    if !has_index(&o.input) {
        runlog::warn("input", "no index (.bai, .csi, .crai) beside the input: every part reads the whole file");
        eprintln!("warning: no index beside {}: every part reads the whole file", o.input);
    }
    // the Y part takes as long as the others together: with enough threads it runs beside them
    let lanes: Vec<Vec<&str>> = if o.threads >= 4 && o.parts.len() > 1 && o.parts.iter().any(|p| p == "y") {
        vec![vec!["y"], o.parts.iter().map(|p| p.as_str()).filter(|p| *p != "y").collect()]
    } else {
        vec![o.parts.iter().map(|p| p.as_str()).collect()]
    };
    let threads = (o.threads / lanes.len()).max(1);
    let got: Mutex<Map<String, Value>> = Mutex::new(Map::new());
    let done = AtomicUsize::new(0);
    let total = o.parts.len() + 1;
    let since = runlog::secs();
    runlog::progress("parts", 0, total, since);
    std::thread::scope(|s| {
        for lane in &lanes {
            let (o, got, done) = (&o, &got, &done);
            s.spawn(move || {
                for p in lane {
                    let r = run_part(o, p, threads);
                    got.lock().unwrap().insert(p.to_string(), r);
                    runlog::progress("parts", done.fetch_add(1, Ordering::Relaxed) + 1, total, since);
                }
            });
        }
    });
    let mut got = got.into_inner().unwrap();
    let mut parts = Map::new();
    for p in PARTS {
        parts.insert(p.to_string(), got.remove(p).unwrap_or(json!({"state": "skipped"})));
    }
    let failed: Vec<&str> = PARTS.into_iter().filter(|p| parts[*p]["state"] == "failed").collect();
    let ok = PARTS.iter().filter(|p| parts[**p]["state"] == "done").count();

    let (mt, y, rep, pgx) = (read(&format!("{}.mt.json", o.prefix)), read(&format!("{}.y.json", o.prefix)), read(&format!("{}.repeats.json", o.prefix)), read(&format!("{}.pgx.json", o.prefix)));
    let sample = std::path::Path::new(&o.prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let sum = json!({
        "schema": SCHEMA,
        "tool": "loci-wgs",
        "version": env!("CARGO_PKG_VERSION"),
        "commit": option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"),
        "sample": sample,
        "assembly": "GRCh38",
        "state": if failed.is_empty() { "done" } else if ok > 0 { "partial" } else { "failed" },
        "sex": if rep["sex"].is_string() { rep["sex"].clone() } else { json!(o.sex) },
        "parts": parts,
        "results": {
            "mt_haplogroup": mt["haplogroup"]["best"]["haplogroup"],
            "y_haplogroup": y["best"]["haplogroup"],
            "repeats": rep["loci"].as_array().map(|l| l.iter().flat_map(|x| x["variants"].as_array().cloned().unwrap_or_default()).map(|v| (v["id"].as_str().unwrap_or("").to_string(), v["genotype"].clone())).collect::<Map<_, _>>()),
            "pharmacogenes": pgx["genes"].as_array().map(|g| g.iter().map(|x| (x["gene"].as_str().unwrap_or("").to_string(), x["diplotype"].clone())).collect::<Map<_, _>>()),
        },
    });
    let mut out = vec![format!("{}.json", o.prefix)];
    if let Err(e) = std::fs::write(&out[0], serde_json::to_string_pretty(&sum).unwrap() + "\n") {
        fail("LO-E020", &format!("{}: {e}", out[0]));
    }
    if ok == 0 {
        eprintln!("error: no part finished");
        runlog::finish(false, out);
        std::process::exit(1);
    }
    let step = runlog::begin("report");
    out.push(report::write(&o.prefix).unwrap_or_else(|e| fail("LO-E020", &e)));
    match html::write(&o.prefix) {
        Ok(p) => out.push(p),
        Err(e) => runlog::warn("html", &e),
    }
    step.end(json!({}));
    runlog::progress("parts", total, total, since);
    eprintln!("{sample}: {ok} of {} parts finished{}, {:.1} s", o.parts.len(), if failed.is_empty() { String::new() } else { format!(", failed: {}", failed.join(", ")) }, runlog::secs());
    runlog::finish(failed.is_empty(), out);
    if !failed.is_empty() {
        std::process::exit(3);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_ways_to_name_input_and_output() {
        let v = |s: &str| s.split(' ').map(String::from).collect::<Vec<_>>();
        let a = parse(&v("X.bam out/S --ref R.fa --data D -t 3")).unwrap();
        let b = parse(&v("--ref R.fa --cram X.bam --out out/S --data D --threads 3")).unwrap();
        for o in [&a, &b] {
            assert_eq!((o.input.as_str(), o.prefix.as_str(), o.reference.as_str(), o.data.as_str(), o.threads), ("X.bam", "out/S", "R.fa", "D", 3));
            assert_eq!(o.parts.len(), 4);
        }
        assert!(parse(&v("X.bam --ref R.fa --data D")).is_err());
        assert!(parse(&v("X.bam S more --ref R.fa --data D")).is_err());
        assert!(parse(&v("X.bam S --ref R.fa --data D --parts mt,z")).is_err());
        assert_eq!(part_args(&a, "y", 2)[2..4], [std::path::Path::new("D").join("y/tree.json").to_string_lossy().into_owned(), std::path::Path::new("D").join("y/new_positions.txt").to_string_lossy().into_owned()]);
    }
}
