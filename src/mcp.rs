//! `loci-wgs mcp`: Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line), so
//! that Claude and other agents can run loci-wgs and read what it did. It shows the same data as the
//! result files and the run log, never other data, and works only on this computer: it starts the
//! program itself as a child process and reads files, nothing goes over the network.
//! Tools: run_start, run_status, run_cancel (stops a run: the only changing action), result_read,
//! log_read, explain, version. Resources: the manual pages and the files of the runs it started.

use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::process::{Child, Command, Stdio};

const PROTOCOL: &str = "2025-06-18";

/// manual pages, compiled in
pub const PAGES: &[(&str, &str)] = &[
    ("index", include_str!("../docs/README.md")),
    ("befehle", include_str!("../docs/befehle.md")),
    ("verfahren", include_str!("../docs/verfahren.md")),
    ("ausgabe", include_str!("../docs/ausgabe.md")),
    ("bericht", include_str!("../docs/bericht.md")),
    ("daten", include_str!("../docs/daten.md")),
    ("protokoll", include_str!("../docs/protokoll.md")),
    ("mcp", include_str!("../docs/mcp.md")),
    ("fehlercodes", include_str!("../docs/fehlercodes.md")),
];

/// result files a run writes, by part
const EXTS: &[(&str, &str)] = &[
    ("json", "application/json"),
    ("report.json", "application/json"),
    ("log.jsonl", "application/jsonl"),
    ("log.txt", "text/plain"),
    ("mt.json", "application/json"),
    ("mt.tsv", "text/tab-separated-values"),
    ("mt.hsd", "text/tab-separated-values"),
    ("y.json", "application/json"),
    ("y.tsv", "text/tab-separated-values"),
    ("mt.log.jsonl", "application/jsonl"),
    ("mt.log.txt", "text/plain"),
    ("y.log.jsonl", "application/jsonl"),
    ("y.log.txt", "text/plain"),
    ("repeats.json", "application/json"),
    ("repeats.tsv", "text/tab-separated-values"),
    ("repeats.log.jsonl", "application/jsonl"),
    ("repeats.log.txt", "text/plain"),
    ("pgx.json", "application/json"),
    ("pgx.tsv", "text/tab-separated-values"),
    ("pgx.log.jsonl", "application/jsonl"),
    ("pgx.log.txt", "text/plain"),
    ("html", "text/html"),
];

struct Run {
    prefix: String,
    part: String,
    child: Child,
    cancelled: bool,
}

struct Server {
    runs: BTreeMap<String, Run>,
    next: u64,
}

fn tools() -> Value {
    let s = |props: Value, req: &[&str]| json!({"type": "object", "properties": props, "required": req});
    json!([
        {"name": "run_start", "title": "Start a loci-wgs run",
         "description": "Start loci-wgs on this computer. part = all (every part with one call, one summary, report part and page; needs data = the folder loci-wgs setup filled, and reference) or mt (mtDNA variants, heteroplasmy, haplogroup; needs tree = folder of the PhyloTree files) or y (Y haplogroup; needs tree = tree.json and markers = marker list) or repeats (repeat lengths at the loci of the catalog; reference needed; optional catalog and sex = male or female) or pgx (star alleles of pharmacogenes; tree = folder of the PharmCAT allele definition files; reference needed; optional genes = comma-separated list). input = an indexed BAM or CRAM (CRAM: add the reference FASTA as reference). Results and the run log are written to PREFIX.*. Returns a run_id.",
         "inputSchema": s(json!({"part": {"type": "string", "enum": ["all", "mt", "y", "repeats", "pgx"]}, "input": {"type": "string"}, "prefix": {"type": "string", "description": "output prefix, e.g. /data/out/SAMPLE"}, "tree": {"type": "string"}, "markers": {"type": "string"}, "data": {"type": "string", "description": "data folder of loci-wgs setup (part all)"}, "reference": {"type": "string"}, "catalog": {"type": "string"}, "genes": {"type": "string"}, "sex": {"type": "string", "enum": ["male", "female"]}, "threads": {"type": "integer"}, "trace": {"type": "string", "description": "subjects to follow in detail, e.g. 16189C, M269 or HTT"}}), &["part", "input", "prefix"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": false, "openWorldHint": false}},
        {"name": "run_status", "title": "Status and progress of a run",
         "description": "State (running, finished, failed, interrupted, cancelled), last step, progress, and the error with its code if the run failed. Give run_id, or prefix for any run with a log.",
         "inputSchema": s(json!({"run_id": {"type": "string"}, "prefix": {"type": "string"}, "part": {"type": "string", "enum": ["all", "mt", "y", "repeats", "pgx"]}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "run_cancel", "title": "Stop a run",
         "description": "Stops a run that this server started. Its partial files stay; the log ends without end_run.",
         "inputSchema": s(json!({"run_id": {"type": "string"}}), &["run_id"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": true, "openWorldHint": false}},
        {"name": "result_read", "title": "Read the result",
         "description": "The result of a finished run: part all = the report part PREFIX.report.json (schema genome.report.v1: every finding with how certain it is, tables, quality, limits, texts in German and English); PREFIX.mt.json (schema genome.loci-wgs.mt.v1: variants with level, profile, haplogroup with score, missing and extra polymorphisms) or PREFIX.y.json (schema genome.loci-wgs.y.v1: haplogroup, markers on its path, conflicts) or PREFIX.repeats.json (schema genome.loci-wgs.repeats.v1: genotype, interval and reads per repeat) or PREFIX.pgx.json (schema genome.loci-wgs.pgx.v1: diplotype per gene with the reads per position). part = all, mt, y, repeats or pgx.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "part": {"type": "string", "enum": ["all", "mt", "y", "repeats", "pgx"]}}), &["prefix", "part"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "log_read", "title": "Read and filter the run log",
         "description": "Events of the run log PREFIX.mt.log.jsonl, PREFIX.y.log.jsonl or PREFIX.repeats.log.jsonl (part mt, y or repeats; without part the first that exists; schema genome.log.v1), filtered by kind (header, begin, end, progress, decision, trace, note, warn, error, end_run), step, text contained, and events after a sequence number. At most limit events (default 200), the last ones when more match.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "part": {"type": "string", "enum": ["all", "mt", "y", "repeats", "pgx"]}, "kind": {"type": "string"}, "step": {"type": "string"}, "contains": {"type": "string"}, "after_seq": {"type": "integer"}, "limit": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "explain", "title": "Explain a result",
         "description": "Everything the run recorded about one subject: haplogroup (the decision with score, the runner-up, missing and extra polymorphisms or markers), notation (alignment rules applied), or a traced polymorphism/marker: decisions with reason and values, trace events and errors.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "part": {"type": "string", "enum": ["all", "mt", "y", "repeats", "pgx"]}, "subject": {"type": "string", "description": "haplogroup, notation, a repeat such as HTT, or a traced subject such as 16189C"}}), &["prefix", "subject"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "version", "title": "Program version",
         "description": "Version and commit of loci-wgs and the schemas it writes.",
         "inputSchema": s(json!({}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}}
    ])
}

/// each part writes its own log: PREFIX.mt.log.jsonl, PREFIX.y.log.jsonl, PREFIX.repeats.log.jsonl; without a part the
/// first that exists
fn log_path(prefix: &str, part: Option<&str>) -> String {
    match part {
        Some("all") => format!("{prefix}.log.jsonl"),
        Some(p) => format!("{prefix}.{p}.log.jsonl"),
        None => ["mt", "y", "repeats", "pgx"].iter().map(|p| format!("{prefix}.{p}.log.jsonl")).find(|f| std::path::Path::new(f).is_file()).unwrap_or(format!("{prefix}.mt.log.jsonl")),
    }
}

fn read_log(prefix: &str, part: Option<&str>) -> Result<Vec<Value>, String> {
    let p = log_path(prefix, part);
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
    Ok(s.lines().filter_map(|l| serde_json::from_str(l).ok()).collect())
}

fn str_arg<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(|v| v.as_str()).filter(|s| !s.is_empty())
}

impl Server {
    fn status_of(&mut self, run_id: Option<&str>, prefix: Option<&str>, part: Option<&str>) -> Result<Value, String> {
        let (prefix, part, mut state) = match run_id {
            Some(id) => {
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let st = match r.child.try_wait() {
                    Ok(None) => "running",
                    Ok(Some(_)) if r.cancelled => "cancelled",
                    Ok(Some(e)) if e.success() => "finished",
                    Ok(Some(_)) => "failed",
                    Err(_) => "unknown",
                };
                (r.prefix.clone(), Some(r.part.clone()), Some(st))
            }
            None => (prefix.ok_or("give run_id or prefix")?.to_string(), part.map(|p| p.to_string()), None),
        };
        let ev = read_log(&prefix, part.as_deref()).unwrap_or_default();
        let last = |k: &str| ev.iter().rev().find(|e| e["kind"] == k).cloned();
        let err = last("error");
        let end = last("end_run");
        if state.is_none() {
            state = Some(if err.is_some() { "failed" } else if end.is_some() { "finished" } else if ev.is_empty() { "no log" } else { "running or interrupted" });
        }
        let step = ev.iter().rev().find(|e| e["kind"] == "begin" || e["kind"] == "end").map(|e| json!({"step": e["step"], "kind": e["kind"], "t": e["t"]}));
        Ok(json!({"prefix": prefix, "state": state, "progress": last("progress"), "last_step": step, "error": err, "end": end, "events": ev.len()}))
    }

    fn call(&mut self, name: &str, a: &Value) -> Result<Value, String> {
        match name {
            "run_start" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let part = str_arg(a, "part").ok_or("part missing (all, mt, y, repeats or pgx)")?;
                let input = str_arg(a, "input").ok_or("input missing")?;
                let mut args: Vec<String> = vec![part.into(), input.into()];
                match part {
                    "all" => args.extend(["--data".into(), str_arg(a, "data").ok_or("data missing (folder of loci-wgs setup)")?.into()]),
                    "mt" => args.push(str_arg(a, "tree").ok_or("tree missing")?.into()),
                    "y" => {
                        args.push(str_arg(a, "tree").ok_or("tree missing")?.into());
                        args.push(str_arg(a, "markers").ok_or("markers missing (Y marker list)")?.into());
                    }
                    "pgx" => {
                        args.push(str_arg(a, "tree").ok_or("tree missing (folder of the allele definition files)")?.into());
                        if let Some(g) = str_arg(a, "genes") {
                            args.extend(["--genes".into(), g.into()]);
                        }
                    }
                    "repeats" => {
                        if let Some(c) = str_arg(a, "catalog") {
                            args.extend(["--catalog".into(), c.into()]);
                        }
                        if let Some(x) = str_arg(a, "sex") {
                            args.extend(["--sex".into(), x.into()]);
                        }
                    }
                    _ => return Err("part is all, mt, y, repeats or pgx".into()),
                }
                args.push(prefix.into());
                if let Some(r) = str_arg(a, "reference") {
                    args.extend(["--ref".into(), r.into()]);
                }
                if let Some(t) = a.get("threads").and_then(|v| v.as_u64()) {
                    args.extend(["-t".into(), t.to_string()]);
                }
                if let Some(t) = str_arg(a, "trace") {
                    args.extend(["--trace".into(), t.into()]);
                }
                let exe = std::env::current_exe().map_err(|e| e.to_string())?;
                let child = Command::new(exe).args(&args).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
                self.next += 1;
                let id = format!("run{}", self.next);
                self.runs.insert(id.clone(), Run { prefix: prefix.into(), part: part.into(), child, cancelled: false });
                Ok(json!({"run_id": id, "prefix": prefix, "log": log_path(prefix, Some(part))}))
            }
            "run_status" => self.status_of(str_arg(a, "run_id"), str_arg(a, "prefix"), str_arg(a, "part")),
            "run_cancel" => {
                let id = str_arg(a, "run_id").ok_or("run_id missing")?;
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let was = matches!(r.child.try_wait(), Ok(None));
                if was {
                    r.cancelled = true;
                    let _ = r.child.kill();
                    let _ = r.child.wait();
                }
                Ok(json!({"run_id": id, "stopped": was, "note": if was { "run stopped; partial files stay" } else { "the run had already ended" }}))
            }
            "result_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let part = str_arg(a, "part").ok_or("part missing (all, mt, y, repeats or pgx)")?;
                if !["all", "mt", "y", "repeats", "pgx"].contains(&part) {
                    return Err("part is all, mt, y, repeats or pgx".into());
                }
                let file = format!("{prefix}.{}.json", if part == "all" { "report" } else { part });
                let t = std::fs::read_to_string(&file).map_err(|e| format!("no {part} result for {prefix}: {e}"))?;
                serde_json::from_str(&t).map_err(|e| format!("{file}: {e}"))
            }
            "log_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let ev = read_log(prefix, str_arg(a, "part"))?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(200) as usize;
                let after = a.get("after_seq").and_then(|v| v.as_u64()).unwrap_or(0);
                let (kind, step, contains) = (str_arg(a, "kind"), str_arg(a, "step"), str_arg(a, "contains"));
                let m: Vec<&Value> = ev
                    .iter()
                    .filter(|e| e["seq"].as_u64().unwrap_or(0) > after)
                    .filter(|e| kind.is_none_or(|k| e["kind"] == k))
                    .filter(|e| step.is_none_or(|s| e["step"].as_str().is_some_and(|x| x == s || x.starts_with(&format!("{s} ")))))
                    .filter(|e| contains.is_none_or(|c| e.to_string().contains(c)))
                    .collect();
                let n = m.len();
                Ok(json!({"matched": n, "returned": n.min(limit), "events": m[n.saturating_sub(limit)..]}))
            }
            "explain" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let g = str_arg(a, "subject").ok_or("subject missing")?;
                let ev = read_log(prefix, str_arg(a, "part"))?;
                let key = g.to_ascii_lowercase().replace('-', "");
                let mine = |e: &&Value| {
                    let sub = e["subject"].as_str().unwrap_or("").to_ascii_lowercase().replace('-', "");
                    sub == key || sub.starts_with(&format!("{key} "))
                };
                let decisions: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "decision").filter(mine).collect();
                let traces: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "trace").filter(mine).collect();
                let errors: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "error").collect();
                let mut result: Vec<Value> = ["mt", "y"]
                    .iter()
                    .filter_map(|p| std::fs::read_to_string(format!("{prefix}.{p}.json")).ok())
                    .filter_map(|t| serde_json::from_str::<Value>(&t).ok())
                    .map(|j| if key == "haplogroup" { if j.get("haplogroup").is_some() { j["haplogroup"].clone() } else { json!({"best": j["best"], "runners_up": j["runners_up"], "path_conflicts": j["path_conflicts"]}) } } else { Value::Null })
                    .filter(|v| !v.is_null())
                    .collect();
                // a pharmacogene: its call with the reads behind it
                if let Some(j) = std::fs::read_to_string(format!("{prefix}.pgx.json")).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok()) {
                    for x in j["genes"].as_array().into_iter().flatten() {
                        if x["gene"].as_str().is_some_and(|i| i.to_ascii_lowercase() == key) {
                            result.push(x.clone());
                        }
                    }
                }
                // a repeat: its call with the reads behind it
                if let Some(j) = std::fs::read_to_string(format!("{prefix}.repeats.json")).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok()) {
                    for l in j["loci"].as_array().into_iter().flatten() {
                        for v in l["variants"].as_array().into_iter().flatten() {
                            if v["id"].as_str().is_some_and(|i| i.to_ascii_lowercase().replace('-', "") == key) {
                                result.push(v.clone());
                            }
                        }
                    }
                }
                if decisions.is_empty() && traces.is_empty() && result.is_empty() {
                    return Err(format!("nothing recorded about {g}; subjects are haplogroup, notation, a repeat id, or a subject traced with --trace"));
                }
                let summary: Vec<String> = decisions.iter().map(|d| format!("{}: {} because {}", d["subject"].as_str().unwrap_or(""), d["decision"].as_str().unwrap_or(""), d["reason"].as_str().unwrap_or(""))).collect();
                Ok(json!({"subject": g, "summary": summary, "decisions": decisions, "trace": traces, "errors": errors, "result": result}))
            }
            "version" => Ok(json!({
                "tool": "loci-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"),
                "log_schema": crate::runlog::SCHEMA, "result_schemas": ["genome.loci-wgs.v1", "genome.report.v1", "genome.loci-wgs.mt.v1", "genome.loci-wgs.y.v1", "genome.loci-wgs.repeats.v1", "genome.loci-wgs.pgx.v1"],
            })),
            _ => Err(format!("unknown tool {name}")),
        }
    }

    fn resources(&self) -> Value {
        let mut v: Vec<Value> = PAGES.iter().map(|(n, _)| json!({"uri": format!("loci-wgs://manual/{n}"), "name": format!("manual: {n}"), "mimeType": "text/markdown"})).collect();
        for (id, r) in &self.runs {
            for &(ext, mime) in EXTS {
                let p = format!("{}.{ext}", r.prefix);
                if std::path::Path::new(&p).is_file() {
                    v.push(json!({"uri": format!("file://{}", abs(&p)), "name": format!("{id}: {ext}"), "mimeType": mime}));
                }
            }
        }
        json!(v)
    }

    fn read_resource(&self, uri: &str) -> Result<Value, String> {
        if let Some(n) = uri.strip_prefix("loci-wgs://manual/") {
            let (_, t) = PAGES.iter().find(|(k, _)| *k == n).ok_or(format!("no manual page {n}"))?;
            return Ok(json!({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": t}]}));
        }
        let p = uri.strip_prefix("file://").ok_or("unknown resource")?;
        // only the result and log files of runs started here
        let ok = self.runs.values().any(|r| {
            let rp = abs(&r.prefix);
            EXTS.iter().any(|(e, _)| p == format!("{rp}.{e}"))
        });
        if !ok {
            return Err("only the result and log files of runs started by this server can be read".into());
        }
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Ok(json!({"contents": [{"uri": uri, "text": t}]}))
    }

    fn handle(&mut self, m: &Value) -> Option<Value> {
        let id = m.get("id").cloned();
        let method = m["method"].as_str().unwrap_or("");
        let p = &m["params"];
        let res: Result<Value, (i64, String)> = match method {
            "initialize" => Ok(json!({
                "protocolVersion": p["protocolVersion"].as_str().unwrap_or(PROTOCOL),
                "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}},
                "serverInfo": {"name": "loci-wgs", "title": "loci-wgs special loci from WGS", "version": env!("CARGO_PKG_VERSION")},
                "instructions": "mtDNA variants with heteroplasmy and haplogroup, the Y haplogroup, repeat lengths at disease loci and star alleles of pharmacogenes, from whole-genome sequencing reads on this computer. Start with run_start (part all, or one of mt, y, repeats, pgx), follow with run_status, then read result_read and explain (subject haplogroup, a repeat such as HTT or a gene such as CYP2C19). Research use only."
            })),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": tools()})),
            "tools/call" => {
                let name = p["name"].as_str().unwrap_or("");
                let args = p.get("arguments").cloned().unwrap_or(json!({}));
                Ok(match self.call(name, &args) {
                    Ok(v) => json!({"content": [{"type": "text", "text": serde_json::to_string_pretty(&v).unwrap_or_default()}], "structuredContent": v, "isError": false}),
                    Err(e) => json!({"content": [{"type": "text", "text": e}], "isError": true}),
                })
            }
            "resources/list" => Ok(json!({"resources": self.resources()})),
            "resources/read" => self.read_resource(p["uri"].as_str().unwrap_or("")).map_err(|e| (-32002, e)),
            _ if id.is_none() => return None,
            _ => Err((-32601, format!("method not found: {method}"))),
        };
        let id = id?;
        Some(match res {
            Ok(r) => json!({"jsonrpc": "2.0", "id": id, "result": r}),
            Err((c, e)) => json!({"jsonrpc": "2.0", "id": id, "error": {"code": c, "message": e}}),
        })
    }
}

fn abs(p: &str) -> String {
    let pb = std::path::Path::new(p);
    let full = if pb.is_absolute() { pb.to_path_buf() } else { std::env::current_dir().map(|d| d.join(pb)).unwrap_or(pb.to_path_buf()) };
    full.to_string_lossy().into_owned()
}

pub fn run() {
    let mut s = Server { runs: BTreeMap::new(), next: 0 };
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(Value::Array(batch)) => {
                let r: Vec<Value> = batch.iter().filter_map(|m| s.handle(m)).collect();
                if r.is_empty() { None } else { Some(json!(r)) }
            }
            Ok(m) => s.handle(&m),
            Err(e) => Some(json!({"jsonrpc": "2.0", "id": null, "error": {"code": -32700, "message": format!("parse error: {e}")}})),
        };
        if let Some(r) = reply {
            let _ = writeln!(out, "{r}");
            let _ = out.flush();
        }
    }
    // runs started here end with the server
    for r in s.runs.values_mut() {
        if matches!(r.child.try_wait(), Ok(None)) {
            let _ = r.child.kill();
        }
    }
}

#[cfg(test)]
pub fn tool_names() -> Vec<String> {
    tools().as_array().map(|a| a.iter().filter_map(|t| t["name"].as_str().map(|s| s.to_string())).collect()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_tool_has_a_manual_section() {
        let doc = include_str!("../docs/mcp.md");
        for t in super::tool_names() {
            assert!(doc.contains(&format!("## {t}")), "tool {t} missing in docs/mcp.md");
        }
    }
}
