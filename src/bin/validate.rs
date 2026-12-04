//! loci-wgs-validate: the numbers of loci-wgs (and of the original tools) against truths that do not
//! come from these tools. Every table of the paper and of a pull request comes from here.
//!
//! mt: the haplogroup is inherited from the mother unchanged, so mother and child must get the same
//!     group (1000 Genomes trios); the polymorphisms the group expects but the sample lacks
//!     ("missing") and those it does not explain ("extra") show the quality of the variant calls.
//! y:  father and son must get the same group; the deepest SNP that Poznik et al. 2016 observed in
//!     the same man (other sequence data) must lie on the path of the group.

use lociwgs::html::wilson;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};

const USAGE: &str = "loci-wgs-validate mt RESULT_DIR --trios TRIOS.tsv [--dev DEV.txt] [--base RESULT_DIR] [--other NAME=HAPLOGROUPS.tsv]... [--out FILE.tsv]
  loci-wgs-validate y RESULT_DIR --tree TREE.json --positions POSITIONS.txt --truth POZNIK.txt --pairs FATHER_SON.tsv [--dev DEV.txt] [--out FILE.tsv]";

fn die(m: &str) -> ! {
    eprintln!("{m}\nusage:\n  {USAGE}");
    std::process::exit(1);
}

fn opt(a: &[String], k: &str) -> Option<String> {
    a.iter().position(|x| x == k).and_then(|i| a.get(i + 1)).cloned()
}

fn opts(a: &[String], k: &str) -> Vec<String> {
    a.windows(2).filter(|w| w[0] == k).map(|w| w[1].clone()).collect()
}

fn lines(p: &str) -> Vec<String> {
    std::fs::read_to_string(p).unwrap_or_else(|e| die(&format!("{p}: {e}"))).lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(String::from).collect()
}

fn set_of(p: Option<String>) -> HashSet<String> {
    p.map(|p| lines(&p).iter().map(|l| l.split_whitespace().next().unwrap_or("").to_string()).collect()).unwrap_or_default()
}

/// every PREFIX.<part>.json in a folder, by sample
fn results(dir: &str, part: &str) -> BTreeMap<String, Value> {
    let mut m = BTreeMap::new();
    let suffix = format!(".{part}.json");
    for e in std::fs::read_dir(dir).unwrap_or_else(|e| die(&format!("{dir}: {e}"))) {
        let p = e.unwrap().path();
        let n = p.file_name().unwrap().to_string_lossy().to_string();
        if let Some(s) = n.strip_suffix(&suffix) {
            let v: Value = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap_or_else(|e| die(&format!("{}: {e}", p.display())));
            m.insert(s.to_string(), v);
        }
    }
    m
}

/// haplogroups of another tool: a table with a sample and a haplogroup column (Haplogrep 3:
/// SampleID, Haplogroup; quotes are removed)
fn other_table(p: &str) -> HashMap<String, String> {
    let ls = lines(p);
    let clean = |s: &str| s.trim().trim_matches('"').to_string();
    let head: Vec<String> = ls.first().map(|h| h.split('\t').map(clean).collect()).unwrap_or_default();
    let col = |names: &[&str]| head.iter().position(|h| names.iter().any(|n| h.eq_ignore_ascii_case(n)));
    let (si, hi) = match (col(&["SampleID", "Sample", "sample", "Sample_name"]), col(&["Haplogroup", "haplogroup", "Hg"])) {
        (Some(a), Some(b)) => (a, b),
        _ => die(&format!("{p}: needs a sample and a haplogroup column")),
    };
    ls.iter().skip(1).filter_map(|l| {
        let f: Vec<String> = l.split('\t').map(clean).collect();
        Some((f.get(si)?.clone(), f.get(hi)?.clone()))
    }).collect()
}

fn pct(k: usize, n: usize) -> String {
    if n == 0 {
        return "-".into();
    }
    let (lo, hi) = wilson(k as f64, n as f64);
    format!("{:.1} % ({:.1}-{:.1})", 100.0 * k as f64 / n as f64, lo * 100.0, hi * 100.0)
}

fn emit(out: &Option<String>, head: &[&str], rows: &[Vec<String>]) {
    let mut t = head.join("\t") + "\n";
    for r in rows {
        t.push_str(&r.join("\t"));
        t.push('\n');
    }
    print!("{t}");
    if let Some(p) = out {
        std::fs::write(p, &t).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        eprintln!("wrote {p}");
    }
}

fn hg_mt(v: &Value) -> String {
    v["haplogroup"]["best"]["haplogroup"].as_str().unwrap_or("").to_string()
}

fn mt(a: &[String]) {
    let dir = a.first().filter(|d| !d.starts_with("--")).unwrap_or_else(|| die("RESULT_DIR missing"));
    let res = results(dir, "mt");
    let trios: Vec<Vec<String>> = lines(&opt(a, "--trios").unwrap_or_else(|| die("--trios missing"))).iter().map(|l| l.split('\t').map(String::from).collect()).collect();
    let dev = set_of(opt(a, "--dev"));
    let base = opt(a, "--base").map(|b| results(&b, "mt"));
    let others: Vec<(String, HashMap<String, String>)> = opts(a, "--other").iter().map(|o| {
        let (n, p) = o.split_once('=').unwrap_or_else(|| die("--other NAME=FILE"));
        (n.to_string(), other_table(p))
    }).collect();
    let in_set = |s: &str, set: &str| match set {
        "dev" => dev.contains(s),
        "check" => !dev.contains(s),
        _ => true,
    };
    let sets: Vec<&str> = if dev.is_empty() { vec!["all"] } else { vec!["dev", "check", "all"] };
    let mut rows: Vec<Vec<String>> = vec![];
    let mut tools: Vec<(String, HashMap<String, String>)> = vec![("loci-wgs".into(), res.iter().map(|(k, v)| (k.clone(), hg_mt(v))).collect())];
    tools.extend(others);
    for set in &sets {
        for (tool, hg) in &tools {
            // a trio counts for the set of the child
            let pairs: Vec<(&String, &String)> = trios.iter().filter(|t| t.len() >= 3 && in_set(&t[0], set)).filter_map(|t| Some((hg.get(&t[0])?, hg.get(&t[2])?))).collect();
            let same = pairs.iter().filter(|(c, m)| c == m).count();
            let mut row = vec![set.to_string(), tool.clone(), pairs.len().to_string(), same.to_string(), pct(same, pairs.len())];
            if tool == "loci-wgs" {
                let s: Vec<&Value> = res.iter().filter(|(k, _)| in_set(k, set)).map(|(_, v)| v).collect();
                let n = |k: &str| s.iter().map(|v| v["haplogroup"][k].as_array().map(|x| x.len()).unwrap_or(0)).sum::<usize>();
                let mut sc: Vec<f64> = s.iter().map(|v| v["haplogroup"]["best"]["score"].as_f64().unwrap_or(0.0)).collect();
                sc.sort_by(f64::total_cmp);
                let med = if sc.is_empty() { 0.0 } else { sc[sc.len() / 2] };
                row.extend([s.len().to_string(), n("missing").to_string(), n("extra").to_string(), format!("{med:.4}"), format!("{:.4}", sc.first().copied().unwrap_or(0.0))]);
            } else {
                row.extend([hg.len().to_string(), "-".into(), "-".into(), "-".into(), "-".into()]);
            }
            rows.push(row);
        }
    }
    emit(&opt(a, "--out"), &["set", "tool", "mother_child_pairs", "same_haplogroup", "same_pct_ci95", "samples", "missing", "extra", "score_median", "score_min"], &rows);
    for (tool, hg) in &tools {
        for t in trios.iter().filter(|t| t.len() >= 3) {
            if let (Some(c), Some(m)) = (hg.get(&t[0]), hg.get(&t[2])) {
                if c != m {
                    eprintln!("{tool}: mother {} {m} / child {} {c}", t[2], t[0]);
                }
            }
        }
    }
    // against an earlier version: every change of a haplogroup, and of missing / extra by name
    if let Some(b) = base {
        let mut changed = 0;
        let mut mi: BTreeMap<String, i64> = BTreeMap::new();
        let mut ex: BTreeMap<String, i64> = BTreeMap::new();
        for (s, v) in &res {
            let Some(o) = b.get(s) else { continue };
            if hg_mt(v) != hg_mt(o) {
                changed += 1;
                eprintln!("haplogroup {s}: {} -> {}", hg_mt(o), hg_mt(v));
            }
            for (k, m) in [("missing", &mut mi), ("extra", &mut ex)] {
                let now: HashSet<String> = v["haplogroup"][k].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(String::from)).collect();
                let was: HashSet<String> = o["haplogroup"][k].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(String::from)).collect();
                for p in now.difference(&was) {
                    *m.entry(p.clone()).or_default() += 1;
                }
                for p in was.difference(&now) {
                    *m.entry(p.clone()).or_default() -= 1;
                }
            }
        }
        eprintln!("against base: {changed} haplogroups changed");
        for (k, m) in [("missing", mi), ("extra", ex)] {
            let mut v: Vec<(String, i64)> = m.into_iter().filter(|x| x.1 != 0).collect();
            v.sort_by(|a, b| b.1.abs().cmp(&a.1.abs()).then(a.0.cmp(&b.0)));
            eprintln!("{k} change: {}", v.iter().take(15).map(|(p, n)| format!("{p} {n:+}")).collect::<Vec<_>>().join(", "));
        }
    }
}

fn y(a: &[String]) {
    let dir = a.first().filter(|d| !d.starts_with("--")).unwrap_or_else(|| die("RESULT_DIR missing"));
    let res = results(dir, "y");
    let need = |k: &str| opt(a, k).unwrap_or_else(|| die(&format!("{k} missing")));
    let tree: Value = serde_json::from_str(&std::fs::read_to_string(need("--tree")).unwrap_or_else(|e| die(&e.to_string()))).unwrap_or_else(|e| die(&e.to_string()));
    let mut parent: HashMap<String, String> = HashMap::new();
    for (p, cs) in tree.as_object().unwrap_or_else(|| die("tree.json: not an object")) {
        for c in cs.as_array().into_iter().flatten().filter_map(|c| c.as_str()) {
            parent.insert(c.to_string(), p.clone());
        }
    }
    let path = |n: &str| {
        let mut v = vec![n.to_string()];
        let mut c = n.to_string();
        while let Some(p) = parent.get(&c) {
            v.push(p.clone());
            c = p.clone();
        }
        v
    };
    // marker name -> nodes (all lines of the list, as published)
    let mut snp2node: HashMap<String, HashSet<String>> = HashMap::new();
    for l in lines(&need("--positions")) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 2 {
            snp2node.entry(f[1].to_string()).or_default().insert(f[2].to_string());
        }
    }
    // Poznik et al. 2016, 1000Y.sample_level_haplogroup_calls: sample, population, SNP-named group, ...
    let truth: HashMap<String, String> = lines(&need("--truth")).iter().filter_map(|l| {
        let f: Vec<&str> = l.split_whitespace().collect();
        Some((f.first()?.to_string(), f.get(2)?.to_string()))
    }).collect();
    let pairs: Vec<(String, String)> = lines(&need("--pairs")).iter().filter_map(|l| {
        let mut f = l.split_whitespace();
        Some((f.next()?.to_string(), f.next()?.to_string()))
    }).collect();
    let dev = set_of(opt(a, "--dev"));
    let hg = |v: &Value| v["best"]["haplogroup"].as_str().unwrap_or("NA").to_string();
    let sets: Vec<&str> = if dev.is_empty() { vec!["all"] } else { vec!["dev", "check", "all"] };
    let mut rows = vec![];
    for set in sets {
        let in_set = |s: &str| match set {
            "dev" => dev.contains(s),
            "check" => !dev.contains(s),
            _ => true,
        };
        let (mut ok, mut shallow, mut wrong, mut unmapped, mut n) = (0, 0, 0, 0, 0);
        for (s, v) in res.iter().filter(|(s, _)| in_set(s)) {
            let Some(full) = truth.get(s) else { continue };
            n += 1;
            let snp = full.split_once('-').map(|x| x.1).unwrap_or(full);
            let Some(nodes) = snp2node.get(snp) else {
                unmapped += 1;
                continue;
            };
            let pred = hg(v);
            let pp: HashSet<String> = if pred == "NA" { HashSet::new() } else { path(&pred).into_iter().collect() };
            if nodes.iter().any(|x| pp.contains(x)) {
                ok += 1;
            } else if nodes.iter().any(|x| path(x).contains(&pred)) {
                shallow += 1;
                eprintln!("too shallow {s}: {pred}, truth {full}");
            } else {
                wrong += 1;
                eprintln!("wrong {s}: {pred}, truth {full}");
            }
        }
        let fs: Vec<(String, String)> = pairs.iter().filter(|(_, so)| in_set(so)).filter_map(|(fa, so)| Some((hg(res.get(fa)?), hg(res.get(so)?)))).collect();
        let same = fs.iter().filter(|(a, b)| a == b).count();
        let mapped = ok + shallow + wrong;
        rows.push(vec![set.to_string(), n.to_string(), unmapped.to_string(), ok.to_string(), shallow.to_string(), wrong.to_string(), pct(ok, mapped), fs.len().to_string(), same.to_string(), pct(same, fs.len())]);
    }
    emit(&opt(a, "--out"), &["set", "men_with_truth", "truth_snp_not_in_list", "consistent", "too_shallow", "wrong", "consistent_pct_ci95", "father_son_pairs", "same_haplogroup", "same_pct_ci95"], &rows);
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("mt") => mt(&a[1..]),
        Some("y") => y(&a[1..]),
        Some("--version") => println!("loci-wgs-validate {}", env!("CARGO_PKG_VERSION")),
        _ => die("which part?"),
    }
}
