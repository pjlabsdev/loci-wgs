//! loci-wgs-validate: the numbers of loci-wgs (and of the original tools) against truths that do not
//! come from these tools. Every table of the paper and of a pull request comes from here.
//!
//! mt: the haplogroup is inherited from the mother unchanged, so mother and child must get the same
//!     group (1000 Genomes trios); the polymorphisms the group expects but the sample lacks
//!     ("missing") and those it does not explain ("extra") show the quality of the variant calls.
//! y:  father and son must get the same group; the deepest SNP that Poznik et al. 2016 observed in
//!     the same man (other sequence data) must lie on the path of the group.
//! repeats: a child has one allele of each repeat from the mother and one from the father (a son
//!     only the mother's on chrX); counted exactly, within one copy and with the 95 % intervals.
//! pgx: a child has one star allele of each gene from the mother and one from the father (G6PD in
//!     sons only the mother's); for DPYD and the genes reported per variant each variant is
//!     checked. Counted with the reported diplotype and with any that explains the reads equally.
//! pgx-freq: how often each star allele is called where the reads leave no choice, from samples
//!     outside the check trios; loci-wgs pgx takes these counts as prior among equal diplotypes.

use lociwgs::html::wilson;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};

const USAGE: &str = "loci-wgs-validate mt RESULT_DIR --trios TRIOS.tsv [--dev DEV.txt] [--base RESULT_DIR] [--other NAME=HAPLOGROUPS.tsv]... [--out FILE.tsv]
  loci-wgs-validate repeats RESULT_DIR --trios TRIOS.tsv [--check CHECK_TRIOS.tsv] [--other NAME=EH_JSON_DIR]... [--out FILE.tsv] [--per-locus FILE.tsv] [--units FILE.tsv]
  loci-wgs-validate pgx RESULT_DIR --trios TRIOS.tsv [--check CHECK_TRIOS.tsv] [--other Aldy=ALDY_DIR] [--out FILE.tsv] [--per-gene FILE.tsv]
  loci-wgs-validate pgx-freq RESULT_DIR [--exclude TRIOS.tsv]... [--out FILE.tsv]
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

/// repeat calls of one sample: variant -> (contig, alleles as intervals; a point when no interval)
type Calls = HashMap<String, (String, Vec<(u32, u32)>)>;

fn calls_loci(v: &Value, with_ci: bool) -> Calls {
    let mut m = Calls::new();
    for l in v["loci"].as_array().into_iter().flatten() {
        let c = l["contig"].as_str().unwrap_or("").trim_start_matches("chr").to_string();
        for x in l["variants"].as_array().into_iter().flatten() {
            let g: Vec<u32> = x["genotype"].as_array().into_iter().flatten().filter_map(|a| a.as_u64().map(|a| a as u32)).collect();
            let ci: Option<Vec<(u32, u32)>> = x["ci"].as_array().map(|c| c.iter().filter_map(|p| Some((p[0].as_u64()? as u32, p[1].as_u64()? as u32))).collect());
            let al = match ci {
                Some(c) if with_ci && c.len() == g.len() => c,
                _ => g.iter().map(|&a| (a, a)).collect(),
            };
            m.insert(x["id"].as_str().unwrap_or("").to_string(), (c.clone(), al));
        }
    }
    m
}

/// ExpansionHunter 5 output (PREFIX.json): Genotype "11/17", GenotypeConfidenceInterval "11-11/15-19"
fn calls_eh(v: &Value, with_ci: bool, contigs: &HashMap<String, String>) -> Calls {
    let mut m = Calls::new();
    for (_, l) in v["LocusResults"].as_object().into_iter().flatten() {
        for (id, x) in l["Variants"].as_object().into_iter().flatten() {
            let g: Vec<u32> = x["Genotype"].as_str().unwrap_or("").split('/').filter_map(|a| a.parse().ok()).collect();
            let ci: Vec<(u32, u32)> = x["GenotypeConfidenceInterval"].as_str().unwrap_or("").split('/').filter_map(|p| {
                let (a, b) = p.split_once('-')?;
                Some((a.parse().ok()?, b.parse().ok()?))
            }).collect();
            let al = if with_ci && ci.len() == g.len() { ci } else { g.iter().map(|&a| (a, a)).collect() };
            m.insert(id.clone(), (contigs.get(id).cloned().unwrap_or_default(), al));
        }
    }
    m
}

/// does an allele of the child fit one of the parent's (intervals overlap, `tol` copies apart)
fn fits_any(a: (u32, u32), p: &[(u32, u32)], tol: u32) -> bool {
    p.iter().any(|b| a.0 <= b.1 + tol && b.0 <= a.1 + tol)
}

/// Mendel check of one repeat; None without calls of all three
fn mendel(child: &[(u32, u32)], mother: &[(u32, u32)], father: &[(u32, u32)], contig: &str, son: bool, tol: u32) -> Option<bool> {
    if child.is_empty() || mother.is_empty() || (contig != "X" && father.is_empty()) {
        return None;
    }
    if contig == "X" && son {
        return Some(fits_any(child[0], mother, tol));
    }
    if contig == "Y" {
        return son.then(|| fits_any(child[0], father, tol));
    }
    let (a, b) = if child.len() == 1 { (child[0], child[0]) } else { (child[0], child[1]) };
    Some((fits_any(a, mother, tol) && fits_any(b, father, tol)) || (fits_any(b, mother, tol) && fits_any(a, father, tol)))
}

fn repeats(a: &[String]) {
    let dir = a.first().filter(|d| !d.starts_with("--")).unwrap_or_else(|| die("RESULT_DIR missing"));
    let read_trios = |p: &str| -> Vec<Vec<String>> { lines(p).iter().map(|l| l.split('\t').map(String::from).collect()).filter(|t: &Vec<String>| t.len() >= 4).collect() };
    let mut trios: Vec<(String, Vec<String>)> = read_trios(&opt(a, "--trios").unwrap_or_else(|| die("--trios missing"))).into_iter().map(|t| ("dev".to_string(), t)).collect();
    if let Some(c) = opt(a, "--check") {
        trios.extend(read_trios(&c).into_iter().map(|t| ("check".to_string(), t)));
    }
    let res = results(dir, "repeats");
    let contigs: HashMap<String, String> = res.values().next().map(|v| calls_loci(v, false).into_iter().map(|(k, (c, _))| (k, c)).collect()).unwrap_or_default();
    let mut tools: Vec<(String, BTreeMap<String, Value>, bool)> = vec![("loci-wgs".into(), res, false)];
    for o in opts(a, "--other") {
        let (n, d) = o.split_once('=').unwrap_or_else(|| die("--other NAME=DIR"));
        // ExpansionHunter writes PREFIX.json next to PREFIX.vcf
        let mut m = BTreeMap::new();
        for e in std::fs::read_dir(d).unwrap_or_else(|e| die(&format!("{d}: {e}"))) {
            let p = e.unwrap().path();
            let f = p.file_name().unwrap().to_string_lossy().to_string();
            if let Some(s) = f.strip_suffix(".json").filter(|s| !s.contains('.')) {
                let v: Value = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap_or_else(|e| die(&format!("{}: {e}", p.display())));
                m.insert(s.to_string(), v);
            }
        }
        tools.push((n.to_string(), m, true));
    }
    let sets: Vec<&str> = if trios.iter().any(|t| t.0 == "check") { vec!["dev", "check", "all"] } else { vec!["all"] };
    let modes: [(&str, u32, bool); 3] = [("exact", 0, false), ("within_1", 1, false), ("ci95", 0, true)];
    let mut rows = vec![];
    let mut per: BTreeMap<(String, String), (usize, usize)> = BTreeMap::new();
    for (tool, res, eh) in &tools {
        for (mode, tol, ci) in modes {
            let calls: HashMap<&String, Calls> = res.iter().map(|(s, v)| (s, if *eh { calls_eh(v, ci, &contigs) } else { calls_loci(v, ci) })).collect();
            for set in &sets {
                let (mut ok, mut n, mut nocall) = (0, 0, 0);
                for (_, t) in trios.iter().filter(|t| *set == "all" || t.0 == *set) {
                    let (Some(c), Some(f), Some(m)) = (calls.get(&t[0]), calls.get(&t[1]), calls.get(&t[2])) else { continue };
                    let son = t[3] == "1";
                    for (id, (contig, g)) in c {
                        let e = vec![];
                        let r = mendel(g, m.get(id).map(|x| &x.1).unwrap_or(&e), f.get(id).map(|x| &x.1).unwrap_or(&e), contig, son, tol);
                        match r {
                            None => nocall += 1,
                            Some(b) => {
                                n += 1;
                                ok += b as usize;
                                if *set == "all" && mode == "exact" {
                                    let x = per.entry((id.clone(), tool.clone())).or_default();
                                    x.0 += b as usize;
                                    x.1 += 1;
                                }
                            }
                        }
                    }
                }
                rows.push(vec![set.to_string(), tool.clone(), mode.to_string(), n.to_string(), ok.to_string(), pct(ok, n), nocall.to_string()]);
            }
        }
    }
    emit(&opt(a, "--out"), &["set", "tool", "mode", "genotypes", "consistent", "consistent_pct_ci95", "no_call"], &rows);
    if let Some(p) = opt(a, "--units") {
        // RFC1: carriers of each unit, and how often a unit of the child is in a parent
        let units = |s: &str| -> Option<HashSet<String>> { tools[0].1.get(s)?["loci"].as_array()?.iter().find(|l| l["id"] == "RFC1")?["variants"][0]["motifs"].as_object().map(|m| m.keys().cloned().collect()) };
        let all: Vec<HashSet<String>> = tools[0].1.keys().filter_map(|s| units(s)).collect();
        let mut m: BTreeMap<String, [usize; 3]> = BTreeMap::new();
        for u in all.iter().flatten() {
            m.entry(u.clone()).or_default()[0] += 1;
        }
        for (_, t) in &trios {
            let (Some(c), Some(f), Some(mo)) = (units(&t[0]), units(&t[1]), units(&t[2])) else { continue };
            for u in &c {
                let e = m.entry(u.clone()).or_default();
                e[1] += 1;
                e[2] += (f.contains(u) || mo.contains(u)) as usize;
            }
        }
        let bad = |s: &HashSet<String>| s.iter().any(|u| lociwgs::repeats::RFC1_PATHOGENIC.contains(&u.as_str()));
        let mut t = String::from("unit\tpathogenic\tsamples\tcarriers\tchildren\tin_a_parent\n");
        for (u, [n, c, p]) in &m {
            t.push_str(&format!("{u}\t{}\t{}\t{n}\t{c}\t{p}\n", if lociwgs::repeats::RFC1_PATHOGENIC.contains(&u.as_str()) { "yes" } else { "no" }, all.len()));
        }
        t.push_str(&format!("any_pathogenic\tyes\t{}\t{}\t\t\n", all.len(), all.iter().filter(|s| bad(s)).count()));
        std::fs::write(&p, t).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        eprintln!("wrote {p}");
    }
    if let Some(p) = opt(a, "--per-locus") {
        let mut t = String::from("variant\ttool\tgenotypes\tconsistent\tinconsistent\n");
        for ((id, tool), (ok, n)) in &per {
            t.push_str(&format!("{id}\t{tool}\t{n}\t{ok}\t{}\n", n - ok));
        }
        std::fs::write(&p, t).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        eprintln!("wrote {p}");
    }
}

/// a gene call: diplotypes (best first, then those that explain the reads equally), or the
/// variants with their copies for genes reported per variant
enum Pgx {
    Dip(Vec<[String; 2]>),
    Combo(BTreeMap<String, u8>),
}

/// sample -> gene -> call
type PgxSet = BTreeMap<String, BTreeMap<String, Pgx>>;

fn pgx_calls(v: &Value) -> BTreeMap<String, Pgx> {
    let mut m = BTreeMap::new();
    for g in v["genes"].as_array().into_iter().flatten() {
        let name = g["gene"].as_str().unwrap_or("").to_string();
        let d = |x: &Value| -> [String; 2] { [x[0].as_str().unwrap_or("").to_string(), x[1].as_str().unwrap_or("").to_string()] };
        let dip = d(&g["diplotype"]);
        // too few reads: no call
        if dip[0] == lociwgs::pgx::UNKNOWN {
            continue;
        }
        if g["combination"].as_bool() == Some(true) {
            let split = |s: &str| -> Vec<String> { s.split(" + ").filter(|x| *x != "Reference" && !x.is_empty()).map(String::from).collect() };
            let hom = split(&dip[0]);
            let mut c = BTreeMap::new();
            for a in split(&dip[1]) {
                let n = if hom.contains(&a) { 2 } else { 1 };
                c.insert(a, n);
            }
            m.insert(name, Pgx::Combo(c));
        } else {
            let mut all = vec![dip];
            all.extend(g["equal"].as_array().into_iter().flatten().map(d));
            m.insert(name, Pgx::Dip(all));
        }
    }
    m
}

/// Aldy: one file per sample and gene (S.GENE.aldy), first solution line `#Solution 1: *1, *2`
fn aldy_calls(dir: &str) -> PgxSet {
    let mut m: PgxSet = BTreeMap::new();
    for e in std::fs::read_dir(dir).unwrap_or_else(|e| die(&format!("{dir}: {e}"))) {
        let p = e.unwrap().path();
        let f = p.file_name().unwrap().to_string_lossy().to_string();
        let Some(stem) = f.strip_suffix(".aldy") else { continue };
        let Some((s, gene)) = stem.rsplit_once('.') else { continue };
        let t = std::fs::read_to_string(&p).unwrap_or_default();
        if let Some(l) = t.lines().find(|l| l.starts_with("#Solution")) {
            let sol = l.split_once(':').map(|x| x.1).unwrap_or("");
            let al: Vec<String> = sol.split([',', '/']).map(|x| x.trim().split('.').next().unwrap_or("").to_string()).filter(|x| !x.is_empty()).collect();
            if al.len() >= 2 {
                m.entry(s.to_string()).or_default().insert(gene.to_ascii_uppercase(), Pgx::Dip(vec![[al[0].clone(), al[1].clone()]]));
            }
        }
    }
    m
}

/// the same calls without copies and tandem partners: *2x2 is *2, *36+*10 is *10
fn plain_alleles(p: &Pgx) -> Pgx {
    let f = |a: &String| -> String {
        let a = a.rsplit('+').next().unwrap_or("").trim();
        a.rsplit_once('x').filter(|x| x.1.parse::<u32>().is_ok()).map(|x| x.0).unwrap_or(a).to_string()
    };
    match p {
        Pgx::Dip(v) => Pgx::Dip(v.iter().map(|d| [f(&d[0]), f(&d[1])]).collect()),
        Pgx::Combo(c) => Pgx::Combo(c.clone()),
    }
}

/// Mendel check of one gene; `any`: with the diplotypes that explain the reads equally
fn pgx_mendel(c: &Pgx, m: &Pgx, f: &Pgx, son_x: bool, any: bool) -> Option<bool> {
    match (c, m, f) {
        (Pgx::Dip(c), Pgx::Dip(m), Pgx::Dip(f)) => {
            let take = |v: &Vec<[String; 2]>| -> HashSet<String> { v.iter().take(if any { v.len() } else { 1 }).flat_map(|d| d.iter().cloned()).collect() };
            let (ms, fs) = (take(m), take(f));
            let fits = |d: &[String; 2]| if son_x { ms.contains(&d[0]) || ms.contains(&d[1]) } else { (ms.contains(&d[0]) && fs.contains(&d[1])) || (ms.contains(&d[1]) && fs.contains(&d[0])) };
            Some(c.iter().take(if any { c.len() } else { 1 }).any(fits))
        }
        (Pgx::Combo(c), Pgx::Combo(m), Pgx::Combo(f)) => {
            let keys: HashSet<&String> = c.keys().chain(m.keys()).chain(f.keys()).collect();
            let from = |n: u8| -> Vec<u8> { match n { 0 => vec![0], 1 => vec![0, 1], _ => vec![1] } };
            Some(keys.iter().all(|k| {
                let (x, y, z) = (*c.get(*k).unwrap_or(&0), *m.get(*k).unwrap_or(&0), *f.get(*k).unwrap_or(&0));
                from(y).iter().any(|a| from(z).iter().any(|b| a + b == x))
            }))
        }
        _ => None,
    }
}

fn pgx(a: &[String]) {
    let dir = a.first().filter(|d| !d.starts_with("--")).unwrap_or_else(|| die("RESULT_DIR missing"));
    let read_trios = |p: &str| -> Vec<Vec<String>> { lines(p).iter().map(|l| l.split('\t').map(String::from).collect()).filter(|t: &Vec<String>| t.len() >= 4).collect() };
    let mut trios: Vec<(String, Vec<String>)> = read_trios(&opt(a, "--trios").unwrap_or_else(|| die("--trios missing"))).into_iter().map(|t| ("dev".to_string(), t)).collect();
    if let Some(c) = opt(a, "--check") {
        trios.extend(read_trios(&c).into_iter().map(|t| ("check".to_string(), t)));
    }
    let mut tools: Vec<(String, PgxSet)> = vec![("loci-wgs".into(), results(dir, "pgx").iter().map(|(s, v)| (s.clone(), pgx_calls(v))).collect())];
    for o in opts(a, "--other") {
        let (n, d) = o.split_once('=').unwrap_or_else(|| die("--other NAME=DIR"));
        tools.push((n.to_string(), aldy_calls(d)));
    }
    let sets: Vec<&str> = if trios.iter().any(|t| t.0 == "check") { vec!["dev", "check", "all"] } else { vec!["all"] };
    let mut rows = vec![];
    let mut per: BTreeMap<(String, String), (usize, usize, usize)> = BTreeMap::new();
    for (tool, res) in &tools {
        for set in &sets {
            let (mut ok, mut okany, mut okplain, mut n) = (0, 0, 0, 0);
            for (_, t) in trios.iter().filter(|t| *set == "all" || t.0 == *set) {
                let (Some(c), Some(f), Some(m)) = (res.get(&t[0]), res.get(&t[1]), res.get(&t[2])) else { continue };
                for (gene, cc) in c {
                    let (Some(mm), Some(ff)) = (m.get(gene), f.get(gene)) else { continue };
                    let son_x = gene == "G6PD" && t[3] == "1";
                    let (Some(x), Some(y)) = (pgx_mendel(cc, mm, ff, son_x, false), pgx_mendel(cc, mm, ff, son_x, true)) else { continue };
                    n += 1;
                    ok += x as usize;
                    okany += y as usize;
                    okplain += (pgx_mendel(&plain_alleles(cc), &plain_alleles(mm), &plain_alleles(ff), son_x, false) == Some(true)) as usize;
                    if *set == "all" {
                        let e = per.entry((gene.clone(), tool.clone())).or_default();
                        e.0 += 1;
                        e.1 += x as usize;
                        e.2 += y as usize;
                    }
                }
            }
            rows.push(vec![set.to_string(), tool.clone(), n.to_string(), ok.to_string(), pct(ok, n), okany.to_string(), pct(okany, n), okplain.to_string()]);
        }
    }
    emit(&opt(a, "--out"), &["set", "tool", "gene_calls", "consistent", "consistent_pct_ci95", "consistent_with_equal", "with_equal_pct_ci95", "consistent_alleles"], &rows);
    if let Some(p) = opt(a, "--per-gene") {
        let mut t = String::from("gene\ttool\tcalls\tconsistent\tconsistent_with_equal\n");
        for ((g, tool), (n, ok, any)) in &per {
            t.push_str(&format!("{g}\t{tool}\t{n}\t{ok}\t{any}\n"));
        }
        std::fs::write(&p, t).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        eprintln!("wrote {p}");
    }
}

/// star-allele counts for the prior among diplotypes that explain the reads equally: every
/// diplotype call without an equal one, from the samples that are in none of the EXCLUDE trios
fn pgx_freq(a: &[String]) {
    let dir = a.first().filter(|d| !d.starts_with("--")).unwrap_or_else(|| die("RESULT_DIR missing"));
    let skip: HashSet<String> = opts(a, "--exclude").iter().flat_map(|p| lines(p)).flat_map(|l| l.split('\t').take(3).map(String::from).collect::<Vec<_>>()).collect();
    let mut n: BTreeMap<(String, String), usize> = BTreeMap::new();
    let mut samples = 0;
    for (s, v) in results(dir, "pgx") {
        if skip.contains(&s) {
            continue;
        }
        samples += 1;
        for (gene, c) in pgx_calls(&v) {
            if let Pgx::Dip(d) = plain_alleles(&c) {
                if d.len() == 1 {
                    for x in &d[0] {
                        *n.entry((gene.clone(), x.clone())).or_default() += 1;
                    }
                }
            }
        }
    }
    let mut t = format!("# star alleles in {samples} samples of 1000 Genomes 30x (loci-wgs-validate pgx-freq), calls without an equal diplotype\ngene\tallele\tcount\n");
    for ((g, x), c) in &n {
        t.push_str(&format!("{g}\t{x}\t{c}\n"));
    }
    match opt(a, "--out") {
        Some(p) => {
            std::fs::write(&p, t).unwrap_or_else(|e| die(&format!("{p}: {e}")));
            eprintln!("wrote {p} ({samples} samples)");
        }
        None => print!("{t}"),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("mt") => mt(&a[1..]),
        Some("y") => y(&a[1..]),
        Some("repeats") => repeats(&a[1..]),
        Some("pgx") => pgx(&a[1..]),
        Some("pgx-freq") => pgx_freq(&a[1..]),
        Some("--version") => println!("loci-wgs-validate {}", env!("CARGO_PKG_VERSION")),
        _ => die("which part?"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expansionhunter_json_and_mendel() {
        let v: Value = serde_json::from_str(r#"{"LocusResults":{"HTT":{"Variants":{"HTT":{"Genotype":"17/19","GenotypeConfidenceInterval":"17-17/18-21"}}},"AR":{"Variants":{"AR":{"Genotype":"21","GenotypeConfidenceInterval":"21-21"}}}}}"#).unwrap();
        let contigs: HashMap<String, String> = [("HTT".to_string(), "4".to_string()), ("AR".to_string(), "X".to_string())].into();
        let c = calls_eh(&v, true, &contigs);
        assert_eq!(c["HTT"], ("4".to_string(), vec![(17, 17), (18, 21)]));
        assert_eq!(calls_eh(&v, false, &contigs)["HTT"].1, vec![(17, 17), (19, 19)]);
        // child 17/20: 17 from the mother, 20 within the father's interval 18-21
        assert_eq!(mendel(&[(17, 17), (20, 20)], &[(17, 17), (15, 15)], &[(18, 21), (22, 22)], "4", false, 0), Some(true));
        assert_eq!(mendel(&[(17, 17), (20, 20)], &[(17, 17), (15, 15)], &[(19, 19), (22, 22)], "4", false, 0), Some(false));
        assert_eq!(mendel(&[(17, 17), (20, 20)], &[(17, 17), (15, 15)], &[(19, 19), (22, 22)], "4", false, 1), Some(true));
        // a son's chrX allele comes from the mother
        assert_eq!(mendel(&[(21, 21)], &[(21, 21), (23, 23)], &[(30, 30)], "X", true, 0), Some(true));
    }
}
