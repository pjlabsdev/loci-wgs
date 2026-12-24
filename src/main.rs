//! loci-wgs command line.

use lociwgs::errors::{fail, install_panic_hook};
use lociwgs::{mt, pileup::Filters, runlog, y};
use serde_json::json;

const USAGE: &str = "loci-wgs setup DATA_DIR [--check]
  loci-wgs all INPUT.bam|INPUT.cram OUTPREFIX --ref REF.fa --data DATA_DIR [--sex male|female] [--parts mt,y,repeats,pgx] [-t N]
  loci-wgs mt INPUT.bam|INPUT.cram TREE_DIR OUTPREFIX [--ref REF.fa] [-t N] [--min-mapq N] [--min-baseq N]
  loci-wgs y INPUT.bam|INPUT.cram TREE.json POSITIONS.txt OUTPREFIX [--ref REF.fa] [-t N] [--min-mapq N] [--min-baseq N]
  loci-wgs repeats INPUT.bam|INPUT.cram OUTPREFIX --ref REF.fa [--catalog CATALOG.json] [--sex male|female] [-t N]
  loci-wgs pgx INPUT.bam|INPUT.cram DEFS_DIR OUTPREFIX --ref REF.fa [--genes CYP2C19,CYP2C9] [-t N]
  loci-wgs report PREFIX [--text de|en]
  loci-wgs html PREFIX
  loci-wgs diag PREFIX
  loci-wgs mcp   (MCP server on stdio)";

fn main() {
    install_panic_hook();
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(|s| s.as_str()) {
        Some("--version") | Some("-V") => println!("loci-wgs {}", env!("CARGO_PKG_VERSION")),
        Some("setup") => lociwgs::setup::run(&args[1..]),
        Some("all") => lociwgs::all::run(&args[1..]),
        Some("report") => lociwgs::report::run(&args[1..]),
        Some("mt") => run_mt(&args[1..]),
        Some("y") => run_y(&args[1..]),
        Some("repeats") => run_repeats(&args[1..]),
        Some("pgx") => run_pgx(&args[1..]),
        Some("html") => lociwgs::html::run(&args[1..]),
        Some("diag") => runlog::diag(&args[1..]),
        Some("mcp") => lociwgs::mcp::run(),
        _ => {
            eprintln!("loci-wgs {}\nusage:\n  {USAGE}", env!("CARGO_PKG_VERSION"));
            std::process::exit(2);
        }
    }
}

fn opt(args: &[String], key: &str) -> Option<String> {
    args.iter().position(|a| a == key).and_then(|i| args.get(i + 1)).cloned()
}

const VALUED: &[&str] = &["--genes", "--catalog", "--sex", "--ref", "-t", "--threads", "--min-mapq", "--min-baseq", "--trace"];

fn positional(args: &[String]) -> Vec<&String> {
    let mut v = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if VALUED.contains(&args[i].as_str()) {
            i += 2;
        } else if args[i].starts_with("--") {
            fail("LO-E001", &format!("unknown option {}\nusage:\n  {USAGE}", args[i]));
        } else {
            v.push(&args[i]);
            i += 1;
        }
    }
    v
}

fn threads(args: &[String]) -> usize {
    opt(args, "-t").or_else(|| opt(args, "--threads")).and_then(|s| s.parse().ok()).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
}

fn filters(args: &[String]) -> Filters {
    Filters {
        min_mapq: opt(args, "--min-mapq").and_then(|s| s.parse().ok()).unwrap_or(20),
        min_baseq: opt(args, "--min-baseq").and_then(|s| s.parse().ok()).unwrap_or(20),
    }
}

/// open the run log next to the results and write its header
fn start_log(prefix: &str, mode: &str, args: &[String], params: serde_json::Value, inputs: &[&str], reference: Option<&str>) {
    // one log per part, so that mt and y can share the prefix
    if let Err(e) = runlog::start(&format!("{prefix}.{mode}")) {
        fail("LO-E020", &format!("{prefix}.{mode}.log.jsonl: {e}"));
    }
    let trace: Vec<String> = opt(args, "--trace").or_else(|| std::env::var("LOCI_TRACE").ok()).map(|s| s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()).unwrap_or_default();
    runlog::set_trace(trace);
    let mut all = vec![format!("loci-wgs {mode}")];
    all.extend(args.iter().cloned());
    runlog::header(mode, &all, params, inputs.iter().map(|p| runlog::file_info(p)).collect(), reference.map(runlog::file_info).unwrap_or(json!(null)));
}

fn write(path: &str, text: &str) -> String {
    if let Err(e) = std::fs::write(path, text) {
        fail("LO-E020", &format!("{path}: {e}"));
    }
    path.to_string()
}

/// the result page with both parts as far as they exist; a failure costs the page, not the result
fn page(prefix: &str, out: &mut Vec<String>) {
    if std::env::var("LOCI_PAGE").is_ok_and(|v| v == "0") {
        return;
    }
    match lociwgs::html::write(prefix) {
        Ok(p) => out.push(p),
        Err(e) => runlog::warn("html", &e),
    }
}

fn sample_name(prefix: &str) -> String {
    std::path::Path::new(prefix).file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default()
}

fn run_y(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 4 {
        fail("LO-E001", &format!("usage:\n  {USAGE}"));
    }
    let (input, tree_json, positions, prefix) = (pos[0].as_str(), pos[1].as_str(), pos[2].as_str(), pos[3].as_str());
    let reference = opt(args, "--ref");
    let (f, t) = (filters(args), threads(args));
    let par = y::YParams::default();
    start_log(prefix, "y", args, json!({"threads": t, "min_mapq": f.min_mapq, "min_baseq": f.min_baseq, "min_reads": par.min_reads, "min_fraction": par.min_fraction}), &[input, tree_json, positions], reference.as_deref());
    let step = runlog::begin("y_tree");
    let tree = y::YTree::load(tree_json, positions).unwrap_or_else(|e| fail("LO-E030", &e));
    step.end(json!({"nodes": tree.names.len(), "markers": tree.markers.len()}));
    let r = y::run(input, reference.as_deref(), &tree, &f, &par, t).unwrap_or_else(|(c, m)| fail(c, &m));
    let name = sample_name(prefix);
    let (hg, sc) = r.best.as_ref().map(|b| (b.haplogroup.clone(), b.score)).unwrap_or(("NA".into(), 0.0));
    let mut out = vec![write(&format!("{prefix}.y.json"), &serde_json::to_string_pretty(&r).unwrap())];
    let tsv = format!(
        "sample\thaplogroup\tscore\tmarkers_covered\tderived\tancestral\tconflicts_on_path\n{name}\t{hg}\t{sc:.4}\t{}\t{}\t{}\t{}\n",
        r.markers_covered,
        r.markers_derived,
        r.markers_ancestral,
        r.path_conflicts.len()
    );
    out.push(write(&format!("{prefix}.y.tsv"), &tsv));
    page(prefix, &mut out);
    eprintln!("{name}: Y haplogroup {hg} (score {sc:.3}), {} markers covered, {:.1} s", r.markers_covered, runlog::secs());
    runlog::finish(true, out);
}

fn run_repeats(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 2 {
        fail("LO-E001", &format!("usage:\n  {USAGE}"));
    }
    let (input, prefix) = (pos[0].as_str(), pos[1].as_str());
    let reference = opt(args, "--ref").unwrap_or_else(|| fail("LO-E017", "the repeats need the reference FASTA (--ref) for the flanks"));
    let sex = opt(args, "--sex");
    if sex.as_deref().is_some_and(|s| s != "male" && s != "female") {
        fail("LO-E001", "--sex is male or female");
    }
    let catalog = opt(args, "--catalog");
    let t = threads(args);
    let mut inputs = vec![input];
    if let Some(c) = catalog.as_deref() {
        inputs.push(c);
    }
    start_log(prefix, "repeats", args, json!({"threads": t, "sex": sex.clone().unwrap_or("from the depth of chrX".into()), "flank": lociwgs::repeats::FLANK, "flank_mismatches": lociwgs::repeats::FLANK_MISMATCHES, "window": lociwgs::repeats::WINDOW}), &inputs, Some(&reference));
    let o = lociwgs::repeats::Options { input, reference: &reference, catalog: catalog.as_deref(), sex: sex.as_deref(), threads: t };
    let r = lociwgs::repeats::run(&o).unwrap_or_else(|(c, m)| fail(c, &m));
    let name = sample_name(prefix);
    let mut out = vec![write(&format!("{prefix}.repeats.json"), &serde_json::to_string_pretty(&r).unwrap())];
    let mut tsv = String::from("sample\tlocus\tvariant\tunit\treference_copies\tgenotype\tevidence\tspanning_reads\tflanking_reads\tin_repeat_reads\n");
    for l in &r.loci {
        for v in &l.variants {
            let g = if v.genotype.is_empty() { "NA".to_string() } else { v.genotype.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("/") };
            tsv.push_str(&format!("{name}\t{}\t{}\t{}\t{}\t{g}\t{}\t{}\t{}\t{}\n", l.id, v.id, v.unit, v.reference_copies, v.evidence, v.reads.spanning, v.reads.flanking, v.reads.in_repeat));
        }
    }
    out.push(write(&format!("{prefix}.repeats.tsv"), &tsv));
    page(prefix, &mut out);
    eprintln!("{name}: {} repeat loci, sex {} ({}), {:.1} s", r.loci.len(), r.sex, r.sex_from, runlog::secs());
    runlog::finish(true, out);
}

fn run_pgx(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 3 {
        fail("LO-E001", &format!("usage:\n  {USAGE}"));
    }
    let (input, defs, prefix) = (pos[0].as_str(), pos[1].as_str(), pos[2].as_str());
    let reference = opt(args, "--ref").unwrap_or_else(|| fail("LO-E017", "the pharmacogenes need the reference FASTA (--ref) around each position"));
    let genes: Option<Vec<String>> = opt(args, "--genes").map(|g| g.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect());
    let t = threads(args);
    start_log(prefix, "pgx", args, json!({"threads": t, "genes": genes.clone().map(|g| g.join(",")).unwrap_or("all in DEFS_DIR".into()), "flank": lociwgs::pgx::FLANK, "min_mapq": lociwgs::pgx::MIN_MAPQ, "read_error": lociwgs::pgx::READ_ERROR}), &[input], Some(&reference));
    let o = lociwgs::pgx::Options { input, reference: &reference, defs, genes, threads: t };
    let r = lociwgs::pgx::run(&o).unwrap_or_else(|(c, m)| fail(c, &m));
    let name = sample_name(prefix);
    let mut out = vec![write(&format!("{prefix}.pgx.json"), &serde_json::to_string_pretty(&r).unwrap())];
    let mut tsv = String::from("sample\tgene\tdiplotype\tlod\tequal_diplotypes\tunexplained\tlow_coverage_positions\n");
    for g in &r.genes {
        tsv.push_str(&format!("{name}\t{}\t{}\t{:.1}\t{}\t{}\t{}\n", g.gene, g.diplotype.join("/"), g.lod, g.equal.iter().map(|d| d.join("/")).collect::<Vec<_>>().join(","), g.unexplained.join(","), g.low_coverage.len()));
    }
    out.push(write(&format!("{prefix}.pgx.tsv"), &tsv));
    page(prefix, &mut out);
    eprintln!("{name}: {} pharmacogenes, {:.1} s", r.genes.len(), runlog::secs());
    runlog::finish(true, out);
}

fn run_mt(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 3 {
        fail("LO-E001", &format!("usage:\n  {USAGE}"));
    }
    let (input, tree_dir, prefix) = (pos[0].as_str(), pos[1].as_str(), pos[2].as_str());
    let reference = opt(args, "--ref");
    let o = mt::Options { input, reference: reference.as_deref(), tree_dir, filters: filters(args), call: Default::default(), threads: threads(args) };
    let c = &o.call;
    start_log(
        prefix,
        "mt",
        args,
        json!({"threads": o.threads, "min_mapq": o.filters.min_mapq, "min_baseq": o.filters.min_baseq, "min_depth": c.min_depth, "profile_level": c.profile_level, "het_level": c.het_level, "het_min_strand": c.het_min_strand}),
        &[input],
        reference.as_deref(),
    );
    let r = mt::run(&o).unwrap_or_else(|(c, m)| fail(c, &m));
    let name = sample_name(prefix);
    let mut out = vec![write(&format!("{prefix}.mt.json"), &serde_json::to_string_pretty(&r).unwrap())];
    let h = &r.haplogroup;
    let tsv = format!(
        "sample\thaplogroup\tscore\tmean_depth\tnot_covered\tmissing\textra\n{}\t{}\t{:.4}\t{:.0}\t{}\t{}\t{}\n",
        name,
        h.best.haplogroup,
        h.best.score,
        r.mean_depth,
        r.not_covered,
        h.missing.join(" "),
        h.extra.join(" ")
    );
    out.push(write(&format!("{prefix}.mt.tsv"), &tsv));
    // the profile in Haplogrep's hsd format, to classify the same calls with Haplogrep 3
    out.push(write(&format!("{prefix}.mt.hsd"), &format!("{name}\t1-16569\t?\t{}\n", r.profile.join("\t"))));
    page(prefix, &mut out);
    eprintln!("{name}: mt haplogroup {} (score {:.3}), mean depth {:.0}, {} variants, {:.1} s", h.best.haplogroup, h.best.score, r.mean_depth, r.variants.len(), runlog::secs());
    runlog::finish(true, out);
}
