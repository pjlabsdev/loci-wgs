//! loci-wgs command line.

use lociwgs::{mt, pileup::Filters, y};

const USAGE: &str = "loci-wgs mt INPUT.bam|INPUT.cram TREE_DIR OUTPREFIX [--ref REF.fa] [--min-mapq N] [--min-baseq N]\n  loci-wgs y INPUT.bam|INPUT.cram TREE.json POSITIONS.txt OUTPREFIX [--ref REF.fa] [--min-mapq N] [--min-baseq N]";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(|s| s.as_str()) {
        Some("--version") | Some("-V") => println!("loci-wgs {}", env!("CARGO_PKG_VERSION")),
        Some("mt") => run_mt(&args[1..]),
        Some("y") => run_y(&args[1..]),
        _ => {
            eprintln!("loci-wgs {}\nusage:\n  {USAGE}", env!("CARGO_PKG_VERSION"));
            std::process::exit(1);
        }
    }
}

fn opt(args: &[String], key: &str) -> Option<String> {
    args.iter().position(|a| a == key).and_then(|i| args.get(i + 1)).cloned()
}

fn positional(args: &[String]) -> Vec<&String> {
        let mut v = Vec::new();
        let mut i = 0;
        while i < args.len() {
            if args[i].starts_with("--") || args[i] == "-t" {
                i += 2;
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

fn run_y(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 4 {
        eprintln!("usage: {USAGE}");
        std::process::exit(1);
    }
    let reference = opt(args, "--ref");
    let t0 = std::time::Instant::now();
    let tree = y::YTree::load(pos[1], pos[2]).unwrap_or_else(|e| {
        eprintln!("error: {e}");
        std::process::exit(1)
    });
    match y::run(pos[0], reference.as_deref(), &tree, &filters(args), &Default::default(), threads(args)) {
        Ok(r) => {
            let prefix = pos[3];
            let name = std::path::Path::new(prefix).file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
            let _ = std::fs::write(format!("{prefix}.y.json"), serde_json::to_string_pretty(&r).unwrap());
            let (hg, sc) = r.best.as_ref().map(|b| (b.haplogroup.clone(), b.score)).unwrap_or(("NA".into(), 0.0));
            let tsv = format!("sample\thaplogroup\tscore\tmarkers_covered\tderived\tancestral\tconflicts_on_path\n{name}\t{hg}\t{sc:.4}\t{}\t{}\t{}\t{}\n", r.markers_covered, r.markers_derived, r.markers_ancestral, r.path_conflicts.len());
            let _ = std::fs::write(format!("{prefix}.y.tsv"), tsv);
            eprintln!("{name}: Y haplogroup {hg} (score {sc:.3}), {} markers covered, {:.1} s", r.markers_covered, t0.elapsed().as_secs_f64());
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}

fn run_mt(args: &[String]) {
    let pos = positional(args);
    if pos.len() < 3 {
        eprintln!("usage: {USAGE}");
        std::process::exit(1);
    }
    let reference = opt(args, "--ref");
    let filters = filters(args);
    let o = mt::Options { input: pos[0], reference: reference.as_deref(), tree_dir: pos[1], filters, call: Default::default(), threads: threads(args) };
    let t0 = std::time::Instant::now();
    match mt::run(&o) {
        Ok(r) => {
            let prefix = pos[2];
            let js = serde_json::to_string_pretty(&r).unwrap();
            if let Err(e) = std::fs::write(format!("{prefix}.mt.json"), js) {
                eprintln!("error: {prefix}.mt.json: {e}");
                std::process::exit(1);
            }
            let mut tsv = String::from("sample\thaplogroup\tscore\tmean_depth\tnot_covered\tmissing\textra\n");
            let name = std::path::Path::new(prefix).file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
            tsv += &format!("{}\t{}\t{:.4}\t{:.0}\t{}\t{}\t{}\n", name, r.haplogroup.best.haplogroup, r.haplogroup.best.score, r.mean_depth, r.not_covered, r.haplogroup.missing.join(" "), r.haplogroup.extra.join(" "));
            let _ = std::fs::write(format!("{prefix}.mt.tsv"), tsv);
            // the profile in Haplogrep's hsd format, to classify the same calls with Haplogrep 3
            let _ = std::fs::write(format!("{prefix}.mt.hsd"), format!("{name}\t1-16569\t?\t{}\n", r.profile.join("\t")));
            eprintln!("{}: mt haplogroup {} (score {:.3}), mean depth {:.0}, {} variants, {:.1} s", name, r.haplogroup.best.haplogroup, r.haplogroup.best.score, r.mean_depth, r.variants.len(), t0.elapsed().as_secs_f64());
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}
