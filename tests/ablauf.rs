//! The function figure docs/ablauf.html (English) and docs/ablauf.de.html (German): its schema is data (boxes, arrows from box to box). Every
//! arrow starts and ends at a box edge, crosses no other box, no two arrows overlap, every box but
//! the inputs has an arrow in, every text fits its box, and every number on the page with a
//! `data-v` source is the one in validation/results.
use serde_json::Value;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

struct B {
    id: String,
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    kind: String,
}

const PAGES: [&str; 2] = ["ablauf.html", "ablauf.de.html"];

fn page(name: &str) -> String {
    std::fs::read_to_string(format!("{ROOT}/docs/{name}")).unwrap()
}

fn data(name: &str) -> Value {
    let p = page(name);
    let a = p.find("<script type=\"application/json\" id=\"schema-data\">").unwrap();
    let a = a + p[a..].find('>').unwrap() + 1;
    let b = a + p[a..].find("</script>").unwrap();
    serde_json::from_str(&p[a..b]).unwrap()
}

/// the segment of an arrow, by the same rules as the drawing script
fn segment(a: &B, c: &B, route: &str) -> (f64, f64, f64, f64) {
    if route == "h" {
        let (lo, hi) = (a.y.max(c.y), (a.y + a.h).min(c.y + c.h));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px height", a.id, c.id);
        let y = (lo + hi) / 2.0;
        if c.x >= a.x + a.w { (a.x + a.w, y, c.x, y) } else {
            assert!(a.x >= c.x + c.w, "{} -> {}: boxes overlap horizontally", a.id, c.id);
            (a.x, y, c.x + c.w, y)
        }
    } else {
        let (lo, hi) = (a.x.max(c.x), (a.x + a.w).min(c.x + c.w));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px width", a.id, c.id);
        let x = (lo + hi) / 2.0;
        if c.y >= a.y + a.h { (x, a.y + a.h, x, c.y) } else {
            assert!(a.y >= c.y + c.h, "{} -> {}: boxes overlap vertically", a.id, c.id);
            (x, a.y, x, c.y + c.h)
        }
    }
}

/// an axis-parallel segment passes through the inside of a box (touching an edge is not)
fn crosses(s: (f64, f64, f64, f64), b: &B) -> bool {
    let (x1, x2) = (s.0.min(s.2), s.0.max(s.2));
    let (y1, y2) = (s.1.min(s.3), s.1.max(s.3));
    x2 > b.x && x1 < b.x + b.w && y2 > b.y && y1 < b.y + b.h
}

#[test]
fn schema_is_consistent() {
    let d = data(PAGES[0]);
    assert_eq!(d, data(PAGES[1]), "the two languages draw different figures");
    let boxes: Vec<B> = d["boxes"].as_array().unwrap().iter().map(|b| B {
        id: b["id"].as_str().unwrap().into(),
        x: b["x"].as_f64().unwrap(),
        y: b["y"].as_f64().unwrap(),
        w: b["w"].as_f64().unwrap(),
        h: b["h"].as_f64().unwrap(),
        kind: b["kind"].as_str().unwrap().into(),
    }).collect();
    let get = |id: &str| boxes.iter().find(|b| b.id == id).unwrap_or_else(|| panic!("no box {id}"));
    // boxes inside the picture, apart from each other, their text inside
    for (i, b) in boxes.iter().enumerate() {
        assert!(b.x >= 0.0 && b.y >= 0.0 && b.x + b.w <= 1260.0 && b.y + b.h <= 810.0, "{} outside", b.id);
        for c in &boxes[i + 1..] {
            let apart = b.x + b.w <= c.x || c.x + c.w <= b.x || b.y + b.h <= c.y || c.y + c.h <= b.y;
            assert!(apart, "{} and {} overlap", b.id, c.id);
        }
        let raw = &d["boxes"][i];
        // German and English page, same layout
        assert_eq!(raw["lines"].as_array().unwrap().len(), raw["lines_en"].as_array().unwrap().len(), "{}: lines_en", b.id);
        for (tk, lk) in [("title", "lines"), ("title_en", "lines_en")] {
            // IBM Plex Mono: 0.6 em per character; title 13 px, lines 11.5 px, 10 px padding
            let title = raw[tk].as_str().unwrap().chars().count() as f64 * 13.0 * 0.6;
            assert!(title <= b.w - 16.0, "{}: {tk} too wide", b.id);
            let lines = raw[lk].as_array().unwrap();
            for l in lines {
                assert!(l.as_str().unwrap().chars().count() as f64 * 11.5 * 0.6 <= b.w - 16.0, "{}: line too wide: {l}", b.id);
            }
            let last = if lines.is_empty() { 26.0 } else { 40.0 + (lines.len() - 1) as f64 * 17.0 + 5.0 };
            assert!(last <= b.h, "{}: text too tall", b.id);
        }
    }
    // lane labels and lines lie between boxes
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        assert!(l["label_en"].as_str().is_some(), "lane {y} without label_en");
        for b in &boxes {
            assert!(!(y - 14.0 < b.y + b.h && y + 8.0 > b.y), "lane label at {y} touches box {}", b.id);
        }
    }
    let mut segs = vec![];
    for a in d["arrows"].as_array().unwrap() {
        let (f, t) = (get(a["from"].as_str().unwrap()), get(a["to"].as_str().unwrap()));
        let s = segment(f, t, a["route"].as_str().unwrap());
        for b in &boxes {
            if b.id != f.id && b.id != t.id {
                assert!(!crosses(s, b), "arrow {} -> {} crosses box {}", f.id, t.id, b.id);
            }
        }
        for (o, (of, ot)) in &segs {
            let o: &(f64, f64, f64, f64) = o;
            let same_line = (s.0 == s.2 && o.0 == o.2 && s.0 == o.0) || (s.1 == s.3 && o.1 == o.3 && s.1 == o.1);
            if same_line {
                let (a1, a2) = if s.0 == s.2 { (s.1.min(s.3), s.1.max(s.3)) } else { (s.0.min(s.2), s.0.max(s.2)) };
                let (b1, b2) = if o.0 == o.2 { (o.1.min(o.3), o.1.max(o.3)) } else { (o.0.min(o.2), o.0.max(o.2)) };
                assert!(a2 <= b1 || b2 <= a1, "arrows {} -> {} and {of} -> {ot} overlap", f.id, t.id);
            }
        }
        segs.push((s, (f.id.clone(), t.id.clone())));
    }
    // every box but the inputs has an arrow in; every input has an arrow out
    for b in &boxes {
        let into = segs.iter().any(|(_, (_, t))| *t == b.id);
        let out = segs.iter().any(|(_, (f, _))| *f == b.id);
        if b.kind == "in" {
            assert!(out && !into, "input {} must only have arrows out", b.id);
        } else {
            assert!(into, "box {} has no arrow in", b.id);
        }
        if b.kind == "out" {
            assert!(!out, "output {} has an arrow out", b.id);
        }
    }
}

/// names in the figure that the code must have
#[test]
fn names_match_code() {
    for name in PAGES {
        names(&page(name), name == PAGES[1]);
    }
}

fn names(p: &str, de: bool) {
    let w = |d: &str, e: &str| p.contains(if de { d } else { e });
    let src = |f: &str| std::fs::read_to_string(format!("{ROOT}/src/{f}")).unwrap();
    let all = [src("main.rs"), src("mt/mod.rs"), src("y/mod.rs"), src("repeats/mod.rs"), src("pgx/mod.rs")].concat();
    for step in ["mt_reads", "mt_call", "mt_classify", "y_tree", "y_reads", "y_classify", "repeats_reads", "repeats_call", "pgx_reads", "pgx_call"] {
        assert!(all.contains(&format!("begin(\"{step}\")")), "step {step} not in the code");
        assert!(p.contains(&format!("<code>{step}</code>")), "step {step} missing on the page");
    }
    let main = src("main.rs");
    for f in ["mt.json", "mt.tsv", "mt.hsd", "y.json", "y.tsv", "repeats.json", "repeats.tsv", "pgx.json", "pgx.tsv"] {
        assert!(main.contains(&format!("{{prefix}}.{f}")), "{f} not written by src/main.rs");
        assert!(p.contains(&format!(".{f}")), "{f} missing on the page");
    }
    for f in ["json", "report.json"] {
        assert!(p.contains(&format!("<code>PREFIX.{f}</code>")), "{f} missing on the page");
    }
    assert!(src("report.rs").contains("{prefix}.report.json") && src("all.rs").contains("{}.json"));
    let files = src("data_files.tsv").lines().filter(|l| !l.starts_with('#') && !l.is_empty()).count();
    assert!(w(&format!("{files} Dateien"), &format!("{files} files")));
    assert!(src("y/mod.rs").contains("MIN_COVERED: f64 = 0.1") && w("weniger als 10 % der Marker", "fewer than 10 % of the markers"));
    assert!(src("html.rs").contains("{prefix}.html"));
    let rep = src("repeats/mod.rs");
    assert!(rep.contains("pub const FLANK: usize = 20;") && w("20 Referenzbasen", "20 reference bases"));
    assert!(rep.contains("pub const FLANK_MISMATCHES: u32 = 2;") && w("höchstens 2 Fehlpaarungen", "at most 2 mismatches"));
    assert!(rep.contains("pub const WINDOW: usize = 1000;") && w("1000 Basen um den Locus", "1000 bases around the locus"));
    let pgx = src("pgx/mod.rs");
    assert!(pgx.contains("pub const FLANK: usize = 12;") && w("je 12 Referenzbasen", "12 reference bases on each side"));
    let cat: serde_json::Value = serde_json::from_str(&src("repeats/catalog_grch38.json")).unwrap();
    assert_eq!(cat.as_array().unwrap().len(), 31);
    assert!(w("31 Loci", "31 loci"));
    for v in ["LOCI_MT_WINDOWS", "LOCI_STR_POS", "LOCI_STR_SEX", "LOCI_PGX_PHASE", "LOCI_Y_ABSENT"] {
        assert!(all.contains(v) || src("runlog.rs").contains(v), "{v} not in the code");
        assert!(p.contains(v), "{v} missing on the page");
    }
}

/// every number with a data-v source ("file:row:column", row = the leading fields joined by |) is
/// the value in validation/results
#[test]
fn numbers_from_validation() {
    let n = PAGES.map(numbers);
    assert!(n[0] >= 30 && n[0] == n[1], "numbers with a source: {n:?}");
}

fn numbers(name: &str) -> usize {
    let p = page(name);
    let mut n = 0;
    for (i, _) in p.match_indices("data-v=\"") {
        let r = &p[i + 8..];
        let src = &r[..r.find('"').unwrap()];
        let shown = &r[r.find('>').unwrap() + 1..r.find('<').unwrap()];
        let mut it = src.splitn(3, ':');
        let (file, row, col) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
        let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap();
        let head: Vec<&str> = t.lines().next().unwrap().split('\t').collect();
        let key = format!("{}\t", row.replace('|', "\t"));
        let line = t.lines().find(|l| l.starts_with(&key)).unwrap_or_else(|| panic!("{src}: no line {row}"));
        let k = head.iter().position(|h| *h == col).unwrap_or_else(|| panic!("{src}: no column {col}"));
        let want = line.split('\t').nth(k).unwrap();
        assert_eq!(shown, want, "docs/{name} shows {shown} for {src}, the file says {want}");
        n += 1;
    }
    n
}
