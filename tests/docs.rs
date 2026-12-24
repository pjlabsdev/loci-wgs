//! The manual: every link resolves and every command has its section.

#[test]
fn links_resolve_and_commands_documented() {
    let dir = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/docs"));
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.extension().is_some_and(|x| x == "md") {
            let t = std::fs::read_to_string(&p).unwrap();
            for (i, _) in t.match_indices("](") {
                let rest = &t[i + 2..];
                let target = &rest[..rest.find(')').unwrap()];
                if target.starts_with("http") || target.starts_with('#') {
                    continue;
                }
                let file = target.split('#').next().unwrap();
                assert!(dir.join(file).is_file(), "{}: link to missing {target}", p.display());
            }
        }
    }
    // Windows checks the files out with CRLF line ends
    let cmds = std::fs::read_to_string(dir.join("befehle.md")).unwrap().replace("\r\n", "\n");
    for c in ["setup", "all", "mt", "y", "repeats", "pgx", "report", "html", "diag", "mcp"] {
        assert!(cmds.contains(&format!("## loci-wgs {c}\n")), "command {c} without section in docs/befehle.md");
    }
}
