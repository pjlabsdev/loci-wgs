//! `loci-wgs all`: wrong call, missing data, and a run in which one part fails while the others
//! are reported.

mod common;
use serde_json::Value;
use std::path::Path;

fn run(args: &[&str]) -> (i32, String) {
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_loci-wgs")).args(args).env_remove("LOCI_DATA").output().unwrap();
    (o.status.code().unwrap(), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn json(p: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// the mtDNA as reference genome, with its index
fn reference(d: &Path) -> String {
    let r = String::from_utf8(common::rcrs()).unwrap();
    let p = d.join("ref.fa");
    std::fs::write(&p, format!(">chrM\n{r}\n")).unwrap();
    std::fs::write(d.join("ref.fa.fai"), format!("chrM\t{0}\t6\t{0}\t{1}\n", r.len(), r.len() + 1)).unwrap();
    p.to_string_lossy().into_owned()
}

#[test]
fn a_failed_part_leaves_the_others() {
    let d = common::tmp("all");
    let (bam, tree) = common::sample(&d);
    let (bam, reference) = (bam.to_string_lossy().into_owned(), reference(&d));
    let data = d.join("data");
    let prefix = d.join("S").to_string_lossy().into_owned();
    let dir = data.to_string_lossy().into_owned();

    assert_eq!(run(&["all", &bam]).0, 2);
    let (code, err) = run(&["all", &bam, &prefix, "--ref", &reference, "--data", &dir]);
    assert_eq!(code, 1);
    assert!(err.contains("LO-E034"), "{err}");
    assert_eq!(run(&["setup", &dir, "--check"]).0, 10);

    // the small tree stands in for the downloaded one: the folder check reads the sizes setup noted
    std::fs::create_dir_all(data.join("mt")).unwrap();
    std::fs::create_dir_all(data.join("y")).unwrap();
    for e in std::fs::read_dir(&tree).unwrap() {
        let p = e.unwrap().path();
        std::fs::copy(&p, data.join("mt").join(p.file_name().unwrap())).unwrap();
    }
    let mut noted = String::new();
    for l in include_str!("../src/data_files.tsv").lines().filter(|l| l.starts_with("mt/") || l.starts_with("y/")) {
        let f: Vec<&str> = l.split('\t').collect();
        let p = data.join(f[0]);
        if !p.is_file() {
            std::fs::write(&p, "").unwrap();
        }
        noted.push_str(&format!("{}\t{}\t{}\t{}\n", f[0], std::fs::metadata(&p).unwrap().len(), f[3], f[4]));
    }
    std::fs::write(data.join("loci-data.tsv"), noted).unwrap();

    // the Y tree is empty: that part fails, the mtDNA is reported
    let (code, err) = run(&["all", "--bam", &bam, "--out", &prefix, "--ref", &reference, "--data", &dir, "--parts", "mt,y", "--threads", "1"]);
    assert_eq!(code, 3, "{err}");
    let s = json(&format!("{prefix}.json"));
    assert_eq!(s["schema"], "genome.loci-wgs.v1");
    assert_eq!(s["state"], "partial");
    assert_eq!(s["parts"]["mt"]["state"], "done");
    assert_eq!(s["parts"]["y"]["state"], "failed");
    assert!(s["parts"]["y"]["error"]["code"].as_str().unwrap().starts_with("LO-E"));
    assert_eq!(s["parts"]["pgx"]["state"], "skipped");
    assert_eq!(s["results"]["mt_haplogroup"], "H");
    let r = json(&format!("{prefix}.report.json"));
    assert_eq!(r["schema"], "genome.report.v1");
    let f = r["findings"].as_array().unwrap();
    let level = |id: &str| f.iter().find(|x| x["id"] == id).map(|x| x["certainty"]["level"].clone());
    assert_eq!(level("part-y").unwrap(), "none");
    assert!(level("mt-haplogroup").is_some());
    assert!(std::fs::read_to_string(format!("{prefix}.html")).unwrap().contains("LO-E"));

    // only the good part: exit 0, nothing of the failed one is left
    let (code, err) = run(&["all", &bam, &prefix, "--ref", &reference, "--data", &dir, "--parts", "mt"]);
    assert_eq!(code, 0, "{err}");
    assert!(!Path::new(&format!("{prefix}.y.log.jsonl")).exists());
    assert_eq!(json(&format!("{prefix}.json"))["state"], "done");

    // only the bad part: nothing usable
    assert_eq!(run(&["all", &bam, &prefix, "--ref", &reference, "--data", &dir, "--parts", "y"]).0, 1);
    let _ = std::fs::remove_dir_all(&d);
}
