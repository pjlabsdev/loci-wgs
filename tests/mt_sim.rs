mod common;

#[test]
fn mt_variants_notation_and_haplogroup() {
    let d = common::tmp("mt");
    let (bam, tree) = common::sample(&d);
    let o = lociwgs::mt::Options {
        input: bam.to_str().unwrap(),
        reference: None,
        tree_dir: tree.to_str().unwrap(),
        filters: lociwgs::pileup::Filters { min_mapq: 20, min_baseq: 20 },
        call: Default::default(),
        threads: 2,
    };
    let r = lociwgs::mt::run(&o).unwrap();
    for p in ["73G", "263G", "750G", "1438G", "4769G", "8860G", "15326G", "523d", "524d", "309.1C"] {
        assert!(r.profile.contains(&p.to_string()), "{p} missing in {:?}", r.profile);
    }
    assert_eq!(r.haplogroup.best.haplogroup, "H");
    assert_eq!(r.haplogroup.extra, vec!["73G".to_string()]);
    assert!(r.haplogroup.missing.is_empty());
    let het = r.variants.iter().find(|v| v.notation == ["16093C"]).expect("heteroplasmy 16093C");
    assert!(het.heteroplasmy && !het.in_profile && (het.level - 0.2).abs() < 0.05, "{het:?}");
    // the same result for every thread count
    let r1 = lociwgs::mt::run(&lociwgs::mt::Options { threads: 1, ..o }).unwrap();
    assert_eq!(serde_json::to_string(&r).unwrap(), serde_json::to_string(&r1).unwrap());
    // the result page from the result file: both languages, the tabs without JavaScript, the figure
    let pre = d.join("S1");
    let pre = pre.to_str().unwrap();
    std::fs::write(format!("{pre}.mt.json"), serde_json::to_string_pretty(&r).unwrap()).unwrap();
    let page = std::fs::read_to_string(lociwgs::html::write(pre).unwrap()).unwrap();
    for want in ["<main lang=\"de\"", "<main lang=\"en\"", "id=\"T-d\"", "mt-Haplogruppe", "309.1C", "Figure 1:"] {
        assert!(page.contains(want), "{want} missing in the page");
    }
    assert_eq!(page.matches("<svg").count(), 4, "map and heteroplasmies, in each language");
    let _ = std::fs::remove_dir_all(&d);
}
