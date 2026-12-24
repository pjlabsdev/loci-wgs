//! Phenotype of a diplotype after the tables of PharmCAT (CPIC), one TSV per gene in the folder
//! `phenotype` beside the allele definitions; `loci-wgs setup` makes them. Without that folder
//! nothing is looked up.

use serde::Serialize;
use serde_json::Value;
use std::collections::HashMap;

#[derive(Serialize, Clone, Debug, PartialEq)]
pub struct Phenotype {
    /// as in the table, e.g. "Intermediate Metabolizer"; None when the table lacks the diplotype
    pub phenotype: Option<String>,
    /// CPIC activity score where the gene has one
    #[serde(skip_serializing_if = "Option::is_none")]
    pub activity_score: Option<String>,
    /// phenotypes of the diplotypes that explain the reads equally, when they differ from it
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub or: Vec<String>,
}

/// the PharmCAT phenotype file (JSON) as TSV: allele, allele (empty: one copy), phenotype, score
pub fn table(json: &str) -> Result<String, String> {
    let j: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
    let gene = j["gene"].as_str().ok_or("gene missing")?;
    let mut o = format!("# {gene}: phenotype of each diplotype, PharmCAT {}\n", j["version"].as_str().unwrap_or("?"));
    for d in j["diplotypes"].as_array().ok_or(format!("{gene}: diplotypes missing"))? {
        let mut a: Vec<&str> = vec![];
        for (k, n) in d["diplotypekey"].as_object().ok_or(format!("{gene}: diplotypekey missing"))? {
            a.extend(std::iter::repeat_n(k.as_str(), n.as_u64().unwrap_or(1) as usize));
        }
        a.sort_unstable();
        let s = |k: &str| d[k].as_str().unwrap_or("");
        o.push_str(&format!("{}\t{}\t{}\t{}\n", a.first().unwrap_or(&""), a.get(1).unwrap_or(&""), s("phenotype"), s("activityScore")));
    }
    Ok(o)
}

/// the spellings of an allele with copies or a tandem in the table (CYP2D6): `*36+*10` is
/// `*36 + *10` there, three or more copies are `*1x≥3`, more than two *36 or *68 as two (neither
/// has a function), without a row for them as one
fn spelled(a: &str) -> Vec<String> {
    let times = |x: &str| -> (String, u32) { x.rsplit_once('x').and_then(|(n, k)| Some((n.to_string(), k.parse().ok()?))).unwrap_or((x.to_string(), 1)) };
    let many = |n: &str, k: u32| match k { 1 => vec![n.to_string()], 2 => vec![format!("{n}x2")], _ => vec![format!("{n}x{k}"), format!("{n}x≥3")] };
    match a.split_once('+') {
        None => {
            let (n, k) = times(a);
            many(&n, k)
        }
        Some((h, m)) => {
            let ((h, k), (m, j)) = (times(h), times(m));
            let hs = if k > 1 { vec![format!("{h}x2"), h] } else { vec![h] };
            hs.iter().flat_map(|h| many(&m, j).into_iter().map(move |m| format!("{h} + {m}"))).collect()
        }
    }
}

pub struct Table(HashMap<(String, String), (String, String)>);

impl Table {
    pub fn load(defs: &str, gene: &str) -> Option<Table> {
        let t = std::fs::read_to_string(std::path::Path::new(defs).join("phenotype").join(format!("{gene}.tsv"))).ok()?;
        Some(Table::parse(&t))
    }

    pub(super) fn parse(t: &str) -> Table {
        Table(t.lines().filter(|l| !l.starts_with('#')).filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f.len() == 4).then(|| ((f[0].to_string(), f[1].to_string()), (f[2].to_string(), f[3].to_string())))
        }).collect())
    }

    fn get(&self, d: &[String; 2]) -> Option<&(String, String)> {
        let find = |x: &str, y: &str| {
            let (a, b) = if x <= y { (x, y) } else { (y, x) };
            self.0.get(&(a.to_string(), b.to_string()))
        };
        find(&d[0], &d[1]).or_else(|| {
            let (x, y) = (spelled(&d[0]), spelled(&d[1]));
            x.iter().flat_map(|a| y.iter().map(move |b| (a, b))).find_map(|(a, b)| find(a, b))
        })
    }

    /// the phenotype of the call, and those of its equals when they differ
    pub fn of(&self, d: &[String; 2], equal: &[[String; 2]]) -> Phenotype {
        let x = self.get(d);
        let phenotype = x.map(|p| p.0.clone()).filter(|p| !p.is_empty());
        let mut or: Vec<String> = vec![];
        for e in equal {
            let p = self.get(e).map(|p| p.0.clone()).unwrap_or_else(|| "Indeterminate".into());
            if Some(&p) != phenotype.as_ref() && !or.contains(&p) {
                or.push(p);
            }
        }
        Phenotype { phenotype, activity_score: x.map(|p| p.1.clone()).filter(|s| !s.is_empty()), or }
    }

    /// genes reported per variant (DPYD, RYR1, CACNA1S): the two variants with the least function
    /// decide, as in PharmCAT; the first list holds the variants on both chromosomes, the second
    /// also those on one. Whether two of the latter share a chromosome is unknown: then the
    /// phenotype with only the worse one is named as well
    pub fn of_variants(&self, d: &[String; 2]) -> Phenotype {
        let split = |t: &str| t.split(" + ").filter(|x| *x != "Reference").map(String::from).collect::<Vec<_>>();
        let hom = split(&d[0]);
        let mut all: Vec<String> = hom.iter().chain(split(&d[1]).iter()).cloned().collect();
        let normal = "Reference".to_string();
        // how much worse than the reference a variant is: its score, or any other phenotype
        let base = self.get(&[normal.clone(), normal.clone()]);
        let loss = |v: &String| {
            let x = self.get(&[normal.clone(), v.clone()]);
            match (x.and_then(|p| p.1.parse::<f64>().ok()), base.and_then(|p| p.1.parse::<f64>().ok())) {
                (Some(a), Some(b)) => b - a,
                _ => if x.map(|p| &p.0) == base.map(|p| &p.0) { 0.0 } else { 1.0 },
            }
        };
        all.sort_by(|a, b| loss(b).total_cmp(&loss(a)));
        all.resize(all.len().max(2), normal.clone());
        let mut p = self.of(&[all[0].clone(), all[1].clone()], &[]);
        // a variant on both chromosomes leaves no doubt
        if all[0] != all[1] && loss(&all[1]) > 0.0 {
            let one = self.of(&[normal, all[0].clone()], &[]);
            if let (Some(x), true) = (one.phenotype, !hom.contains(&all[0]) && !hom.contains(&all[1])) {
                if p.phenotype.as_ref() != Some(&x) {
                    p.or.push(x);
                }
            }
        }
        p
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phenotype_of_a_diplotype_and_its_equals() {
        let t = table(r#"{"gene":"G","version":"1","diplotypes":[
            {"phenotype":"Normal","activityScore":"2.0","diplotypekey":{"*1":2}},
            {"phenotype":"Intermediate","activityScore":"1.0","diplotypekey":{"*4":1,"*10":1}},
            {"phenotype":"Normal","activityScore":null,"diplotypekey":{"A":1}}]}"#).unwrap();
        assert!(t.contains("*1\t*1\tNormal\t2.0\n") && t.contains("A\t\tNormal\t\n"));
        let t = Table::parse(&t);
        let d = |a: &str, b: &str| [a.to_string(), b.to_string()];
        let p = t.of(&d("*4", "*10"), &[]);
        assert_eq!((p.phenotype.as_deref(), p.activity_score.as_deref()), (Some("Intermediate"), Some("1.0")));
        // an equal diplotype with the same phenotype changes nothing, another one is named
        assert!(t.of(&d("*4", "*10"), &[d("*10", "*4")]).or.is_empty());
        assert_eq!(t.of(&d("*1", "*1"), &[d("*4", "*10"), d("*9", "*9")]).or, ["Intermediate", "Indeterminate"]);
        assert_eq!(t.of(&d("*9", "*9"), &[]).phenotype, None);
    }

    #[test]
    fn copies_and_tandems_are_found_in_the_table() {
        let t = Table::parse("*1\t*2x2\tUltra\t3.0\n*1\t*2x≥3\tUltra\t≥4.0\n*1\t*36 + *10\tNormal\t1.25\n*1\t*36x2 + *10\tNormal\t1.25\n*1\t*68 + *4\tIntermediate\t1.0");
        let f = |a: &str| t.of(&[a.to_string(), "*1".to_string()], &[]).activity_score;
        assert_eq!(f("*2x2").as_deref(), Some("3.0"));
        assert_eq!(f("*2x3").as_deref(), Some("≥4.0"));
        assert_eq!(f("*36+*10").as_deref(), Some("1.25"));
        assert_eq!(f("*36x3+*10").as_deref(), Some("1.25"));
        assert_eq!(f("*68x2+*4").as_deref(), Some("1.0"));
        assert_eq!(f("*36+*41"), None);
    }

    #[test]
    fn the_two_worst_variants_decide() {
        let rows = [("Reference", "Reference", "Normal", "2.0"), ("Reference", "a", "Normal", "2.0"), ("Reference", "b", "Normal", "2.0"), ("Reference", "x", "Intermediate", "1.0"), ("Reference", "y", "Intermediate", "1.5"), ("a", "x", "Intermediate", "1.0"), ("x", "y", "Poor", "0.5"), ("a", "b", "Normal", "2.0"), ("x", "x", "Poor", "0.0")];
        let t = Table::parse(&rows.map(|r| format!("{}\t{}\t{}\t{}", r.0, r.1, r.2, r.3)).join("\n"));
        let f = |a: &str, b: &str| { let p = t.of_variants(&[a.to_string(), b.to_string()]); (p.phenotype.unwrap(), p.or) };
        assert_eq!(f("Reference", "Reference"), ("Normal".into(), vec![]));
        assert_eq!(f("Reference", "a + b"), ("Normal".into(), vec![]));
        assert_eq!(f("Reference", "a + x"), ("Intermediate".into(), vec![]));
        // both on one chromosome would leave the other whole
        assert_eq!(f("Reference", "x + y"), ("Poor".into(), vec!["Intermediate".to_string()]));
        assert_eq!(f("x", "x"), ("Poor".into(), vec![]));
    }
}
