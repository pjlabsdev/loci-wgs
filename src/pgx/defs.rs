//! Star-allele definitions of pharmacogenes in the format of the PharmCAT allele definition files
//! (`GENE_translation.json`, built by PharmGKB/ClinPGx from CPIC and PharmVar): positions on
//! GRCh38 with their VCF alleles, and named alleles that list the allele at each position. A
//! position a named allele leaves out carries the reference allele; IUPAC codes (`R`, `Y`, ...) and
//! `A or B` allow either. The user downloads the files; they are not part of loci-wgs.

use serde_json::Value;

#[derive(Clone, Debug)]
pub struct Variant {
    /// 1-based position of the VCF record
    pub pos: usize,
    pub rsid: String,
    pub hgvs: String,
    /// VCF alleles: reference first
    pub alleles: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct Named {
    pub name: String,
    pub reference: bool,
    /// per variant the VCF alleles this allele allows (reference when the definition leaves it out)
    pub allows: Vec<Vec<usize>>,
    /// positions the definition names
    pub defined: usize,
}

#[derive(Clone, Debug)]
pub struct Gene {
    pub name: String,
    /// as in the file, e.g. chr10
    pub chrom: String,
    pub version: String,
    pub variants: Vec<Variant>,
    pub alleles: Vec<Named>,
}

fn iupac(c: char) -> &'static str {
    match c {
        'R' => "AG",
        'Y' => "CT",
        'S' => "CG",
        'W' => "AT",
        'K' => "GT",
        'M' => "AC",
        'B' => "CGT",
        'D' => "AGT",
        'H' => "ACT",
        'V' => "ACG",
        'N' => "ACGT",
        _ => "",
    }
}

/// VCF allele indices for a CPIC allele text
fn allows(text: &str, map: &serde_json::Map<String, Value>, vcf: &[String]) -> Vec<usize> {
    let idx = |v: &str| vcf.iter().position(|a| a == v);
    let mut out = vec![];
    for part in text.split(" or ") {
        let part = part.trim();
        if let Some(i) = map.get(part).and_then(|v| v.as_str()).and_then(idx) {
            out.push(i);
        } else if part.len() == 1 {
            // an IUPAC code at a single base: every base it stands for that is a VCF allele
            for b in iupac(part.chars().next().unwrap()).chars() {
                if let Some(i) = map.get(&b.to_string()).and_then(|v| v.as_str()).and_then(idx) {
                    out.push(i);
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

pub fn parse(text: &str) -> Result<Gene, String> {
    let j: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let name = j["gene"].as_str().ok_or("gene missing")?.to_string();
    let mut variants = vec![];
    let mut maps = vec![];
    for v in j["variants"].as_array().ok_or(format!("{name}: variants missing"))? {
        let mut alleles = vec![v["ref"].as_str().unwrap_or("").to_string()];
        alleles.extend(v["alts"].as_array().into_iter().flatten().filter_map(|a| a.as_str().map(String::from)));
        variants.push(Variant {
            pos: v["position"].as_u64().ok_or(format!("{name}: position missing"))? as usize,
            rsid: v["rsid"].as_str().unwrap_or("").to_string(),
            hgvs: v["chromosomeHgvsName"].as_str().unwrap_or("").to_string(),
            alleles,
        });
        maps.push(v["cpicToVcfAlleleMap"].as_object().cloned().unwrap_or_default());
    }
    let mut alleles = vec![];
    for a in j["namedAlleles"].as_array().ok_or(format!("{name}: namedAlleles missing"))? {
        let cp = a["cpicAlleles"].as_array().ok_or(format!("{name}: cpicAlleles missing"))?;
        if cp.len() != variants.len() {
            return Err(format!("{name} {}: {} alleles for {} positions", a["name"], cp.len(), variants.len()));
        }
        let mut al = vec![];
        let mut defined = 0;
        for (i, c) in cp.iter().enumerate() {
            match c.as_str() {
                Some(t) => {
                    defined += 1;
                    let s = allows(t, &maps[i], &variants[i].alleles);
                    al.push(if s.is_empty() { vec![0] } else { s });
                }
                None => al.push(vec![0]),
            }
        }
        // structural variants (deletions of the whole gene, hybrids) need copy numbers: left out
        if a["structuralVariant"].as_bool() == Some(true) {
            continue;
        }
        alleles.push(Named { name: a["name"].as_str().unwrap_or("").to_string(), reference: a["reference"].as_bool() == Some(true), allows: al, defined });
    }
    Ok(Gene { name, chrom: j["chromosome"].as_str().unwrap_or("").to_string(), version: j["version"].as_str().unwrap_or("").to_string(), variants, alleles })
}

#[cfg(test)]
mod tests {
    #[test]
    fn iupac_and_left_out_positions() {
        let t = r#"{"gene":"G","chromosome":"chr1","version":"x","variants":[
            {"position":100,"rsid":"rs1","chromosomeHgvsName":"g.100A>G","ref":"A","alts":["G"],"cpicToVcfAlleleMap":{"A":"A","G":"G"}},
            {"position":200,"rsid":"rs2","chromosomeHgvsName":"g.201del","ref":"CT","alts":["C"],"cpicToVcfAlleleMap":{"T":"CT","delT":"C"}}],
          "namedAlleles":[
            {"name":"*1","reference":true,"cpicAlleles":["A","T"]},
            {"name":"*2","reference":false,"cpicAlleles":["R",null]},
            {"name":"*3","reference":false,"cpicAlleles":[null,"delT"]}]}"#;
        let g = super::parse(t).unwrap();
        assert_eq!(g.alleles[1].allows, vec![vec![0, 1], vec![0]]);
        assert_eq!(g.alleles[2].allows, vec![vec![0], vec![1]]);
        assert_eq!(g.alleles[2].defined, 1);
    }
}
