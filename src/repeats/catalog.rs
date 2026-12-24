//! The repeat loci: a catalog in the format of the ExpansionHunter variant catalog (JSON list of
//! loci with `LocusId`, `LocusStructure` such as `(CAG)*CAACAG(CCG)*`, `ReferenceRegion` and
//! `VariantId`/`VariantType`). The built-in catalog is the GRCh38 catalog of ExpansionHunter
//! (Apache License 2.0, Illumina); a user can give another with `--catalog`.

use serde_json::Value;

pub const BUILTIN: &str = include_str!("catalog_grch38.json");

/// one part of a locus structure: a repeat unit (`(CAG)*`) or a fixed stretch between repeats
#[derive(Clone, Debug)]
pub struct Segment {
    pub seq: Vec<u8>,
    pub repeat: bool,
    /// `+`: at least one copy
    pub at_least_one: bool,
    /// id of the variant (repeats only)
    pub id: String,
    /// 0-based reference start and end of the repeat (repeats only)
    pub ref_start: usize,
    pub ref_end: usize,
    pub rare: bool,
}

#[derive(Clone, Debug)]
pub struct Locus {
    pub id: String,
    /// contig as written in the catalog (`4`, `X`); the input may call it `chr4`
    pub contig: String,
    pub segments: Vec<Segment>,
    /// start of the first and end of the last repeat, 0-based
    pub start: usize,
    pub end: usize,
}

impl Locus {
    pub fn repeats(&self) -> impl Iterator<Item = &Segment> {
        self.segments.iter().filter(|s| s.repeat)
    }
}

fn region(s: &str) -> Result<(String, usize, usize), String> {
    let (c, r) = s.rsplit_once(':').ok_or(format!("region {s}"))?;
    let (a, b) = r.split_once('-').ok_or(format!("region {s}"))?;
    Ok((c.to_string(), a.parse().map_err(|_| format!("region {s}"))?, b.parse().map_err(|_| format!("region {s}"))?))
}

fn strings(v: &Value) -> Vec<String> {
    match v {
        Value::String(s) => vec![s.clone()],
        Value::Array(a) => a.iter().filter_map(|x| x.as_str().map(String::from)).collect(),
        _ => vec![],
    }
}

/// `(CAG)*CAACAG(CCG)*` -> segments
fn structure(s: &str) -> Result<Vec<(Vec<u8>, bool, bool)>, String> {
    let b = s.as_bytes();
    let mut out = vec![];
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            let j = s[i..].find(')').ok_or(format!("structure {s}"))? + i;
            let unit = b[i + 1..j].to_ascii_uppercase();
            let q = *b.get(j + 1).ok_or(format!("structure {s}"))?;
            if q != b'*' && q != b'+' {
                return Err(format!("structure {s}: only (UNIT)* and (UNIT)+ are supported"));
            }
            out.push((unit, true, q == b'+'));
            i = j + 2;
        } else {
            let j = s[i..].find('(').map(|x| x + i).unwrap_or(b.len());
            out.push((b[i..j].to_ascii_uppercase(), false, false));
            i = j;
        }
    }
    Ok(out)
}

pub fn parse(text: &str) -> Result<Vec<Locus>, String> {
    let v: Value = serde_json::from_str(text).map_err(|e| format!("catalog: {e}"))?;
    let mut loci = vec![];
    for l in v.as_array().ok_or("catalog: not a list")? {
        let id = l["LocusId"].as_str().ok_or("catalog: LocusId missing")?.to_string();
        let st = structure(l["LocusStructure"].as_str().ok_or(format!("{id}: LocusStructure missing"))?)?;
        let regions = strings(&l["ReferenceRegion"]);
        let types = strings(&l["VariantType"]);
        let ids = strings(&l["VariantId"]);
        let nrep = st.iter().filter(|x| x.1).count();
        if regions.len() != nrep {
            return Err(format!("{id}: {nrep} repeats but {} reference regions", regions.len()));
        }
        let mut segments = vec![];
        let mut k = 0;
        let mut contig = String::new();
        for (seq, rep, plus) in st {
            if rep {
                let (c, a, b) = region(&regions[k])?;
                contig = c;
                let vid = ids.get(k).cloned().unwrap_or_else(|| if nrep == 1 { id.clone() } else { format!("{id}_{}", k + 1) });
                let rare = types.get(k).is_some_and(|t| t == "RareRepeat");
                segments.push(Segment { seq, repeat: true, at_least_one: plus, id: vid, ref_start: a, ref_end: b, rare });
                k += 1;
            } else {
                segments.push(Segment { seq, repeat: false, at_least_one: false, id: String::new(), ref_start: 0, ref_end: 0, rare: false });
            }
        }
        let start = segments.iter().filter(|s| s.repeat).map(|s| s.ref_start).min().unwrap_or(0);
        let end = segments.iter().filter(|s| s.repeat).map(|s| s.ref_end).max().unwrap_or(0);
        loci.push(Locus { id, contig, segments, start, end });
    }
    Ok(loci)
}

/// does base b fit the unit letter u (IUPAC codes of the catalog: N, R, Y, ...)
pub fn fits(u: u8, b: u8) -> bool {
    match u {
        b'N' => matches!(b, b'A' | b'C' | b'G' | b'T'),
        b'R' => matches!(b, b'A' | b'G'),
        b'Y' => matches!(b, b'C' | b'T'),
        b'S' => matches!(b, b'C' | b'G'),
        b'W' => matches!(b, b'A' | b'T'),
        b'K' => matches!(b, b'G' | b'T'),
        b'M' => matches!(b, b'A' | b'C'),
        x => x == b,
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn htt_structure_and_regions() {
        let loci = super::parse(super::BUILTIN).unwrap();
        assert_eq!(loci.len(), 31);
        let htt = loci.iter().find(|l| l.id == "HTT").unwrap();
        assert_eq!(htt.segments.len(), 3);
        assert_eq!(htt.segments[1].seq, b"CAACAG");
        assert_eq!((htt.start, htt.end), (3074876, 3074966));
        assert!(super::fits(b'N', b'C') && super::fits(b'R', b'G') && !super::fits(b'R', b'C'));
    }
}
