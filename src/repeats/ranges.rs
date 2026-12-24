//! Reference ranges of the repeats and where a sample stands in them. The statement rests on the
//! whole 95 % interval of an allele, not on its best length: an allele longer than the reads has no
//! exact length, but often lies clearly on one side of a limit.

const TSV: &str = include_str!("ranges.tsv");

#[derive(Clone, Debug)]
pub struct Range {
    pub id: &'static str,
    pub normal_max: u32,
    pub disease_min: u32,
    /// AD, AR, XR or XD
    pub inheritance: &'static str,
    pub disease_en: &'static str,
    pub disease_de: &'static str,
    /// where shorter lengths of the disease range do not make every carrier ill: the length from
    /// which nearly all fall ill
    pub full_min: Option<u32>,
}

pub fn ranges() -> Vec<Range> {
    TSV.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).filter_map(|l| {
        let f: Vec<&'static str> = l.split('\t').collect();
        Some(Range { id: f.first()?, normal_max: f.get(1)?.parse().ok()?, disease_min: f.get(2)?.parse().ok()?, inheritance: f.get(3)?, disease_en: f.get(4)?, disease_de: f.get(5)?, full_min: f.get(6).and_then(|x| x.parse().ok()) })
    }).collect()
}

/// where one allele or the longest finding of a repeat stands
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub enum Class {
    /// the whole interval is in the normal range
    Normal,
    /// above the normal range, below the disease range
    Between,
    /// the interval crosses the limit of the disease range
    Open,
    /// the whole interval is in the disease range
    Expanded,
}

impl Range {
    pub fn class(&self, ci: [u32; 2]) -> Class {
        if ci[1] <= self.normal_max {
            Class::Normal
        } else if ci[0] >= self.disease_min {
            Class::Expanded
        } else if ci[1] >= self.disease_min {
            Class::Open
        } else {
            Class::Between
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_interval_decides_not_the_best_length() {
        let r = ranges();
        assert_eq!(r.len(), 28);
        assert!(r.iter().all(|x| x.normal_max < x.disease_min));
        let h = r.iter().find(|x| x.id == "HTT").unwrap();
        assert_eq!(h.class([17, 17]), Class::Normal);
        assert_eq!(h.class([26, 28]), Class::Between);
        assert_eq!(h.class([30, 40]), Class::Open);
        assert_eq!(h.class([36, 60]), Class::Expanded);
        // lengths seen in patients are never called below the disease range (ATXN2 33, TBP 41)
        let a = r.iter().find(|x| x.id == "ATXN2").unwrap();
        assert_eq!((a.class([30, 30]), a.class([33, 33])), (Class::Normal, Class::Expanded));
        let t = r.iter().find(|x| x.id == "TBP").unwrap();
        assert_eq!((t.class([41, 41]), t.full_min), (Class::Expanded, Some(49)));
        // no upper end
        assert_eq!(a.class([22, u32::MAX]), Class::Open);
    }

    #[test]
    fn every_range_belongs_to_a_repeat_of_the_catalog() {
        let cat = include_str!("catalog_grch38.json");
        for r in ranges() {
            assert!(cat.contains(&format!("\"{}\"", r.id)), "{}", r.id);
        }
    }
}
