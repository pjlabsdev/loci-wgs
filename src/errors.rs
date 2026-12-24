//! Stable error codes. Every way a run can end with an error has a code here, with what happened,
//! the usual cause and what to do. The codes never change their meaning; new ones get new numbers.
//! docs/fehlercodes.md documents each code (a test checks that every code is there).

pub struct Code {
    pub code: &'static str,
    pub what: &'static str,
    pub cause: &'static str,
    pub fix: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "LO-E001", what: "wrong command line", cause: "too few arguments or an unknown option", fix: "run loci-wgs without arguments to see the usage lines" },
    Code { code: "LO-E010", what: "input file not found", cause: "a BAM, CRAM or reference path does not exist", fix: "check the path; paths with spaces must be quoted" },
    Code { code: "LO-E013", what: "input not readable as BAM/CRAM", cause: "the file is not a BAM or CRAM, is cut short, or a CRAM lacks its reference", fix: "check the file with samtools quickcheck; for CRAM give the reference FASTA with --ref" },
    Code { code: "LO-E017", what: "reference missing for CRAM", cause: "the CRAM file needs the reference FASTA it was compressed against, with its .fai index", fix: "give the reference FASTA with --ref and create its index with samtools faidx" },
    Code { code: "LO-E019", what: "unsupported reference build", cause: "chrM is not the rCRS (16569 bases, e.g. hg19 Yoruba chrM) or chrY is not GRCh38", fix: "give reads aligned to GRCh38 (or another build with rCRS as chrM for the mtDNA part)" },
    Code { code: "LO-E020", what: "results cannot be written", cause: "the output folder does not exist or is read-only, or the disk is full", fix: "choose a writable folder with free space as OUTPREFIX" },
    Code { code: "LO-E021", what: "earlier result or log not found", cause: "loci-wgs html or diag was given a PREFIX without PREFIX.mt.json / PREFIX.y.json or their run logs", fix: "give the same OUTPREFIX as the run (without .mt.json)" },
    Code { code: "LO-E030", what: "tree or marker data missing", cause: "the folder of the mtDNA tree (tree.xml, weights.txt, rcrs.fasta) or the Y tree and marker list cannot be read", fix: "download the data as described in docs/daten.md and give their paths" },
    Code { code: "LO-E031", what: "too few reads", cause: "chrM has (almost) no usable reads, or chrY has none (a sample without Y chromosome)", fix: "give whole-genome reads; for women the Y part reports no haplogroup" },
    Code { code: "LO-E032", what: "allele definitions missing", cause: "the folder given with --defs holds no readable PharmCAT allele definition files (GENE_translation.json)", fix: "download the definition files as described in docs/daten.md and give the folder" },
    Code { code: "LO-E033", what: "download failed", cause: "no network, a proxy that refuses the address, or a file that differs from its checksum", fix: "run loci-wgs setup DIR again (finished files are kept), or load the files by hand from the addresses loci-wgs setup DIR --check lists" },
    Code { code: "LO-E034", what: "data folder incomplete", cause: "the folder given with --data lacks trees, marker lists or allele definitions, or holds those of another version", fix: "run loci-wgs setup DIR once with the same folder" },
    Code { code: "LO-E099", what: "internal error", cause: "a state the program does not expect (a bug)", fix: "send the diagnostic package (loci-wgs diag PREFIX) with a description to the issue tracker" },
];

/// an error with its code
pub type Fail = (&'static str, String);

pub fn find(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// end the run: message on stderr with the code and what to do, event in the run log, exit code 1 (2 for a
/// wrong command line)
pub fn fail(code: &str, msg: &str) -> ! {
    let c = find(code);
    eprintln!("error {code}: {msg}");
    if let Some(c) = c {
        eprintln!("  what to do: {}", c.fix);
    }
    crate::runlog::error(code, msg);
    crate::runlog::finish(false, vec![]);
    std::process::exit(if code == "LO-E001" { 2 } else { 1 });
}

/// panics become LO-E099 with their place in the code, in the log and on stderr
pub fn install_panic_hook() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::runlog::error("LO-E099", &format!("{msg} at {at}"));
        prev(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_unique_and_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/fehlercodes.md")).unwrap();
        let mut seen = std::collections::HashSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            assert!(doc.contains(c.code), "{} not in docs/fehlercodes.md", c.code);
        }
    }

    /// every code the program can stop with is in the list (and so in the manual)
    #[test]
    fn every_code_used_is_listed() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut stack = vec![dir];
        while let Some(d) = stack.pop() {
            for e in std::fs::read_dir(&d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    stack.push(p);
                } else if p.extension().is_some_and(|x| x == "rs") {
                    let t = std::fs::read_to_string(&p).unwrap();
                    for (i, _) in t.match_indices("\"LO-E") {
                        let c = &t[i + 1..i + 8];
                        if !c[4..].bytes().all(|b| b.is_ascii_digit()) {
                            continue;
                        }
                        assert!(super::find(c).is_some(), "{c} in {} is not in CODES", p.display());
                    }
                }
            }
        }
    }
}
