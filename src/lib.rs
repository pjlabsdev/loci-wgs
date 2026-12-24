//! loci-wgs: special loci from whole-genome sequencing. mtDNA and Y haplogroups, repeat
//! expansions and pharmacogenes, on a shared core: reading a target region from BAM/CRAM, a pileup
//! with normalised indels, and catalogues of known variants with a scoring.

pub mod all;
pub mod errors;
pub mod html;
pub mod input;
pub mod mcp;
pub mod mt;
pub mod pgx;
pub mod pileup;
pub mod repeats;
pub mod report;
pub mod runlog;
pub mod setup;
pub mod sha256;
pub mod sites;
pub mod y;
