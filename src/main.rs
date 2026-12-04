//! loci-wgs: Besondere Genorte aus WGS: Wiederholungs-Expansionen, mtDNA- und Y-Haplogruppen, Pharmakogene.
//!
//! Grundgerüst. Die Verfahren entstehen zuerst in Genome 4 (pjlabsdev/Genome4)
//! und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

fn main() {
    let arg = std::env::args().nth(1);
    match arg.as_deref() {
        Some("--version") | Some("-V") => println!("loci-wgs {}", env!("CARGO_PKG_VERSION")),
        _ => {
            println!("loci-wgs {}: Besondere Genorte aus WGS: Wiederholungs-Expansionen, mtDNA- und Y-Haplogruppen, Pharmakogene.", env!("CARGO_PKG_VERSION"));
            println!("Noch in Entwicklung, siehe README.");
        }
    }
}
