# Changelog

## Unreleased

- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- mtDNA: `loci-wgs mt` liest chrM aus BAM/CRAM, ruft Substitutionen, Insertionen und Deletionen mit Anteil (Heteroplasmie), schreibt sie in PhyloTree-Schreibweise (Indels ans 3'-Ende verschoben, Ausrichtungsregeln des Baums) und bestimmt die Haplogruppe mit dem Kulczynski-Maß wie Haplogrep 3 (PhyloTree 17.2, vom Nutzer geladen). Erste Messung 1000G 30x: 100 von 100 Mutter-Kind-Paaren gleiche Haplogruppe, 3,4 s je Probe (CRAM, 4 Threads, Cloud).
- Y: `loci-wgs y` bestimmt den Zustand jedes bekannten Y-SNPs (YFull-Baum und Markerliste, wie Yleaf sie verteilt) und die Haplogruppe mit eigenem Maß. Erste Messung: 111 von 112 Männern passen zur Haplogruppe aus Poznik et al. 2016 (andere Sequenzdaten); der eine Fall ist eine Namensgleichheit in der Markerliste (M370), keine Fehlbestimmung. 49 von 49 Vater-Sohn-Paaren gleich.
- Gemeinsamer Kern: Zielregion aus BAM/CRAM (CRAM-Container mehrfädig entpackt, Reihenfolge und Ergebnis unabhängig von der Threadzahl), Pileup mit normalisierten Indels, Pileup an bekannten Stellen.
