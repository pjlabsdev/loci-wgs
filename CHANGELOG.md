# Changelog

## Unreleased

- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- mtDNA: `loci-wgs mt` liest chrM aus BAM/CRAM, ruft Substitutionen, Insertionen und Deletionen mit Anteil (Heteroplasmie), schreibt sie in PhyloTree-Schreibweise (Indels ans 3'-Ende verschoben, Ausrichtungsregeln des Baums) und bestimmt die Haplogruppe mit dem Kulczynski-Maß wie Haplogrep 3 (PhyloTree 17.2, vom Nutzer geladen). Erste Messung 1000G 30x: 100 von 100 Mutter-Kind-Paaren gleiche Haplogruppe, 3,4 s je Probe (CRAM, 4 Threads, Cloud).
- Y: `loci-wgs y` bestimmt den Zustand jedes bekannten Y-SNPs (YFull-Baum und Markerliste, wie Yleaf sie verteilt) und die Haplogruppe mit eigenem Maß. Erste Messung: 111 von 112 Männern passen zur Haplogruppe aus Poznik et al. 2016 (andere Sequenzdaten); der eine Fall ist eine Namensgleichheit in der Markerliste (M370), keine Fehlbestimmung. 49 von 49 Vater-Sohn-Paaren gleich.
- mtDNA, schwierige Regionen als Sequenz: In sieben kurzen Wiederholungsregionen (C-Läufe bei 310, 960 und 16189, AC-Wiederholung 515-524, 568-573, 5895-5899, 8270-8289) wird die Sequenz der überspannenden Reads gelesen und mit Namen des Baums benannt; bei gleichwertigen Namen entscheidet die Haplogruppe. 1000G, 252 Proben: Polymorphismen, die über die Haplogruppe hinausgehen, 1015 → 989; fehlende 71 → 71; Mutter-Kind weiter 100/100; eine Haplogruppe anders (HG03476 L2c → L2c3, die Reads tragen 513A). Rechenzeit +8 % (1,79 → 1,94 s, 4 Threads). Abschalten: `LOCI_MT_WINDOWS=0`.
- mtDNA: Das Probengewicht wurde in wechselnder Reihenfolge summiert, die letzten Stellen von Score und Gewichten in `.mt.json` änderten sich von Lauf zu Lauf (z. B. HG01049). Jetzt feste Reihenfolge; die Haplogruppe war nicht betroffen.
- Protokoll je Teil: `PREFIX.mt.log.jsonl` und `PREFIX.y.log.jsonl` (vorher `PREFIX.log.jsonl`, ein y-Lauf mit gleichem Präfix überschrieb das mt-Protokoll); MCP-Werkzeuge nehmen dazu `part`.
- Gemeinsamer Kern: Zielregion aus BAM/CRAM (CRAM-Container mehrfädig entpackt, Reihenfolge und Ergebnis unabhängig von der Threadzahl), Pileup mit normalisierten Indels, Pileup an bekannten Stellen.
