# loci-wgs

Besondere Genorte aus WGS: Wiederholungs-Expansionen, mtDNA- und Y-Haplogruppen, Pharmakogene.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** ExpansionHunter, Haplogrep 3, Yleaf, Aldy

## Stand

In Entwicklung, noch kein Release.

- **mtDNA-Haplogruppe** (`loci-wgs mt`) und **Y-Haplogruppe** (`loci-wgs y`) aus BAM/CRAM laufen. 1000 Genomes 30x: Mutter und Kind gleich in 100 von 100 Trios, Vater und Sohn gleich in 49 von 49 Paaren, Y passend zu Poznik et al. 2016 in 111 von 112 Männern ([Validierung](validation/README.md), Tabellen in `validation/results/2026-12/`).
- **Wiederholungs-Expansionen** (`loci-wgs repeats`, 31 Loci des ExpansionHunter-Katalogs): Mendel-Prüfung an 200 Trios, exakt passend in 95,9 % (Prüfsatz), innerhalb einer Kopie 97,5 %, mit 95-%-Intervall 99,1 %. Am schwächsten sind Loci mit Allelen über der Readlänge (CNBP, RFC1).
- **Pharmakogene** (`loci-wgs pgx`, 17 Gene aus den PharmCAT-Definitionen): Diplotypen der 200 Trios Mendel-passend in 99,4 %, mit gleichwertigen Diplotypen (Phase offen) 99,6 %. CYP2D6 mit Deletion *5 aus der Lesetiefe: 156 von 200 Trios Mendel-passend (vorher 91); Duplikationen und Hybride (*36, *68) fehlen noch.
- Der Vergleich mit Haplogrep 3, Yleaf, ExpansionHunter und Aldy auf denselben Daten steht noch aus.
- [So arbeitet das Programm, Schritt für Schritt](docs/ablauf.html) (im Browser öffnen)
- Ergebnis als JSON, TSV und Ergebnisseite `PREFIX.html`; Protokoll `genome.log.v1`, Fehlercodes, MCP-Server: [Handbuch](docs/README.md).

## Plan

- Wiederholungs-Expansionen (z. B. HTT, FMR1, C9orf72) gegen ExpansionHunter
- mtDNA-Haplogruppe gegen Haplogrep 3, Y-Haplogruppe gegen Yleaf
- Pharmakogene (CYP2D6 und andere) gegen Aldy

## Lizenz

MIT. Research use only.
