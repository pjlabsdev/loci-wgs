# loci-wgs

Special loci from whole-genome sequencing: mtDNA and Y haplogroups, repeat lengths at disease loci, star alleles of pharmacogenes. One Rust program for macOS, Linux and Windows, everything on your own computer. Research use only.

**Replaces:** Haplogrep 3, Yleaf, ExpansionHunter, Aldy. Deutsche Kurzfassung [unten](#deutsch).

## Quickstart

```
cargo build --release
loci-wgs setup DATA_DIR                    # once: trees, markers, allele definitions (24 MB)
loci-wgs all SAMPLE.bam out/SAMPLE --ref GRCh38.fa --data DATA_DIR
```

This writes the page `out/SAMPLE.html`, the summary `out/SAMPLE.json`, the report part `out/SAMPLE.report.json` and the files of every part. A part that fails does not take the others with it. Every finding says how certain it is ([rules](docs/bericht.md)).

In development, no release yet.

## Where it stands

1000 Genomes 30x, truth from the families, not from a tool ([validation](validation/README.md), tables in `validation/results/2026-12/`). Original tools on the same Mac and the same samples:

| measure | loci-wgs | original |
|---|---|---|
| mtDNA: mother and child alike | 100 of 100 | Haplogrep 3: 100 of 100 |
| Y: father and son alike | 49 of 49 | Yleaf: 47 of 49 |
| Repeats: exact length fits the parents | 95.7 % | ExpansionHunter: 96.8 % |
| Repeats: 95 % interval fits the parents | 99.0 % | ExpansionHunter: 98.7 % |
| CYP2D6, version of 9 December: fits / contradicts / ambiguous | 48 / 9 / 43 | Aldy: 72 / 24 / 4 |
| CYP2D6, current version: alleles fit the parents | 199 of 200 (check set 99 of 100) | not run on the check set |
| CYP2D6, current version: alleles and copy number fit the parents | 196 of 200 (check set 98 of 100) | not run on the check set |
| Seconds per sample: mtDNA, Y, repeats, pharmacogenes | 2.6, 9.5, 0.46, 2.3 | 28.9, 29.2, 1.50, 81.7 |

The other 21 genes (19 pharmacogenes, factor V Leiden and prothrombin 20210A) fit the parents in 99.6 % of 4,197 gene calls (3 of 4,200 not determined for lack of reads). Repeats of the current version fit exactly in 96.2 % of 7,599 child genotypes, with the 95 % interval in 99.2 %.

RFC1 also names the unit of its reads, since only some (AAGGG and others) are linked to disease: 21 of 22 such units in a child are found in a parent.

Not reliable yet, and marked so in the output: rare CYP2D6 hybrids other than *36 and *68 (*13 is noticed, without a diplotype that names it), CYP2D6 copy numbers that depth and bases leave open (6 of 599 samples), the exact length of repeats longer than a read (weakest: RFC1, TCF4, FMR1, CNBP), the phase of distant variants (CYP2B6).

## More

- [How it works, step by step](docs/ablauf.html) (open in a browser; [deutsch](docs/ablauf.de.html))
- [Manual](docs/README.md): commands, output, report part, run log, error codes, MCP server

## Deutsch

loci-wgs bestimmt aus einer BAM- oder CRAM-Datei die mtDNA- und Y-Haplogruppe, die Repeat-Längen an 31 Loci und die Stern-Allele von Pharmakogenen. `loci-wgs setup ORDNER` lädt einmal die Daten, `loci-wgs all` rechnet alles mit einem Aufruf. Die Ergebnisseite und der Berichtsteil sagen bei jeder Aussage, wie sicher sie ist. Noch kein Release. Nur für die Forschung.

## License

MIT. Research use only.
