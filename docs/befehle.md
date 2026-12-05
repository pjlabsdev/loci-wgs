# Commands

All commands read an indexed BAM or CRAM aligned to GRCh38 (for the mtDNA part any build whose chrM is the rCRS). Only the needed contig is read. A file without index is read whole (slow for a genome).

## loci-wgs mt

```
loci-wgs mt INPUT.bam|INPUT.cram TREE_DIR OUTPREFIX [--ref REF.fa] [-t N] [--min-mapq N] [--min-baseq N] [--trace LIST]
```

mtDNA variants with their level and the haplogroup. `TREE_DIR` is the unpacked PhyloTree folder ([data](daten.md)). Writes `OUTPREFIX.mt.json`, `.mt.tsv`, `.mt.hsd`, the result page `OUTPREFIX.html` and the [run log](protokoll.md).

| option | meaning |
|---|---|
| `--ref REF.fa` | reference FASTA with `.fai`, needed for CRAM |
| `-t N` | threads for unpacking CRAM/BAM (default all cores); the result is the same for every N |
| `--min-mapq N` | reads below this mapping quality are not used (default 20) |
| `--min-baseq N` | bases below this quality are not counted (default 20) |
| `--trace LIST` | follow subjects in the log, e.g. `16189C,73G` (also `LOCI_TRACE`) |

`LOCI_MT_WINDOWS=0` reads the hard regions from the pileup alone ([method](verfahren.md)).

## loci-wgs y

```
loci-wgs y INPUT.bam|INPUT.cram TREE.json POSITIONS.txt OUTPREFIX [--ref REF.fa] [-t N] [--min-mapq N] [--min-baseq N] [--trace LIST]
```

Y haplogroup from the state of every known Y-SNP. `TREE.json` and `POSITIONS.txt` are the YFull tree and marker list ([data](daten.md)). Writes `OUTPREFIX.y.json`, `.y.tsv`, the result page `OUTPREFIX.html` and the run log. Options as for `mt`.

## loci-wgs repeats

```
loci-wgs repeats INPUT.bam|INPUT.cram OUTPREFIX --ref REF.fa [--catalog CATALOG.json] [--sex male|female] [-t N]
```

Repeat lengths at the 31 loci of the built-in catalog (the GRCh38 catalog of ExpansionHunter: HTT, FMR1, C9ORF72, ATXN1-10, DMPK, ...) or of a catalog in the same format. Writes `OUTPREFIX.repeats.json`, `.repeats.tsv` and the run log. In development: not yet compared with ExpansionHunter.

The genotype weighs every read by where reads can start: an allele near the read length leaves few spanning reads and many flanking reads up to its length. `LOCI_STR_POS=0` genotypes from the spanning reads first, as before this model (output then identical).

| option | meaning |
|---|---|
| `--ref REF.fa` | reference FASTA with `.fai` (needed: the flanks of each repeat come from it) |
| `--catalog FILE` | another catalog (ExpansionHunter JSON format) |
| `--sex male|female` | one chrX allele for men; without it the sex comes from the reads of the chrX loci against the autosomal loci (`LOCI_STR_SEX=0`: only reads holding a flank) |

## loci-wgs html

```
loci-wgs html PREFIX
```

Writes the result page `PREFIX.html` again from `PREFIX.mt.json`, `PREFIX.y.json` and their run logs, as far as they exist (e.g. after an update of the program). `mt` and `y` write it at the end of every run, so with one prefix for both parts the page shows both. First language from `LOCI_LANG` (de/en) or `LANG`; the page switches language and the tabs Result/Details also without JavaScript.

## loci-wgs diag

```
loci-wgs diag PREFIX
```

Packs the run logs (`PREFIX.mt.log.*`, `PREFIX.y.log.*`, as far as they exist) and the program version into `PREFIX.diag.tar` for a bug report. No reads and no results are included.

## loci-wgs mcp

```
loci-wgs mcp
```

Starts the [MCP server](mcp.md) on standard input and output.

## loci-wgs pgx

```
loci-wgs pgx INPUT.bam|INPUT.cram DEFS_DIR OUTPREFIX --ref REF.fa [--genes CYP2C19,CYP2C9] [-t N]
```

Star alleles of pharmacogenes from the allele definition files of PharmCAT in `DEFS_DIR` (`GENE_translation.json`; CYP2B6, CYP2C19, CYP2C9, CYP3A4, CYP3A5, CYP4F2, DPYD, G6PD, NAT2, NUDT15, SLCO1B1, TPMT, UGT1A1, VKORC1 and others). Every read over a defined position is compared with each allele placed between the reference bases around it (SNVs, indels and the UGT1A1 TA repeat alike); the diplotype is the pair of named alleles that explains the reads best, diplotypes that explain them equally are listed. The two reads of a pair count together, which phases nearby variants (`LOCI_PGX_PHASE=0`: each position on its own, as before). Writes `OUTPREFIX.pgx.json`, `.pgx.tsv` and the run log. CYP2D6 also reads every read over CYP2D6, CYP2D7 and their flanks for the copy number (one copy: the other allele is *5; none: *5/*5; `LOCI_PGX_CYP2D6_CN=0`: two copies, as before). In development: duplications and the hybrids *36, *68 and *13 are not named yet.
