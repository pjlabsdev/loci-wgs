# Data

loci-wgs ships no trees or marker lists: they have their own terms and are downloaded once by the user.

## mtDNA: PhyloTree 17.2 (rCRS)

The tree in the form Haplogrep 3 uses it (`tree.xml`, `weights.txt`, `rules.csv`, `rcrs.fasta`, `tree.yaml`):

```
curl -LO https://github.com/genepi/phylotree-rcrs-17/releases/download/17.2/phylotree-rcrs-17.2.zip
unzip phylotree-rcrs-17.2.zip -d phylotree-17.2
```

Give the folder `phylotree-17.2` as `TREE_DIR`. Sources: van Oven M. (2015) PhyloTree Build 17; Weissensteiner H. et al. (2016) HaploGrep 2.

## Y chromosome: YFull tree and marker list

The tree (`tree.json`) and the GRCh38 marker list (`new_positions.txt`) as Yleaf distributes them:

```
curl -LO https://raw.githubusercontent.com/genid/Yleaf/master/yleaf/data/hg_prediction_tables/tree.json
curl -LO https://raw.githubusercontent.com/genid/Yleaf/master/yleaf/data/hg38/new_positions.txt
```

Sources: YFull tree; Ralf A. et al. (2018) Yleaf.

## Repeats: ExpansionHunter variant catalog

Built in (`src/repeats/catalog_grch38.json`, the GRCh38 catalog of ExpansionHunter, Apache License 2.0, Illumina). Another catalog in the same JSON format can be given with `--catalog`. Source: Dolzhenko E. et al. (2019) ExpansionHunter.

## Pharmacogenes: PharmCAT allele definitions

One file per gene (`GENE_translation.json`) from the PharmCAT repository, built by PharmGKB/ClinPGx from CPIC and PharmVar:

```
mkdir pgx-defs && cd pgx-defs
for g in ABCG2 CACNA1S CFTR CYP2B6 CYP2C19 CYP2C9 CYP3A4 CYP3A5 CYP4F2 DPYD G6PD IFNL3 NAT2 NUDT15 RYR1 SLCO1B1 TPMT UGT1A1 VKORC1; do
  curl -LO https://raw.githubusercontent.com/PharmGKB/PharmCAT/development/src/main/resources/org/pharmgkb/pharmcat/definition/alleles/${g}_translation.json
done
```

Give the folder as `DEFS_DIR`. Sources: Sangkuhl K. et al. (2020) PharmCAT; CPIC; PharmVar.
