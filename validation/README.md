# Validation

Every number about the quality of loci-wgs comes from `loci-wgs-validate` on the data listed here. Nothing in this folder comes from the tools loci-wgs replaces: the truths are family relations and calls made from other sequence data.

## Truths

| part | truth | why it is independent | file |
|---|---|---|---|
| mtDNA | mother and child have the same haplogroup (the mtDNA is inherited from the mother without recombination) | family relations of the 1000 Genomes pedigree, not a tool result | `data/mother_child_trios.tsv` (child, father, mother, sex of child, population) |
| Y | father and son have the same haplogroup | 1000 Genomes pedigree | `data/father_son.tsv` (father, son) |
| repeats | a child carries one allele of each repeat from the mother and one from the father (a son only the mother's on chrX) | 1000 Genomes pedigree | `data/mother_child_trios.tsv` (development), `data/str_check_trios.tsv` (check: 100 other trios, all populations) |
| pharmacogenes | each gene's diplotype of the child holds one star allele of the mother's and one of the father's (Mendel; phase-equal diplotypes counted separately) | 1000 Genomes pedigree | the trios of repeats; GeT-RM consensus diplotypes follow |
| Y | the deepest SNP Poznik et al. 2016 observed in the same man must lie on the path of the haplogroup | low-coverage and exome data of 1000 Genomes phase 3, other calls and other tree | `data/poznik2016_y.txt` (file `1000Y.sample_level_haplogroup_calls.ver4b.txt` of Poznik et al. 2016, Nat Genet 48:593) |

For the mtDNA the expected but missing polymorphisms (`missing`) and the polymorphisms the haplogroup does not explain (`extra`) are counted as well: a better variant call lowers both without changing correct haplogroups.

## Samples

- 1000 Genomes 30x high-coverage CRAMs on GRCh38 (Byrska-Bishop et al. 2022), only chrM or chrY fetched (`data/urls.tsv`).
- mtDNA: 252 samples (`data/mt_samples.txt`): the 100 mother-child trios and 52 unrelated samples of all populations.
- Y: 174 men (`data/y_samples.txt`): the 49 father-son pairs and men with a call in Poznik et al. 2016.
- Repeats: the 31 loci of the built-in catalog, only the CRAM containers within 1 kb of them fetched (`data/str_regions.tsv`, CRAI reference id and 1-based range; `scripts/fetch_loci.py`). Development: the 100 trios of `data/mother_child_trios.tsv` (299 samples); check: the 100 trios of `data/str_check_trios.tsv` (300 samples, none in a development trio). Sex from the pedigree (`--sex`). Beside the catalog, each extract holds the places the log of a first run names under `homes` (reads of long alleles placed on other chromosomes).
- Pharmacogenes: 21 of the 22 genes of the PharmCAT allele definitions (F2 and F5 fetched and run on their own, their entries added to the `genes` of each `PREFIX.pgx.json`); CYP2D6 on its own from chr22:42,060,000-42,200,000 (CYP2D6, CYP2D7 and flanks for the copy number), the same 599 samples and trios as the repeats; CRAM containers of the gene regions (`data/pgx_regions.tsv`: CRAI reference id, start, end, gene).
- Development set: `data/dev.txt` (52 samples). Changes are tuned on it; the rest is the check set and reported separately (column `set`). Neither is unseen: claims for a release need a new, frozen set.

## Commands

```
# data (about 30 MB per sample for chrM, 60 MB for chrY)
validation/scripts/fetch.sh validation/data/mt_samples.txt 24 kg/mt
validation/scripts/fetch.sh validation/data/y_samples.txt 23 kg/ychr

# loci-wgs on every sample (trees and markers as in docs/daten.md, REF = GRCh38 with chrM and chrY)
for s in $(cat validation/data/mt_samples.txt); do loci-wgs mt kg/mt/$s.cram phylotree-17.2 out/$s --ref REF.fa -t 1; done
for s in $(cat validation/data/str_samples.txt); do loci-wgs repeats kg/str/$s.cram outs/$s --ref REF.fa -t 1 --sex male|female; done   # sex from the pedigree
for s in $(cat validation/data/str_samples.txt); do loci-wgs pgx kg/pgx/$s.cram DEFS outp/$s --ref REF.fa -t 1 --genes ABCG2,CACNA1S,CFTR,CYP2B6,CYP2C19,CYP2C9,CYP3A4,CYP3A5,CYP4F2,DPYD,F2,F5,G6PD,IFNL3,NAT2,NUDT15,RYR1,SLCO1B1,TPMT,UGT1A1,VKORC1; done   # DEFS = PharmCAT GENE_translation.json files
for s in $(cat validation/data/y_samples.txt); do loci-wgs y kg/ychr/$s.cram tree.json new_positions.txt outy/$s --ref REF.fa -t 1; done

# the tables
loci-wgs-validate mt out --trios validation/data/mother_child_trios.tsv --dev validation/data/dev.txt --out validation/results/2026-12/mt.tsv
loci-wgs-validate repeats outs --trios validation/data/mother_child_trios.tsv --check validation/data/str_check_trios.tsv --out validation/results/2026-12/repeats.tsv --per-locus validation/results/2026-12/repeats_loci.tsv --units validation/results/2026-12/rfc1_units.tsv
loci-wgs-validate pgx outp --trios validation/data/mother_child_trios.tsv --check validation/data/str_check_trios.tsv --out validation/results/2026-12/pgx.tsv --per-gene validation/results/2026-12/pgx_genes.tsv
for s in $(cat validation/data/str_samples.txt); do loci-wgs pgx kg/d6/$s.cram DEFS outd6/$s --ref REF.fa -t 1 --genes CYP2D6; done   # kg/d6: the CYP2D6 line of data/pgx_regions.tsv
loci-wgs-validate pgx outd6 --trios validation/data/mother_child_trios.tsv --check validation/data/str_check_trios.tsv --out validation/results/2026-12/pgx_cyp2d6.tsv --per-gene /dev/null
loci-wgs-validate y outy --tree tree.json --positions new_positions.txt --truth validation/data/poznik2016_y.txt --pairs validation/data/father_son.tsv --dev validation/data/dev.txt --out validation/results/2026-12/y.tsv
```

Repeats are counted three ways: the exact copies, within one copy, and with the 95 % interval of each allele (`ci`; for ExpansionHunter its `GenotypeConfidenceInterval`). `--other ExpansionHunter=DIR` adds ExpansionHunter's `PREFIX.json` files.

`--base DIR` compares with the results of an earlier version (each changed haplogroup, missing and extra by name). `--other NAME=FILE` adds another tool's haplogroups (Haplogrep 3 `classify` output) to the mother-child table.

Pharmacogenes: `consistent` counts genes whose diplotype the parents can pass on; `consistent_with_equal` also accepts a diplotype the reads explain as well (`equal`, phase unknown). `--other Aldy=DIR` adds Aldy's `.aldy` files.

## Results

`results/2026-12/`: `mt.tsv`, `y.tsv`, `repeats.tsv` (`repeats_loci.tsv` per locus) `pgx.tsv` (`pgx_genes.tsv` per gene) and `pgx_cyp2d6.tsv` of the current version. Proportions carry their 95 % interval after Wilson.

`comparison.tsv` holds the runs against Haplogrep 3, Yleaf, ExpansionHunter and Aldy on one Mac (Apple M5, 16 GB, one thread, idle; time as the median of 10 samples run three times), with the loci-wgs commit measured.
