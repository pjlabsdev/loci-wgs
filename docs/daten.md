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
