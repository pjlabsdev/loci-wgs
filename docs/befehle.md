# Commands

All commands read an indexed BAM or CRAM aligned to GRCh38 (for the mtDNA part any build whose chrM is the rCRS). Only the needed contig is read. A file without index is read whole (slow for a genome).

## loci-wgs mt

```
loci-wgs mt INPUT.bam|INPUT.cram TREE_DIR OUTPREFIX [--ref REF.fa] [-t N] [--min-mapq N] [--min-baseq N] [--trace LIST]
```

mtDNA variants with their level and the haplogroup. `TREE_DIR` is the unpacked PhyloTree folder ([data](daten.md)). Writes `OUTPREFIX.mt.json`, `.mt.tsv`, `.mt.hsd` and the [run log](protokoll.md).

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

Y haplogroup from the state of every known Y-SNP. `TREE.json` and `POSITIONS.txt` are the YFull tree and marker list ([data](daten.md)). Writes `OUTPREFIX.y.json`, `.y.tsv` and the run log. Options as for `mt`.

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
