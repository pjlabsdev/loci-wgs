# Output

## PREFIX.json (schema genome.loci-wgs.v1)

The summary of `loci-wgs all`: `state` (`done`, `partial` when a part failed, `failed`), `sex`, per part its `state` (`done`, `failed`, `skipped`), seconds, result and log file and, if it failed, `error` with code, message, cause and what to do; and the `results` in short: mtDNA and Y haplogroup, copies per repeat, diplotype per gene. A value that does not exist (the Y haplogroup of a woman) is `null`.

## PREFIX.report.json (schema genome.report.v1)

The report part, see [report part](bericht.md).

## PREFIX.mt.json (schema genome.loci-wgs.mt.v1)

| field | meaning |
|---|---|
| `contig` | name of the mtDNA in the input |
| `reads` | reads looked at, used and dropped by reason |
| `mean_depth` | mean usable reads per position |
| `depth_per_100bp` | mean usable reads of each 100 bases (the last block has 69), for the figure of the page |
| `not_covered` | positions with fewer than 10 usable reads |
| `variants` | every called variant: position, kind (snv, ins, del), PhyloTree notation, level, depth, reads per strand, in the profile, heteroplasmy |
| `profile` | the polymorphisms used for the haplogroup, after the alignment rules |
| `rules_applied` | alignment rules of the tree that changed the profile |
| `haplogroup` | tree, best haplogroup with score and weights, the next five, `missing` and `extra` polymorphisms, and `path`: the nodes from the root to the haplogroup with each polymorphism, its weight, whether the sample shows it (`found`) and whether it is left out of the score (`not_scored`: hotspot or not covered) |

## PREFIX.mt.tsv

One line: sample, haplogroup, score, mean depth, positions not covered, missing and extra polymorphisms.

## PREFIX.mt.hsd

The profile in the hsd format of Haplogrep, to classify the same calls with Haplogrep 3.

## PREFIX.y.json (schema genome.loci-wgs.y.v1)

| field | meaning |
|---|---|
| `reads` | reads looked at, used and dropped by reason |
| `markers_total`, `markers_covered` | markers in the list and with enough reads |
| `markers_derived`, `markers_ancestral`, `markers_unclear` | their states |
| `best` | (`null` without a Y chromosome) haplogroup with score, derived and ancestral markers on its path, depth |
| `runners_up` | the next five nodes |
| `path_markers` | derived markers on the path: node, marker, derived reads, ancestral reads |
| `path_conflicts` | ancestral markers on the path, same columns |

## PREFIX.y.tsv

One line: sample, haplogroup, score, markers covered, derived, ancestral, conflicts on the path.

## PREFIX.html

The result page of all parts run with the same prefix, built only from the result files and the run logs: tab *Result* with the key findings and how certain each is, the limits, the haplogroups, the mtDNA figure (variants over the depth), the path in the tree with found and missing polymorphisms, the heteroplasmies with their 95 % interval, the Y markers per node of the path and the repeat lengths per allele with their interval; tab *Details* with all variants, the repeat calls and their reads per copy number, the hard regions read as sequences, the next haplogroups, the Y markers against the path, the reads, the decisions of the program and the parameters. German and English; switches work without JavaScript; prints with page numbers.


## Repeats: PREFIX.repeats.json and PREFIX.repeats.tsv

Schema `genome.loci-wgs.repeats.v1`: catalog, sex (`male`, `female`, or `unknown` when chrX or the autosomes have too few reads; and where it came from), and per locus the contig, the reference start and end of its repeats, the ploidy, the reads holding the left flank (`flank_depth`) and per repeat:

- `genotype`: copies of the unit per allele (one allele on chrY and on chrX in men)
- `motifs` (RFC1 only): reads per five-base unit they repeat, units with at least 2 reads
- `evidence`: `spanning` (every allele seen whole in reads), `flanking` (an allele longer than the spanning reads, from reads that hold one flank) or `in_repeat` (with reads inside the repeat)
- `support`: spanning reads per allele; `reads`: spanning, flanking and inside reads used, and `foreign`: flanking reads of another sequence than every spanning read (only when there are any)
- `spanning_copies` and `flanking_copies`: copies per read (flanking reads give lower bounds)
- `lod`: log10 likelihood of the genotype over the next best
- `ci`: per allele the copies within 95 % (0.83 log10 units) of the best, the other allele kept; wide for alleles seen only in flanking reads (not written with `LOCI_STR_POS=0`)
- `open_end` (only when it applies to an allele): per allele `true` when its interval reaches lengths no read can span; the interval then has no upper end, whatever the second number in `ci` says
- `more` (only when there is one): lengths beside the genotype that at least 3 spanning reads and 10 % show, more than stutter explains (copies: reads). The sample then has more than two lengths, as in a mosaic of cells or with reads of a sister gene (NOTCH2NL)

The TSV holds one line per repeat: sample, locus, variant, unit, reference copies, genotype, evidence and the three read counts.

## Pharmacogenes: PREFIX.pgx.json and PREFIX.pgx.tsv

Schema `genome.loci-wgs.pgx.v1`: the allele definitions used and per gene:

- `diplotype`: the two star alleles, for CYP2D6 with copies and hybrids (`*2x2`, `*36+*10`, `*68+*4`); for genes reported as combinations (`combination`: DPYD, CACNA1S, CFTR, RYR1) the first lists the variants on both chromosomes and the second also those on one (an allele only in the first lies on the other chromosome than the larger allele with the same variant)
- `phenotype`: phenotype of the diplotype as PharmCAT assigns it (when the data folder holds the phenotype files), not given for a CYP2D6 hybrid without its partner allele, for *13 or with three alleles
- `lod`: log10 likelihood over the next diplotype that differs; `equal`: diplotypes that explain the reads as well (phase unknown); `equal_odds`: for each of them how many times more often the call is expected from the allele counts of 1000 Genomes (not for CYP2D6 with copies or hybrids; `LOCI_PGX_ODDS=0`: left out); `alternatives`: the next five with their distance
- `unexplained`: positions whose reads the diplotype does not explain (a variant no named allele has); `low_coverage`: positions with fewer than 5 reads
- `untested` and `read_as` (only when the gene is not determined): alleles that would change the phenotype and that the reads cannot rule out, because their own positions have fewer than 5 reads. `diplotype` is then `?`, `?`, there is no `phenotype`, and `read_as` holds the diplotype the other positions look like (`LOCI_PGX_UNTESTED=0`: the gene is named all the same)
- `variants`: per defined position the VCF alleles, the reads per allele, the genotype and its quality; `other_reads` (when there are any): reads that show neither, as another base stands there. They count for `low_coverage`, not for the genotype
- `copy_number` (CYP2D6 only): `total_depth` copies of CYP2D6 + CYP2D7 from depth and `total` its whole number, `body_reads` reads with the CYP2D6 and with the CYP2D7 base at the differing positions of the gene body, `cyp2d6` copies with the CYP2D6 body (one: the second allele is *5; none: *5/*5), `exon9` and `exon1` copies with these ends of CYP2D6 (fewer exon 9: *36; more exon 1: *68), `unnamed` hybrid copies without a partner allele, *13 included (only with more than two copies or a hybrid), `or` a second pair of total and CYP2D6 copies that fits nearly as well (only when there is one)
- `three` (CYP2D6 only, when it applies): three different alleles that explain the reads far better than the two of the diplotype

The TSV holds one line per gene: sample, gene, diplotype, LOD, equal diplotypes, unexplained positions and the number of low-coverage positions.
