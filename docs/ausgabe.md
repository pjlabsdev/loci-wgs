# Output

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
| `best` | haplogroup with score, derived and ancestral markers on its path, depth |
| `runners_up` | the next five nodes |
| `path_markers` | derived markers on the path: node, marker, derived reads, ancestral reads |
| `path_conflicts` | ancestral markers on the path, same columns |

## PREFIX.y.tsv

One line: sample, haplogroup, score, markers covered, derived, ancestral, conflicts on the path.

## PREFIX.html

The result page of both parts, built only from the files above and the run logs: tab *Result* with the haplogroups, the mtDNA figure (variants over the depth), the path in the tree with found and missing polymorphisms, the heteroplasmies with their 95 % interval and the Y markers per node of the path; tab *Details* with all variants, the hard regions read as sequences, the next haplogroups, the Y markers against the path, the reads, the decisions of the program and the parameters. German and English; switches work without JavaScript; prints with page numbers.

