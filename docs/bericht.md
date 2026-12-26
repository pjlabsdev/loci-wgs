# Report part

`PREFIX.report.json` (schema `genome.report.v1`) presents the results of a run, for the overall report of Genome and for every other reader that must not compute anything itself. `loci-wgs all` writes it; `loci-wgs report PREFIX` writes it again. It is derived only from the result files and run logs under the prefix. Research use only: it names what was measured and how certain that is, it does not diagnose.

| field | content |
|---|---|
| `head` | tool, version, commit, sample, input, data versions, date, run time, result file with its CRC-32, notice |
| `findings` | the statements, each with `certainty` and the place in the result file it comes from (`source`) |
| `results` | tables and a chart: heteroplasmies, mtDNA depth, repeats, pharmacogenes |
| `quality` | measures with their requirement and whether it is met |
| `limits` | what the results cannot tell |
| `messages` | every text in German and English (Fluent syntax); the fields above hold keys and arguments |

## How certain a finding is

| `certainty.level` | meaning |
|---|---|
| `certain` | the data settle it: the reads are unambiguous and enough |
| `partial` | the best answer, with a reservation that `certainty.text` names |
| `none` | not determined: shown so that nobody takes the missing answer for a normal one |

Rules:

- mtDNA and Y haplogroup are `certain` from a score of 0.8 (mtDNA, 20 reads deep) and 0.9 (Y, half of the markers read). A woman has no Y haplogroup; a man, or a file whose sex the reads do not show, without enough markers has none *determined*.
- Repeats are judged by the whole 95 % interval of each allele, not by its best length. All of it in the normal range: normal. All of it in the disease range: `partial`, because lengths beyond the reads are estimates and must be confirmed with another method. An interval that reaches into the disease range or has no upper end (`open_end`, shown as ≥): `none`, the disease range is not excluded. The same holds when a further length of several reads (`more`, shown as + 19 (4 Reads)) lies in it. The disease range starts at the lowest length reported in patients; where not every carrier falls ill up to a certain length (HTT, TBP, ATXN7, AR, PHOX2B, ATXN10, PPP2R2B), the finding says so. The ranges are listed in the table and come from the source named in [data](daten.md).
- RFC1 is assessed by the unit of its reads: none of the units linked to CANVAS, one beside another unit (carrier), or only such a unit. The level is never above `partial`, as short reads show neither the length nor which allele a read is from.
- Another diplotype that fits the reads as well stands with its odds from the allele frequencies: `*4/*9 (1:490)` is expected 490 times less often than the one named. The odds change neither the diplotype nor its level.
- Pharmacogenes are `certain` when no other diplotype explains the reads as well (or all of them have the same phenotype), no position is short of reads, no variant is left over and the lead is at least 2 log10 units. CYP2D6 is never more than `partial`: its share of parent-child agreement stands beside it. A hybrid gene without the allele it usually comes with makes it `none`. A gene is `none` as well when too few reads leave an allele open that would change the phenotype: the finding then names no diplotype and no phenotype, and its note says how many positions lack reads, which alleles stay open and what the other positions look like.
- A part that failed gives a finding `part-NAME` with its [error code](fehlercodes.md).

The column *agreement in families* of the tables is the measured share of 200 trios of the 1000 Genomes Project in which the result of the child fits its parents (`validation/results`).
