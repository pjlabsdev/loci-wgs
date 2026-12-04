# Method

## Shared core

- **Reading a region.** Only the reads of the wanted contig are read through the BAM/CRAM index. CRAM containers are unpacked on several threads; the reads reach the pileup in file order, so the result does not depend on the thread count.
- **Read filter.** Secondary, supplementary, duplicate and QC-failed reads are dropped, as are reads with mapping quality below 20. Every dropped read is counted in the run log.
- **Pileup.** Per position and strand the count of A, C, G, T and deletions (bases with quality at least 20), plus every insertion and deletion with its exact place and content.

## mtDNA

- **Variants.** A substitution, insertion or deletion is reported when it reaches 50 % of the reads at its place (it then enters the haplogroup profile) or, as heteroplasmy, when it lies between 3 % and 97 % with at least 3 reads on each strand. Positions with fewer than 10 usable reads count as not covered.
- **Notation.** Insertions and deletions are shifted to the 3' end of their repeat, the convention of PhyloTree, so that the same event gets the same name wherever the aligner placed it (`309.1C`, `523d 524d`). The alignment rules of the tree (`rules.csv`) then replace known alternative notations.
- **Hard regions as sequences.** In seven short regions the aligner places the same event in different ways and the pileup splits it (C runs 303-315, 956-965, 16184-16193; AC repeat 515-524; 568-573, 5895-5899, 8270-8289). Here every read that spans the whole region with good base quality gives its sequence. Each sequence of at least 3 % of these reads is named with polymorphisms the tree knows (an insertion of one repeated base also in its other lengths, `965.1CCC`); when several sets of names give the same sequence (`16188T 16189C` = `16187d 16193.1C`), the set the tree expects for the haplogroup from the pileup calls, on its path or below it, wins, then the smaller set. A name's level is the share of spanning reads whose sequence carries it, so `16189C` stays in the profile when the C run behind it varies in length. Without a matching set the sequence is aligned to the reference. With fewer than 10 spanning reads the pileup calls are kept. `LOCI_MT_WINDOWS=0` switches this off (output then identical to the pileup-only calls).
- **Haplogroup.** For every node of PhyloTree 17 the phylogenetic weights of the polymorphisms on its path from the root are summed: expected, and found (expected and present in the sample). score = (found / sample + found / expected) / 2, the Kulczynski measure of Haplogrep 2 and 3. Polymorphisms unknown to the tree weigh nothing; hotspots (e.g. `315.1C`, `16519C`) are left out; back mutations (`X!`) take the polymorphism off the path again. Ties keep the node that comes first in the tree file. The result lists the polymorphisms the haplogroup expects but the sample lacks, and those the sample has beyond it.

## Y chromosome

- **Marker state.** At every marker of the list the reads with the derived and the ancestral base are counted. Derived when at least 90 % of these reads (and at least 2) show the derived base, ancestral when at most 10 % do, otherwise unclear. A site listed under several names counts once per node.
- **Haplogroup.** For a node n with the path P from the root: support = derived markers on P, against = ancestral markers on P, all = derived markers anywhere. score = (support / (support + against) + support / all) / 2. The best node has the highest score; ties go to the deeper node. The result lists the derived markers on the path and the ancestral ones (conflicts).
