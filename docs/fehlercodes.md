# Fehlercodes

Jeder Abbruch von loci-wgs hat einen festen Code. Er steht auf stderr und im Protokoll (`PREFIX.log.jsonl`, Ereignis `error`). Ein Code behält seine Bedeutung; neue Fälle bekommen neue Nummern.

| Code | Was | Ursache | Was tun |
|---|---|---|---|
| LO-E001 | wrong command line | too few arguments or an unknown option | run loci-wgs without arguments to see the usage lines |
| LO-E010 | input file not found | a BAM, CRAM or reference path does not exist | check the path; paths with spaces must be quoted |
| LO-E013 | input not readable as BAM/CRAM | the file is not a BAM or CRAM, is cut short, or a CRAM lacks its reference | check the file with samtools quickcheck; for CRAM give the reference FASTA with --ref |
| LO-E017 | reference missing for CRAM | the CRAM file needs the reference FASTA it was compressed against, with its .fai index | give the reference FASTA with --ref and create its index with samtools faidx |
| LO-E019 | unsupported reference build | chrM is not the rCRS (16569 bases, e.g. hg19 Yoruba chrM) or chrY is not GRCh38 | give reads aligned to GRCh38 (or another build with rCRS as chrM for the mtDNA part) |
| LO-E020 | results cannot be written | the output folder does not exist or is read-only, or the disk is full | choose a writable folder with free space as OUTPREFIX |
| LO-E030 | tree or marker data missing | the folder of the mtDNA tree (tree.xml, weights.txt, rcrs.fasta) or the Y tree and marker list cannot be read | download the data as described in docs/daten.md and give their paths |
| LO-E031 | too few reads | chrM has (almost) no usable reads, or chrY has none (a sample without Y chromosome) | give whole-genome reads; for women the Y part reports no haplogroup |
| LO-E099 | internal error | a state the program does not expect (a bug) | send the diagnostic package (loci-wgs diag PREFIX) with a description to the issue tracker |
