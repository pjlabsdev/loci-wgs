# loci-wgs manual

loci-wgs reads special loci from whole-genome sequencing: the mtDNA (variants, heteroplasmy, haplogroup) and the Y chromosome (haplogroup), and also repeat lengths at disease loci and star alleles of pharmacogenes. Research use only.

- [Commands](befehle.md): `setup`, `all`, `mt`, `y`, `repeats`, `pgx`, `report`, `html`, `diag`, `mcp`
- [Method](verfahren.md): how variants are called and haplogroups chosen
- [Output](ausgabe.md): the result files and their schemas
- [Report part](bericht.md): `PREFIX.report.json`, what is certain and what is not
- [Data](daten.md): the trees and marker lists, and where to get them
- [Run log](protokoll.md): `PREFIX.log.jsonl` of `all`, `PREFIX.PART.log.jsonl` of each part, and their `.log.txt`
- [MCP server](mcp.md): `loci-wgs mcp` for Claude and other agents
- [Error codes](fehlercodes.md)
