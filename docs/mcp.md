# MCP server

`loci-wgs mcp` is a Model Context Protocol server on standard input and output (JSON-RPC 2.0, one message per line). It runs loci-wgs on this computer and shows the same data as the result files and the [run log](protokoll.md). Nothing goes over the network. Resources: the manual pages (`loci-wgs://manual/NAME`) and the files of the runs it started.

## run_start

Starts a run. `part` (all, mt, y, repeats or pgx), `input` (BAM/CRAM), `prefix`, `data` (all: the folder of `loci-wgs setup`), `tree` (mt: tree folder; y: tree.json; pgx: folder of the allele definitions), `markers` (y: marker list), optional `reference` (needed for CRAM and for all, repeats and pgx), `catalog` and `sex` (repeats), `genes` (pgx), `threads`, `trace`. Returns a `run_id`.

## run_status

State (running, finished, failed, cancelled), last step, progress and the error with its code. By `run_id` or by `prefix`.

## run_cancel

Stops a run this server started. Partial files stay. The only changing action.

## result_read

`part` all: the [report part](bericht.md) `PREFIX.report.json`. Otherwise the result `PREFIX.mt.json`, `PREFIX.y.json`, `PREFIX.repeats.json` or `PREFIX.pgx.json` (`part`).

## log_read

Events of the run log, filtered by kind, step, contained text and sequence number.

## explain

Everything the run recorded about a subject: `haplogroup`, `notation`, a repeat (`HTT`) or a pharmacogene (`CYP2C19`): its call with the reads behind it, or a traced polymorphism or marker.

## version

Version, commit and the schemas loci-wgs writes.
