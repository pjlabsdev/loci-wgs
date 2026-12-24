# Run log

`loci-wgs all` writes `PREFIX.log.jsonl` with one step per part and, for a part that failed, a warning with its error code; each part keeps its own log. Every run of a part writes `PREFIX.mt.log.jsonl` or `PREFIX.y.log.jsonl` (one JSON event per line, schema `genome.log.v1`; one log per part, so both can share a prefix) and the same as `.log.txt` for people, line by line at once, so that an interrupted run stays readable. The log never holds read sequences or base qualities.

| kind | content |
|---|---|
| `header` | tool, version, commit, platform, command (file names only), all parameters, switches set and their defaults, inputs with size and CRC-32 |
| `begin`, `end` | a step with duration, peak memory and counts; the counts add up (reads in = used + every dropped reason) |
| `decision` | a choice the program took on its own, with reason and values: the haplogroup with its score and the runner-up, alignment rules applied |
| `trace` | details of a subject named with `--trace` or `LOCI_TRACE` (a polymorphism such as `16189C`) |
| `note`, `warn` | free text |
| `error` | the [error code](fehlercodes.md) with what, cause and what to do |
| `end_run` | success, total time, peak memory, files written |

`loci-wgs diag PREFIX` packs the log and the version into `PREFIX.diag.tar`.
