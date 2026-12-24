#!/bin/bash
# Fetch only chrM (reference id 24) or chrY (23) from the 1000 Genomes 30x CRAMs by HTTP range,
# for every sample of a list. Skips finished samples; failures go to OUTDIR/fetch.err.
# usage: validation/scripts/fetch.sh validation/data/mt_samples.txt 24 kg/mt
set -u
LIST=$1; IDS=$2; DIR=$3
HERE=$(cd "$(dirname "$0")" && pwd)
URLS="$HERE/../data/urls.tsv"
mkdir -p "$DIR"
one() {
  s=$1; [ -s "$DIR/$s.cram" ] && return
  u=$(grep -P "^$s\t" "$URLS" | cut -f2)
  python3 -I "$HERE/fetch_region.py" "$u" "$DIR/$s.cram" "$IDS" >/dev/null 2>>"$DIR/fetch.err" || echo "FAIL $s" >> "$DIR/fetch.err"
}
export -f one; export DIR IDS URLS HERE
xargs -P 4 -I{} bash -c 'one {}' < "$LIST"
