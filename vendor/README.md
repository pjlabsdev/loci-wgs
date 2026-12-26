# vendor

`noodles-fasta/`: noodles-fasta 0.68.0 (MIT, https://github.com/zaeleus/noodles), unchanged
except two lines:

- `src/record.rs`: `Record::into_sequence` (crate-private).
- `src/repository.rs`: `Repository::get` caches the sequence the adapter returns instead of a
  copy of it.

Why: for CRAM decoding loci-wgs hands noodles a reference that holds only the stretches the
chosen slices cover and zeros elsewhere (`src/input.rs`, `Windows`). Zeros that are never
written take no memory; the copy wrote them all. 1000G 30x repeats: peak memory 2.5 GB with
whole contigs, 345 MB with the stretches and the copy, see CHANGELOG for the number without it.

`noodles-fasta/` also: `src/record/sequence.rs`: a sequence may hold a stretch of a longer one,
from a 0-based offset on (`Sequence::with_offset`, `Sequence::offset`; 0 for every sequence noodles
builds itself).

`noodles-cram/`: noodles-cram 0.102.0 (MIT, https://github.com/zaeleus/noodles), unchanged except
for the changes for speed below and two places that read an external reference sequence: `src/record.rs` (bases of a record) and
`src/io/reader/container/slice.rs` (MD5 check of a slice) place a stretch by its offset.

Why: with an index loci-wgs gives each CRAM container a reference of its own that holds only the
stretch its slices cover (`src/input.rs`, `Stretch`). The buffer up to the contig end with zeros
elsewhere took no memory on Linux, but macOS made most of it resident (Mac, 1000G 30x repeats,
1 thread: 556 MB peak; Linux 26 MB). Every used stretch is still guarded by the slice MD5.

`noodles-cram/` also, for speed only (same records; callgrind, 1000G HG00189, 31 repeat loci:
14.0 G instructions before, 4.7 G with these and the changes in `src/`):

- `src/codecs/rans_4x8/decode.rs`, `decode/order_0.rs`, `decode/order_1.rs`: symbol tables only for
  the contexts that occur and filled by stretches, frequency and cumulative frequency side by side.
- `src/huffman.rs`: a symbol is decoded from the code lengths; the code book was built anew for
  every value.
- `src/container/compression_header.rs` and `src/io/reader/container/slice.rs`:
  `Slice::decode_blocks_without_quality_scores` leaves the block of the base qualities packed when
  nothing else lies in it (its checksum is still checked), for callers that do not use them.
