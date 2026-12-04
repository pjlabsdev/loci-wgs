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
