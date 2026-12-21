# Local DNA k-mer throughput

Run from the repository root with an idle machine. The harness uses only the standard library and the local Bitloom crate. It has its own manifest, target directory and lockfile.

```sh
bench=tools/kmer-bench/Cargo.toml
cargo fmt --manifest-path "$bench" -- --check
cargo clippy --locked --manifest-path "$bench" --all-targets -- -D warnings
cargo +1.91.1 check --locked --manifest-path "$bench" --all-targets
rustc -Vv
mkdir -p target
cargo bench --locked --manifest-path "$bench" --bench kmers > target/kmers.csv
cargo bench --locked --manifest-path "$bench" --features simd --bench kmers > target/kmers-simd.csv
```

Record the revision, CPU, compiler and `RUSTFLAGS` with the CSV. The bench profile uses thin LTO and one codegen unit. Compare runs using the same flags and hardware, preferably alternating binaries across several launches.

## What is timed

| Operation | Per record |
|---|---|
| `repack` | Visit every overlapping slice and encode it from scratch. Skip invalid windows. |
| `rolling` | Construct `DnaKmers` and consume its positioned forward words. Same output as `repack`. |
| `fold` | Consume the same positioned forward words via `Iterator::fold` instead of a `for` loop. |
| `canonical` | Pull each word with a `for` loop and consume the smaller key and its orientation. |
| `canonical-fold` | Perform the same canonical reduction via `Iterator::fold`. |
| `batch` | Call `DnaKmerScanner::scan` for positions and forward words. |
| `canonical-batch` | Call `scan_canonical` for positions, canonical keys and strand. |

The batch rows reuse one scanner per k and workload, constructed outside the clock. Compare them to the corresponding fold rows in the same launch. Without `--features simd` the batch rows call the scalar fold, so they also give a control for callback overhead.

Each pass folds keys and record-relative starts into a wrapping checksum, also including strand for canonical scans. Inputs, k and results pass through `black_box`. There is no output vector. Before timing, the harness checks the complete fold and batch streams against `next()`, checks all positions and words against re-encoding, compares canonical choices with a separately complemented byte sequence and checks all reductions. The library tests supply the independent packing oracle.

For each operation the harness warms up by doubling the number of passes until a sample takes at least 4 ms. It then rotates operation order over nine rounds and reports rates from the median elapsed time. `Mbase/s` counts millions of **input bytes** per second, including invalid bytes and incomplete windows. `Mkey/s` counts millions of **emitted words** per second. Neither includes data generation, validation, parsing or I/O.

## Fixed workloads

[The generator](bench.rs) uses xorshift32 with seed `0x6b6d6572` and 307,200 input bytes per pass.

- `uniform`: one pseudorandom ACGT record at k=1, 15, 31 and 32. The endpoints exercise the smallest and full-width masks.
- `reads150`: the same bytes as 2,048 separate 150-base reads at k=31. No windows cross record boundaries.
- `mixed-n`: one mixed-case record with approximately 1% N at k=31. A single break can remove 31 overlapping windows.
- `repeat`: alternating AT at k=32. Every word is a reverse-complement palindrome.

These are single-threaded, warm, synthetic scans. They measure neither whole-genome memory bandwidth nor performance on a particular sequencing platform. Small changes between runs are not evidence of a regression by themselves.
