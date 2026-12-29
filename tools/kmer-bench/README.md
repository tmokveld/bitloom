# DNA scan throughput

Two benchmarks share their records and clock: `kmers` for scans of all k-mers and of masks, and `seeds` for minimizers and syncmers. Run them from the repository root with an idle machine. They use only the standard library and the local Bitloom crate, and have their own manifest, target directory and lockfile.

```sh
bench=tools/kmer-bench/Cargo.toml
cargo fmt --manifest-path "$bench" -- --check
cargo clippy --locked --manifest-path "$bench" --all-targets -- -D warnings
cargo +1.91.1 check --locked --manifest-path "$bench" --all-targets
rustc -Vv
mkdir -p target
cargo bench --locked --manifest-path "$bench" --bench kmers > target/kmers.csv
cargo bench --locked --manifest-path "$bench" --features simd --bench kmers > target/kmers-simd.csv
cargo bench --locked --manifest-path "$bench" --bench seeds > target/seeds.csv
cargo bench --locked --manifest-path "$bench" --features simd --bench seeds > target/seeds-simd.csv
```

Record the revision, CPU, compiler and `RUSTFLAGS` with the CSV. The bench profile uses thin LTO and one codegen unit. Compare runs using the same flags and hardware, preferably alternating binaries across several launches. `compare.py` does that with both benchmarks for this checkout and another revision, and reports the cases that changed by more than 10% in every lap:

```sh
python3 tools/kmer-bench/compare.py main --features simd
python3 tools/kmer-bench/compare.py main --features default simd
```

The second form also compares the two sets of features with each other. All binaries take turns, so their rates are from one machine. The [benchmark workflow](../../.github/workflows/benchmark.yml) runs it for each push to main and each pull request. `--save` keeps the rates of every lap.

Both revisions are timed with the benchmarks of this checkout. If one of these uses a function that the other revision does not have yet, its cases are left out and the report says so.

## K-mers and masks

| Operation | Per record |
|---|---|
| `repack` | Visit every overlapping slice and encode it from scratch. Skip invalid windows. |
| `rolling` | Construct `DnaKmers` and consume its positioned forward words. Same output as `repack`. |
| `fold` | Consume the same positioned forward words via `Iterator::fold` instead of a `for` loop. |
| `canonical` | Pull each word with a `for` loop and consume the smaller key and its orientation. |
| `canonical-fold` | Perform the same canonical reduction via `Iterator::fold`. |
| `batch` | Call `DnaKmerScanner::scan` for positions and forward words. |
| `canonical-batch` | Call `scan_canonical` for positions, canonical keys and strand. |
| `both-batch` | Call `scan_both` for the position and both words. |
| `build` | Allocate, pack and drop a record. No hits, so both window fields are blank. |
| `build-forward` | Allocate, pack, scan forward and drop the record. |
| `packed-forward` | Visit positioned forward words in a resident packed record. |
| `packed-canonical` | Visit positioned canonical keys and strands in a resident packed record. |
| `packed-both` | Visit each position and both words in a resident packed record. |
| `mask-forward`, `mask-both`, `mask-canonical` | Scan ASCII with a `SpacedScanner` for one mask. `canonical` skips windows with one valid strand. |
| `masks-forward`, `masks-both`, `masks-canonical` | The same for a set of four masks. |
| `packed-mask-*`, `packed-masks-*` | The same six on a resident packed record. |

The batch rows share one scanner per k and workload, constructed outside the clock from a k that the compiler does not know. Compare them to the corresponding fold rows in the same launch.

`packed-*` borrows an independently packed image per record. Construction is **outside** those clocks. Compare `build-forward` with `batch` for one complete forward pass starting with ASCII. The `build` row includes destruction; it is repeated under each k label even though the representation does not depend on k. For both-strand rows the checksum includes both words; the preflight checks both orientations at each position before timing.

Each pass folds keys and record-relative starts into a wrapping checksum, also including strand for canonical scans. Inputs, k and results pass through `black_box`. There is no output vector. Before timing, the harness checks the complete fold and batch streams against `next()`, checks all positions and words against re-encoding, compares canonical choices with a separately complemented byte sequence and checks all reductions. The library tests supply the independent packing oracle.

The masks have a weight of 22 and a span of 31, and k in their rows is the weight. Their scans are checked against `Mask::encode` on every window and on the complemented record.

For each operation both benchmarks warm up by doubling the number of passes until a sample takes at least 4 ms. They then rotate the order over as many rounds as there are operations: thirteen, twelve for masks and eight for seeds. They report rates from the median elapsed time. `Mbase/s` counts millions of **logical positions** per second, including invalid bytes and incomplete windows, not packed bytes read. `Mkey/s` counts millions of **emitted windows** per second, once per pair for both-strand scans and once per mask. Neither includes data generation, validation, parsing or I/O.

## Minimizers and syncmers

[Each operation](seeds.rs) writes the starts of its hits to a vector with `append_positions`. The vector and the scanner are kept from record to record.

| Operation | Scanner |
|---|---|
| `minimizer-forward`, `minimizer-canonical` | `new` of `MinimizerScanner` and `CanonicalMinimizerScanner` |
| `modulo-forward`, `modulo-canonical` | `modulo` of the same two, which selects fewer k-mers |
| `closed-forward`, `closed-canonical` | `closed` of `SyncmerScanner` and `CanonicalSyncmerScanner` |
| `open-forward`, `open-canonical` | `open` of the same two |

They run on `uniform`, `reads150` and `mixed-n` with two shapes: k=15 with w=10 or s=5, and k=31 with w=11 or s=21. The hash takes another path above 16 bases, and only the first window can have a draw between the strands. Records of 150 bases are near the length at which scanners change from one loop to another, so the loop they get differs between builds and shapes.

Before timing, all hits are checked against the documented rule, applied to one window at a time. Only the rates of one operation are comparable, since each selects other k-mers. `Mkey/s` counts hits.

## Fixed workloads

Masks are timed on `uniform` and `mixed-n`. [The generator](shared.rs) uses xorshift32 with seed `0x6b6d6572` and 307,200 input bytes per pass.

- `uniform`: one pseudorandom ACGT record, for `kmers` at k=1, 15, 31 and 32. The endpoints exercise the smallest and full-width masks.
- `reads150`: the same bytes as 2,048 separate 150-base reads, for `kmers` at k=31. No windows cross record boundaries.
- `mixed-n`: one mixed-case record with approximately 1% N, for `kmers` at k=31. A single break can remove 31 overlapping windows.
- `repeat`: alternating AT, only for `kmers` at k=32. Every word is a reverse-complement palindrome.

These are single-threaded, warm, synthetic scans. They measure neither whole-genome memory bandwidth nor performance on a particular sequencing platform. Small changes between runs are not evidence of a regression by themselves.
