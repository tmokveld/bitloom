# Bitloom

Bitloom is a Rust library for sequence seeding and indexing. The first implementation provides **packed DNA k-mers**. It scans borrowed bytes without heap allocation, unsafe code or dependencies. Use it independently of any aligner or index.

## Rust API

With Rust 1.91.1 or newer, add `bitloom = { path = "../bitloom" }` to the dependencies of a neighboring crate. Run `cargo doc --locked --open` here for the full API.

```rust
use bitloom::kmer::{DnaKmer, DnaKmers, Error, Strand};

fn main() -> Result<(), Error> {
    let read = b"aAcNGTT";
    let mut words = DnaKmers::new(read, 3)?;
    let (start, first) = words.next().unwrap();
    assert_eq!(start, 0);
    assert_eq!(first.bits(), 1); // 00 00 01

    let (start, second) = words.next().unwrap();
    assert_eq!(&read[start..start + second.k()], b"GTT");
    assert_eq!(second.canonical(), (first, Strand::Reverse));
    assert_eq!(words.next(), None);

    let mut buffer = [0; DnaKmer::MAX_K];
    let restored = DnaKmer::from_bits(first.bits(), first.k())?;
    assert_eq!(restored.reverse_complement().decode(&mut buffer), b"GTT");
    Ok(())
}
```

- **One word:** `DnaKmer::encode` requires 1–32 bases. It checks length first, then reports the first invalid byte and its offset. Decoding and display use uppercase ASCII.
- **One record:** `DnaKmers::new` returns every valid overlapping window in one pass, with zero-based starts in the original slice. A, C, G and T accept either ASCII case. Anything else, including N, U, whitespace and non-ASCII bytes, breaks the run. Remove file formatting first and scan records separately.
- **Consuming a scan:** `words.fold(init, |acc, (start, word)| ...)` visits every remaining hit in order, even after earlier calls to `next()`. It consumes the iterator. Use `next()` or `find()` when you need to stop early and resume.
- **One key per strand pair:** `canonical()` chooses the lexicographically smaller spelling and reports `Forward`, `Reverse` or `Palindrome` relative to the input. It never changes coordinates.
- **Storage:** A=00, C=01, G=10 and T=11. The last base occupies the low two bits. Keep k alongside raw bits: `A` and `AA` both encode as zero. Every `u64` is a valid 32-mer; there is no reserved missing value.

## Local development

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
cargo test --locked --release
cargo test --locked --doc
cargo +1.91.1 test --locked
cargo +1.91.1 test --locked --release
```

The [local benchmark](tools/kmer-bench/README.md) has a separate manifest and lockfile. It checks results before timing re-encoding, rolling iteration and canonicalization on the same records.

```sh
cargo bench --locked --manifest-path tools/kmer-bench/Cargo.toml --bench kmers
```

## Scope

Seeding and indexing are independent directions. Future seed selectors should not require an index, and a full-text index should be usable without extracting seeds. Index construction and querying should be separate operations. Packed sequences, further seed families, indexes, exact and approximate search, and candidate discovery are not implemented yet.

[MIT license](LICENSE)
