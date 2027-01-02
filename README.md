# Bitloom

[![CI](https://github.com/tmokveld/bitloom/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/tmokveld/bitloom/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Bitloom is a Rust library for **packed DNA sequences, k-mers, spaced seeds, minimizers, syncmers and samples of k-mers**, and for finding where such seeds or patterns of any length occur, in records as well as in sequence graphs. Scan ASCII once or pack a record for repeated queries. Borrowed views and k-mer scans need no heap allocation. Bitloom forbids unsafe Rust in the crate and has no dependencies by default.

## Rust API

With Rust 1.91.1 or newer, add Bitloom to the dependencies in `Cargo.toml`. Run `cargo doc --open` in a checkout for the full API.

```toml
bitloom = { git = "https://github.com/tmokveld/bitloom" }
```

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
- **One key per strand pair:** `canonical()` chooses the lexicographically smaller spelling and reports `Forward`, `Reverse` or `Tie` relative to the input. It never changes coordinates.
- **Storage:** A=00, C=01, G=10 and T=11. The last base occupies the low two bits. Keep k alongside raw bits: `A` and `AA` both encode as zero. Every `u64` is a valid 32-mer; there is no reserved missing value.

## Whole-record scans

A `DnaKmerScanner` visits all hits of a record, ASCII or packed. It holds only k and can be shared. All callbacks visit starts in increasing order and reset at each record. `scan` skips reverse-complement work. `scan_both` returns both words at the same start, once even for a palindrome. `scan_canonical` returns the same key and strand as calling `canonical()` on each forward word.

```rust
use bitloom::kmer::{DnaKmerScanner, Error, Strand};

fn main() -> Result<(), Error> {
    let scanner = DnaKmerScanner::new(3)?;
    let mut hits = Vec::new();
    for record in [b"AACN".as_slice(), b"Ngtt"] {
        scanner.scan_canonical(record, |pos, key, strand| {
            hits.push((pos, key.bits(), strand));
        });
    }
    assert_eq!(hits, [(0, 1, Strand::Forward), (1, 1, Strand::Reverse)]);
    Ok(())
}
```

Enable `features = ["simd"]` on the dependency to use vector instructions through `wide`. They are selected at compile time (AArch64 NEON, x86 SSE2 and later, or WebAssembly SIMD128). `bitloom::backend()` names the choice. On x86-64, builds with BMI2, such as those for `target-cpu=x86-64-v3`, also use its PEXT instruction through `safe_arch`, for scans of masks with spans up to 32. This is the only choice made at run time: AMD CPUs before Zen 3 have a slow PEXT, and use vectors instead. Results do not depend on any of this.

It speeds up packing, minimizers, syncmers and scans of ASCII records and spaced masks, on AArch64 as well as on x86-64. Scans of packed records for contiguous k-mers gain little from it. Builds for x86-64 are limited to SSE2 by default. Pass `-C target-cpu=x86-64-v3` or `native` to allow AVX2, with which packing is a few times faster again.

For short-circuiting or resumable processing, prefer `DnaKmers`.

Scans are compiled into each caller, so every call adds roughly a second to an optimized build. Many scans in one function take longer than the same scans in functions of their own. If k is a constant, create the scanner from it where you scan: the compiler then drops the code for other lengths, and scans of blocks and short records need fewer instructions. `CodeScanner::specialize` does the same for a k that is only known at run time, for several more seconds per call. The gain is largest for small callbacks. Scans that pass single codes are as fast without it on longer records.

Keep the state of a callback in local variables of the function that scans, and write it back afterwards. Updating it through a `&mut` parameter can keep it in memory and slow a scan down several times.

### Codes, formats and blocks

`CodeScanner` has the same scans with bare `u64` codes. Its codes can follow other conventions: `format::{AcgtMsb, AcgtLsb, ActgMsb, ActgLsb}` select the digits of the bases and which end the first base occupies. `blocks`, `blocks_both` and `blocks_canonical` hand over eight starts at a time as an array, for callbacks that process several words together.

```rust
use bitloom::format::AcgtLsb;
use bitloom::kmer::{CodeScanner, Error};

fn main() -> Result<(), Error> {
    let scanner = CodeScanner::new(3)?;
    let mut sum = 0;
    scanner.blocks(b"AACNGTTGCA", |block| {
        sum += block.hits().map(|(_, code)| code).sum::<u64>();
    });
    assert_eq!(sum, 1 + 47 + 62 + 57 + 36);

    let mut first = None;
    scanner.format::<AcgtLsb>().scan(b"AAC", |_, code| first = Some(code));
    assert_eq!(first, Some(0b01_00_00));
    Ok(())
}
```

`hash::Mix` and `hash::Identity` are `BuildHasher`s for maps keyed by words or codes.

### Spaced seeds

A mask keeps some positions of each window. `SpacedScanner` applies one or more masks of any span, with up to 32 kept positions each. A break at a skipped position does not remove a hit. The reverse strand applies the same mask to the reverse complement of the window. `scan_canonical` takes a policy for windows where only one strand is valid. `Strand::Tie` means both orientations gave the same key. For example, the mask `100` selects A from both ACT and its reverse complement AGT.

```rust
use bitloom::spaced::{Error, SpacedScanner, StrandPolicy};

fn main() -> Result<(), Error> {
    let scanner = SpacedScanner::new(["1101", "111"])?;
    let mut hits = Vec::new();
    scanner.scan(b"ACNTG", |pos, mask, code| hits.push((pos, mask, code)));
    assert_eq!(hits, [(0, 0, 0b00_01_11)]);

    let mut keys = 0;
    scanner.scan_canonical(b"ACGTG", StrandPolicy::Both, |_, _, _, _| keys += 1);
    assert_eq!(keys, 2 + 3);
    Ok(())
}
```

### Minimizers

From each window of `w` consecutive k-mers, a minimizer scan selects the one with the smallest hash. About 2 in every `w + 1` k-mers remain, yet two records that share `k + w - 1` valid bases always share a selected k-mer. `MinimizerScanner` reads one strand. `CanonicalMinimizerScanner` selects the same keys from a record and its reverse complement.

```rust
use bitloom::kmer::Strand;
use bitloom::minimizer::CanonicalMinimizerScanner;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let read = b"ACGTGCTCAGAGACTCAGAGGA";
    let mut scanner = CanonicalMinimizerScanner::new(5, 7)?;
    let mut hits = Vec::new();
    scanner.scan(read, |pos, key, strand| hits.push((pos, key.to_string(), strand)));
    assert_eq!(hits[0], (2, "AGCAC".into(), Strand::Reverse));

    let mut out = Vec::new();
    let starts = scanner.append_positions(read, &mut out)?;
    assert_eq!(starts, [2, 9, 15, 17]);
    Ok(())
}
```

- **Hits:** A k-mer that several windows in a row select is one hit. A window with a break selects nothing, and neither does a record with fewer than `k + w - 1` bases.
- **Fewer k-mers:** `modulo(k, w)` instead of `new(k, w)` selects fewer from the same windows if `k` is at least `w + 5`, with the same promise. On random DNA it keeps about 12% instead of 17% with `k` of 31 and `w` of 11. These are known as mod-minimizers.
- **Order:** The documentation of the `minimizer` module defines the hash and how ties are settled. Both are part of the interface, so selected k-mers can be stored. The two scanners select different k-mers, and so do `new` and `modulo`: use one of them, with the same `k` and `w`, for everything you compare.
- **Repeats:** Every window decides by itself, also between equal k-mers. In a tandem repeat that is longer than a window, with a unit of up to `w` bases, at least one k-mer per unit is selected. In a run of one base every window selects another k-mer.
- **Canonical k-mers:** Starts can go back and the same start can come again, which is rare outside of repeats. An odd `k + w - 1` is slightly faster than an even one, and with it the starts on the other strand are [always mirrored](docs/proofs/strands.md).
- **Scanners:** They reuse buffers and take `&mut self`. Give each thread a clone.
- **Starts only** — For minimizers and syncmers, `append_positions` writes `u32` starts to a reusable vector and returns the slice it added. Records longer than `u32::MAX` bases give `RecordTooLong` and leave the vector unchanged. Use `scan` for `usize` starts.

### Syncmers

A syncmer scan keeps a k-mer for the place of its smallest s-mer, one of the `k - s + 1` shorter words in it. **Closed** syncmers have it first or last, **open** ones in the middle. Only the bases of a k-mer decide, not its neighbours as for minimizers. So two similar records have more of them in common, if equally many are kept.

```rust
use bitloom::kmer::Strand;
use bitloom::syncmer::CanonicalSyncmerScanner;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let read = b"ACGTGCTCAGAGACTCAGAGGA";
    let mut scanner = CanonicalSyncmerScanner::open(7, 3)?;
    let mut hits = Vec::new();
    scanner.scan(read, |pos, key, strand| hits.push((pos, key.to_string(), strand)));
    assert_eq!(hits[0], (3, "CTGAGCA".into(), Strand::Reverse));

    let mut out = Vec::new();
    let starts = CanonicalSyncmerScanner::closed(9, 5)?.append_positions(read, &mut out)?;
    assert_eq!(starts, [2, 3, 5, 9, 10, 11, 13]);
    Ok(())
}
```

| | Closed | Open |
| --- | --- | --- |
| Kept on random DNA | about 2 in `k - s + 1` | about 1 in `k - s + 1` |
| Gaps | of any `k - s` k-mers in a row without a break at least one is kept | [no useful limit](docs/proofs/gaps.md) |
| Lengths | `s` is less than `k` | the same, and `k - s` is even |

- **Strands:** `SyncmerScanner` reads one strand. `CanonicalSyncmerScanner` keeps a k-mer exactly if it keeps its reverse complement, without exceptions.
- **Hits:** Starts always increase, and none comes twice. A k-mer with a break is not kept.
- **Order:** The hash is that of the minimizers, and part of the interface as well. If several s-mers have the smallest hash, it is enough that one is in the right place. So a run of one base keeps every k-mer, and with `s` below 8 clearly more are kept than the table says.
- **Scanners:** They work like those for minimizers.

### Samples

A `Sample` keeps about one in `n` different keys, those with a small hash. Only the key decides, not the rest of the record. So the samples of two genomes tell what part of their k-mers they share, from a small part of the keys. This is also known as FracMinHash. It works with the keys of any scan.

```rust
use bitloom::kmer::DnaKmerScanner;
use bitloom::sample::Sample;
use std::collections::HashSet;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let scanner = DnaKmerScanner::new(5)?;
    let sample = Sample::one_in(3)?; // for genomes rather one in 1000, with k = 31
    let keys = |record: &str| {
        let mut keys = HashSet::new();
        scanner.scan_canonical(record, |_, key, _| {
            if sample.keeps(key.bits()) {
                keys.insert(key);
            }
        });
        keys
    };
    let a = keys("ACGTGCTCAGAGACTCAGAGGA");
    let b = keys("TCCTCTGAGTCTCTGAGCTCGT"); // the other strand, with another base
    let shared = a.intersection(&b).count() as f64 / a.len() as f64;
    assert_eq!(shared, 0.75); // of all keys 11 in 15
    Ok(())
}
```

- **Distant sequences:** Use it with a `SpacedScanner` to thin spaced seeds. A window as in minimizers also depends on the bases next to a seed, and these can differ.
- **Gaps:** There is no limit on them. Every place of a key is kept or none is, so repeats stay as frequent as they are.
- **Sizes:** One in 1000 is a part of one in 100. Two samples can be compared after the larger one is reduced.
- **Choice:** The documentation of the `sample` module defines the hash. It is part of the interface, so samples can be stored. Samples of other programs use other hashes and cannot be compared with these.

### Which seeds to use

| For | Seeds |
| --- | --- |
| Reads of the same species | Minimizers |
| The same with less memory | Minimizers with `modulo` if `k` is at least `w + 5`, or with a larger `w` |
| Seeds that do not depend on the bases next to them, without large gaps | Closed syncmers |
| What two genomes or samples have in common | K-mers with a `Sample` |
| Distant sequences with few insertions and deletions | Spaced seeds, all or with a `Sample` |
| A [sequence graph](#sequence-graphs) | The same as for records. Minimizers follow longer walks than closed syncmers, which matters where many short segments branch |
| Patterns of any length | No seeds. Use an [FM-index](#fm-index), also [of a graph](#patterns-in-a-graph) |

## Seed indexes

A `SeedIndex` keeps the settings of a scan with the postings of its seeds. Give
the builder whole records. Save the index and a later program can query it
without knowing which scanner built it.

```rust
use bitloom::seed_index::{MinimizerRule, ReadError, SeedIndex, SeedIndexBuilder, SeedSpec};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let spec = SeedSpec::canonical_minimizers(21, 11, MinimizerRule::Modulo)?;
    let mut builder = SeedIndexBuilder::new(spec);
    let record = b"GATTACACATTAGCCGTATCGGATCCTTGACAGTACGGTTAACCGATCGTAGCTAGGCTTAACGGCAT";
    builder.add(0, record);
    let index = builder.finish()?;
    let mut bytes = Vec::new();
    index.write_to(&mut bytes, b"reference")?;

    let (loaded, metadata) = SeedIndex::read_from(&bytes[..])?;
    assert_eq!(metadata, b"reference");
    let mut query = loaded.query();
    let mut pairs = Vec::new();
    query.lookup(record, |start, _key, _strand, hits| {
        if hits.len() <= 100 {
            pairs.extend(hits.map(|hit| (start, hit.start)));
        }
    });
    assert!(!pairs.is_empty());
    assert!(pairs.iter().all(|(a, b)| a == b));

    let other = SeedSpec::canonical_minimizers(21, 11, MinimizerRule::Standard)?;
    assert!(matches!(SeedIndex::read_from_checked(&bytes[..], &other),
                     Err(ReadError::Mismatch { .. })));
    Ok(())
}
```

- **Settings** come from `SeedSpec::kmers`, `minimizers`, `syncmers` or `spaced`. Each has a `canonical_` form. A mask needs its own index. Use `.sample(Sample::one_in(n)?)` to filter the selected keys both when building and querying. `index.spec()` gives the settings back.
- **Seed length** — `spec.weight()` (or `spec.k()`) counts encoded bases. `spec.span()` counts the input positions covered by one hit. The mask `1101` has weight 3 and span 4. For a minimizer both lengths equal the selected k-mer length. `spec.window()` counts the bases that decide about a seed: `k + w - 1` for minimizers, and the span for all others.
- **Queries** take ASCII or packed records. The callback receives the query start, key as a `u64`, strand and the indexed hits, even if there are none. Starts follow scanner order, including repeats. Forward scans report `Strand::Forward`. Reuse one query per thread. It owns a scanner and looks up keys in batches, with a fixed amount of space for keys, starts and strands.
- **Files** use the postings format with a versioned description of the scanner before your own metadata. `read_from_checked` compares the settings before loading the tables. Both readers require a description. Use `Postings::read_from` for raw postings.
- **Keys** use `AcgtMsb`. For direct lookups with compatible codes, use `index.postings()`. For custom selection or another encoding, build postings directly.

### Sequence graphs

A `GraphSeedIndex` has the seeds of segments that are joined by links, **including the seeds that cross links**. A hit gives the number of a segment, a start in it and the strand of the key.

```rust
use bitloom::seed_index::{SeedSpec, SyncmerRule, graph::GraphSeedIndex};
use bitloom::segments::Segments;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A base that differs: C or T.
    let mut graph = Segments::new();
    for (number, text) in ["ACGTTGCA", "C", "T", "GGATCCA"].into_iter().enumerate() {
        graph.add(number, text);
    }
    for (from, to) in [(0, 1), (0, 2), (1, 3), (2, 3)] {
        graph.link(from, to);
    }
    let spec = SeedSpec::canonical_syncmers(5, 3, SyncmerRule::Closed)?;
    let (index, skipped) = GraphSeedIndex::build(&graph, &spec, 256)?;
    assert!(skipped.is_empty());

    let mut places = Vec::new();
    index.query().lookup("GCATGGA", |start, _key, _strand, hits| {
        places.extend(hits.map(|hit| (start, hit.record, hit.start)));
    });
    assert!(!places.is_empty());
    assert!(places.iter().all(|&(start, segment, at)| (segment, at) == (0, start + 5)));
    Ok(())
}
```

- **Graph:** Number the segments in increasing order. They are ASCII or packed, and not empty. Links go from the end of a segment to the begin of another or of the same one, without overlap. Cycles are fine.
- **Both strands:** Use `Segments::both_strands()` if links also join reverse complements. Segments then have even numbers, and `n + 1` names the reverse complement of segment `n`, in links as well as in hits. `L 1 + 2 - 0M` of a GFA file becomes `link(2, 5)`, with the segments numbered 2 and 4. Seeds have to be canonical, and each has a hit at one of its two ends. The read goes along the strand of the hit if the strands of both keys are equal, against it if they are opposite, and either way if one is a `Tie`.
- **Seeds:** Any `SeedSpec`. A minimizer depends on the bases next to it, and those differ between branches. So every walk of `k + w - 1` bases selects its own, and all of them are in the index.
- **Branches:** A hit tells where a seed begins, not which way it goes on. Settle that with an alignment.
- **Limit:** A start with more than `max_walks` ways to go on adds no hits and is named in `skipped`. From every other start, all seeds of its walks are there. Begin with 256, or with 4096 if `spec.window()` is more than about 32 bases. `graph.skipped(spec.window(), max_walks)` counts such starts without an index.
- **No hit, no match:** If nothing was skipped, an exact match without breaks cannot be missed from `span` bases on with k-mers or a mask, from `k + w - 1` on with minimizers, and from `2 * k - s - 1` on with closed syncmers. Open syncmers promise no useful length, and samples none. Use canonical settings for reads of both strands. [Why this holds](docs/proofs/graph.md).
- **Files:** `read_from_checked` takes the settings and the graph, and refuses a file made with others before it loads the tables. The graph itself is not in the file.

## Postings

Postings tell where a key occurs in a set of records. A `PostingsBuilder` takes the seeds of any scan above. `finish` sorts them, and the result is read-only.

```rust
use bitloom::kmer::Strand;
use bitloom::minimizer::CanonicalMinimizerScanner;
use bitloom::postings::{Hit, PostingsBuilder};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut scanner = CanonicalMinimizerScanner::new(5, 7)?;
    let mut builder = PostingsBuilder::new(5)?;
    let records = ["ACGTGCTCAGAGACTCAGAGGA", "TTTCCTCTGAGTCTCTG"];
    for (id, record) in records.into_iter().enumerate() {
        scanner.scan(record, |start, key, strand| builder.add(id, start, key.bits(), strand));
    }
    let postings = builder.finish()?;

    let mut keys = Vec::new();
    scanner.scan("CTCAGAGACTCAGAGG", |_, key, _| keys.push(key.bits()));
    let mut hits = Vec::new();
    postings.lookup_all(&keys, |i, found| {
        // Leave out keys that occur too often.
        if found.len() <= 100 {
            hits.extend(found.map(|hit| (i, hit)));
        }
    });
    let hit = |record, start, strand| Hit { record, start, strand };
    assert_eq!(hits[0], (0, hit(0, 9, Strand::Forward)));
    assert_eq!(hits[1], (0, hit(1, 10, Strand::Reverse)));
    assert_eq!(hits.len(), 4);
    Ok(())
}
```

- **Keys:** A key is the code of `k` bases, or of the bases under a mask. The keys that you look up must come from the same method as those you added. Postings know only `k` and cannot check the rest. Each mask needs postings of its own.
- **Records:** You number them, in increasing order. A hit gives the number, the start in that record and the strand. All seeds are kept, and `len()` tells how many a key has before you go through them.
- **Lookups:** Collect the keys of a read and use `lookup_all`. In postings that do not fit the caches it is faster than one `lookup` after the other.
- **Memory:** About 13 bytes for each distinct key, or 21 if `k` is large for the number of keys, and 8 more for each seed of a key that occurs again. In a large builder each seed takes up to 12 bytes more. `finish` frees them while it fills the postings, so building needs less than the sum of both if the system takes the memory back at once.
- **Limits:** The records can span 2^32 positions together. `finish` returns an error if they span more.
- **Files:** `write_to` saves postings and `read_from` loads them, on any machine. Changed and missing bytes give an error, and so does another version of the format. Save the scanner settings and the names of the records as bytes of your own, or use a [seed index](#seed-indexes) to keep the settings for you. To replace a file safely, write to a new one and rename it.
- **Threads:** They can share postings. For a small set of seeds, a `HashMap` with `hash::Mix` does as well.

## FM-index

An FM-index finds exact matches of patterns of **any length** in a set of records. An `FmIndexBuilder` takes whole records, not seeds. `finish` sorts all their suffixes, and the result is read-only.

```rust
use bitloom::fm::{Error, FmIndexBuilder, Match};

fn main() -> Result<(), Error> {
    let mut builder = FmIndexBuilder::new();
    builder.add(0, b"ACGTNACG");
    builder.add(1, b"TTACG");
    let index = builder.finish()?;

    let matches = index.find(b"acg");
    assert_eq!(matches.len(), 3); // Known without looking for the places.
    let mut places: Vec<Match> = matches.collect();
    places.sort(); // By record, then start.
    assert_eq!(places[1], Match { record: 0, start: 5 });
    assert_eq!(index.find(b"TACG").len(), 1); // Not across the N.
    assert_eq!(index.find(b"GTT").len(), 0); // Not from one record into the next.

    let (forward, reverse) = index.find_both(b"CGT");
    assert_eq!(forward.len(), 1);
    assert_eq!(reverse.unwrap().len(), 3); // ACG
    Ok(())
}
```

- **Records:** You number them, in increasing order. They can be ASCII or packed, and so can patterns. Case makes no difference.
- **Breaks:** No match contains an N or another byte that is no base, and none goes from one record into the next. A pattern with such a byte has no matches, and neither has an empty one.
- **Strands:** The index holds the records as you give them. `find_both` also searches the reverse complement of a pattern. It gives `None` for that if both are the same, so that no match comes twice.
- **Order:** Matches come in the order of what follows them, not of their places. Sort them if you need that. The first few are no fair sample of all.
- **Many patterns:** `find_all`, `find_all_both` and `locate_all` are several times as fast as single calls if the index does not fit the caches. `locate_all` numbers its input slice from zero. To keep the original read numbers after filtering, collect `(i, matches)` from `find_all` and pass them to `locate_tagged`.
- **Memory:** About 0.6 bytes for each base, and a little more for each record and each row of breaks. Building takes about 8 bytes for each base.
- **Limits:** The records can have 2^32 positions together, which is enough for one strand of a human genome. `finish` returns an error if they have more.
- **Files:** `write_to` saves an index and `read_from` loads it, on any machine. That takes far less time and memory than to build it again. Changed and missing bytes give an error, and so does another version of the format. Save the names of the records with it, as bytes of your own. To replace a file safely, write to a new one and rename it.
- **Or postings:** If all patterns are seeds of one length, postings are many times as fast, but larger if many seeds are kept.

### Patterns in a graph

A `GraphFmIndex` finds every place in a [sequence graph](#sequence-graphs) where a pattern of any length begins, **including patterns that cross links**.

```rust
use bitloom::fm::graph::{Error, GraphFmIndex, Place};
use bitloom::segments::Segments;

fn main() -> Result<(), Error> {
    // A base that differs: C or T.
    let mut graph = Segments::new();
    for (number, text) in ["ACGTTGCA", "C", "T", "GGATCCA"].into_iter().enumerate() {
        graph.add(number, text);
    }
    for (from, to) in [(0, 1), (0, 2), (1, 3), (2, 3)] {
        graph.link(from, to);
    }
    let bases = 17;
    let limit = (4 * bases).max(5_000_000);
    let index = GraphFmIndex::build(&graph, 256, limit)?;
    let found = index.find("GCATGGA");
    assert!(found.exact());
    let places: Vec<Place> = found.into_iter().collect();
    assert_eq!(places, [Place { segment: 0, start: 5 }]);
    Ok(())
}
```

- **Places:** Each comes once, by segment and start. It tells where the pattern begins, not which way it goes on. Settle that with an alignment.
- **Exact:** No place is ever left out. If `exact()` is true, the pattern begins at all of them. If it is not, it can be missing at some. Then `index.with_graph(&graph)?.find(pattern)` checks them in the graph, and is exact at any length. [What `exact` promises](docs/proofs/patterns.md).
- **Order:** The second number is how long patterns can be for an exact answer. It is rounded up to a power of two. Begin with 256. A lower order hardly makes the index smaller.
- **Limit:** The third number is how many walks are kept at one time while building. Begin with four times the number of bases, counting both strands if the graph has both, or with five million if that is more. In all graphs tried without dense regions, 1.5 times the bases was enough. It bounds the memory, at up to about 20 bytes for each walk, or 50 with an order above 256. Where too many walks begin, they are cut, and answers that depend on them are not exact. `index.cuts()` counts that, and 0 is usual.
- **Dense regions:** With two choices at each of 40 bases in a row, or four at every second one, building takes longer, but need not cut anything. With four at each base, such a region spells every short word, and then no answer in the whole graph is exact. Put an N into it, or leave it out.
- **Strands:** With `Segments::both_strands()` one search covers both, and a place names the strand by its number. With `Segments::new()`, search the reverse complement too.
- **Memory:** About 0.8 to 1.3 bytes for each base. Building takes about 7 to 12 bytes for each base, up to 50 with an order above 256, and more for dense regions. All strands together can have 2^32 - 2 bases and breaks.
- **Many patterns:** `find_all` and `locate_all` are several times as fast as single calls if the index does not fit the caches.
- **Files:** `write_to` and `read_from` work as above. The graph is not in the file, and `with_graph` refuses another one.

## Reusable DNA records

`PackedDna` owns a normalized record, independent of k. `view()` borrows it; `slice(start..end)` returns a new `PackedDnaView` in constant time, even across byte boundaries. A view is `Copy` and borrows only the backing storage. Its positions and nested ranges start at **zero in that view**. Add the slice start to recover a parent coordinate. Reversed and out-of-bounds ranges return `None`; an empty range at the end is valid.

```rust
use bitloom::dna::PackedDna;
use bitloom::kmer::{DnaKmerScanner, Error, Strand};

fn main() -> Result<(), Error> {
    let dna = PackedDna::encode(b"ttAaC?GTTa");
    let read = dna.view().slice(2..9).unwrap();
    assert_eq!(read.get(3), Some(b'N')); // a break, not an A
    assert!(!read.is_valid(3));
    assert_eq!(read.get(7), None);
    let mut buf = [0; 7];
    assert_eq!(read.decode(&mut buf).unwrap(), b"AACNGTT");

    let mut hits = Vec::new();
    DnaKmerScanner::new(3)?.scan_canonical(read, |i, key, strand| {
        hits.push((i, key.bits(), strand));
    });
    assert_eq!(hits, [(0, 1, Strand::Forward), (4, 1, Strand::Reverse)]);

    let tail = read.slice(4..7).unwrap();
    DnaKmerScanner::new(2)?.scan_both(tail, |i, f, r| {
        assert_eq!(f.reverse_complement(), r);
        assert!(i < 2);
    });
    Ok(())
}
```

- **Normalization:** Each byte keeps its position. A/C/G/T decode in uppercase. Every other byte becomes one break, decoded as `N`. Neither original case nor the identity of ambiguous or invalid bytes survives. A short decode buffer returns `None` without writing.
- **Storage:** `ceil(n/4)` payload bytes plus `ceil(n/8)` validity bytes only for records containing breaks, excluding allocation overhead and spare capacity. An all-valid million bases takes 250,000 bytes; with breaks it takes 375,000. `repack` reuses the owner's allocations and retains their capacity. No reverse strand or guard bytes are stored.
- **Byte layout:** `payload()` stores A/C/G/T as 0/1/2/3 with the first pair in the high bits. Breaks and unused pairs are zero. `validity()` is `None` for all-valid records; otherwise the first position is bit zero, with a set bit for a valid base. Unused flags are zero. Keep the logical length with both planes. `PackedDnaView::from_parts` checks the bit ranges of external slices; it accepts independent starting bits and ignores payload under clear flags. Omitting flags asserts that every position is valid.
- **Direct scans** — Every scanner accepts a view. `DnaKmerScanner` skips exactly the windows containing breaks, without decoding or allocating. Slice records separately: packing concatenated data does not mark record boundaries.
- **Other layouts:** `dna::pack_codes` writes the digits of any `format` into your own buffers, and `PackedDna::from_codes` reads them back.
- **Choosing a path:** For one pass over ASCII, start with `DnaKmers` or a scanner. Pack to reduce retained storage, take many subviews or reuse a record across widths. If all bases are known to be valid, `PackedDna::encode_trusted` and `Record::Trusted` skip the check. `simd` changes neither the stored bytes nor the order of callbacks. Compare the full workload: a faster reduction need not speed up writing every hit or repay construction.

## Proofs

[Worked examples and proofs](docs/proofs/README.md) explain what the definitions do not show at once: how long a match can be without a syncmer, what the other strand selects, when a lookup in a graph can miss a match, and when a place found in a graph is sure.

## Local development

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
cargo test --locked --release
cargo test --locked --doc
cargo +1.91.1 test --locked
cargo +1.91.1 test --locked --release
cargo clippy --locked --all-targets --features simd -- -D warnings
cargo test --locked --features simd
cargo test --locked --release --features simd
cargo +1.91.1 test --locked --features simd
```

[CI](.github/workflows/ci.yml) runs these on x86-64, ARM64 and WebAssembly.

The [benchmarks](tools/kmer-bench/README.md) have a separate manifest and lockfile. They check results before timing. `kmers` has ASCII scans, construction and direct packed queries on the same records, and `seeds` has minimizers and syncmers.

```sh
cargo bench --locked --manifest-path tools/kmer-bench/Cargo.toml --bench kmers
cargo bench --locked --manifest-path tools/kmer-bench/Cargo.toml --features simd --bench kmers
cargo bench --locked --manifest-path tools/kmer-bench/Cargo.toml --bench seeds
```

## Scope

Packed DNA is usable without seeding or indexing, and postings do not depend on how seeds are selected. An FM-index does not need seeds. Links with overlaps, the paths of haplotypes in a graph, other seed families, other indexes, approximate search, and candidate discovery are not implemented.

[MIT license](LICENSE)
