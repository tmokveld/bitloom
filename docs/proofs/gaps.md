# How long can a match be without a syncmer?

Two records that share enough bases share a syncmer. How many bases are enough depends on the rule:

| Kept | Bases without a break that always have a hit | With `k = 21` and `s = 11` |
| --- | --- | ---: |
| Closed syncmers | `2 * k - s - 1` | 30 |
| Open syncmers | `65,536 * (k - s) + s`, or fewer | 655,371 |
| Either of them, or all k-mers, with a `Sample` | no number is enough | |

A scanner gives every s-mer a **rank**, the upper 16 bits of a hash. It keeps a k-mer as a **closed** syncmer if its first or last s-mer has the smallest rank in it, and as an **open** one if the s-mer in the middle has. Other s-mers may have the same rank. Nothing below needs more than that, so it holds for equal s-mers and for collisions of the hash as well.

## Closed syncmers

**Claim.** Of `k - s` k-mers in a row at least one has its smallest s-mer first or last.

**Proof.** These k-mers have `2 * (k - s)` s-mers together. Take one with the smallest rank of all. If it is in the first half, one of the k-mers begins with it. If it is in the second half, one of them ends with it. It is the smallest in all of them, so that k-mer is kept.

`k - s` k-mers in a row have `2 * k - s - 1` bases. This is the window guarantee of [Edgar (2021)](https://doi.org/10.7717/peerj.10805). One base less can be too few: `CAC` has no closed syncmer of `k = 3` and `s = 1`.

## Open syncmers

**Claim.** Let the s-mers have at most `r` different ranks. Then `r * (k - s) + s` bases without a break have an open syncmer.

**Proof.** Let `h` be half of `k - s`, so the middle s-mer of a k-mer has `h` others on each side. These bases have `2 * r * h + 1` s-mers. Begin at the one in the middle of all, number `r * h` from zero. Suppose that no k-mer is kept. Then an s-mer with at least `h` others on both sides is in the middle of a k-mer, and another one at most `h` away has a smaller rank. Go there and repeat. After fewer than `r` steps there are still `h` others on both sides, so `r` steps are possible. They visit `r + 1` ranks, each smaller than the one before. But there are only `r`.

With one base per s-mer this cannot be improved. `SyncmerScanner` ranks the bases in the order G, T, A, C, and eight bases can go through all four ranks towards both ends:

```text
bases   G T A C C A T G
ranks   0 1 2 3 3 2 1 0
```

Each of the six bases inside has a smaller one next to it, so no 3-mer is kept. There is no rank left for a ninth base.

```rust
use bitloom::syncmer::{Error, SyncmerScanner};

fn main() -> Result<(), Error> {
    assert_eq!(hits(SyncmerScanner::closed(3, 1)?, b"CAC"), 0);

    // All words of eight bases.
    let scanner = SyncmerScanner::open(3, 1)?;
    let without: Vec<_> = (0..1 << 16)
        .map(|code| [14, 12, 10, 8, 6, 4, 2, 0].map(|i| b"ACGT"[code >> i & 3]))
        .filter(|word| hits(scanner.clone(), word) == 0)
        .collect();
    assert_eq!(without, [*b"GTACCATG"]);
    // A word of nine bases without a hit would have to contain two of these.
    Ok(())
}

fn hits(mut scanner: SyncmerScanner, record: &[u8]) -> usize {
    let mut hits = 0;
    scanner.scan(record, |_, _| hits += 1);
    hits
}
```

There are at most 4<sup>s</sup> ranks, and never more than 65,536. Longer s-mers overlap, so their ranks cannot fall as freely. With `k = 7` and `s = 3` the longest gap has 54 bases, where the claim allows 258. For common lengths only the claim is known, and it allows hundreds of thousands. If a match of a certain length has to have a hit, use closed syncmers or minimizers.

The bound needs the rule for equal ranks. If only the first of equal s-mers counted, it would never be the one in the middle of a run of one base, and the run would have no hit, however long it is. Bitloom keeps all of its k-mers.

## Samples

A `Sample` looks at the key alone. All k-mers in a run of one base have the same key. If the sample does not keep it, the run has no hit at any length, whichever k-mers were selected before.

```rust
use bitloom::sample::Sample;
use bitloom::syncmer::CanonicalSyncmerScanner;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let sample = Sample::one_in(2)?;
    let (mut closed, mut kept) = (0, 0);
    CanonicalSyncmerScanner::closed(5, 3)?.scan(&[b'A'; 1000], |_, key, _| {
        closed += 1;
        kept += usize::from(sample.keeps(key.bits()));
    });
    assert_eq!((closed, kept), (996, 0));
    Ok(())
}
```
