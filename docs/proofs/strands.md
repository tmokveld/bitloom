# What does the other strand select?

A read can come from either strand. So a record and its reverse complement should give the same keys, and at **mirrored** starts: what is at start `i` of `n` k-mers should be at `n - 1 - i` on the other strand. The canonical scanners promise this, with one exception:

| Seeds | Same keys | Mirrored starts |
| --- | --- | --- |
| Closed and open syncmers | yes | yes |
| Minimizers, if `k + w - 1` is odd | yes | yes |
| Minimizers, if `k + w - 1` is even | yes, but one can come a different number of times | except in windows that are their own reverse complement |

## Equal ranks need a side

A window selects the k-mer with the smallest rank. Ranks have 16 bits, so different k-mers can have the same one. Both 8-mers of `AGGGTGAAC` have rank 31,499. If the leftmost counted on both strands, one strand would select `AGGGTGAA` and the other `GTTCACCC`, which is `GGGTGAAC` read from its other end. Two records that have these nine bases on opposite strands would get different keys from them.

```rust
use bitloom::kmer::Strand::{Forward, Reverse};
use bitloom::kmer::{DnaKmer, Error};
use bitloom::minimizer::CanonicalMinimizerScanner;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    assert_eq!((rank(b"AGGGTGAA")?, rank(b"GGGTGAAC")?), (31_499, 31_499));

    let mut scanner = CanonicalMinimizerScanner::new(8, 2)?;
    let mut hits = Vec::new();
    for record in ["AGGGTGAAC", "GTTCACCCT"] {
        scanner.scan(record, |start, key, strand| hits.push((start, key.to_string(), strand)));
    }
    let key = || "AGGGTGAA".to_string();
    assert_eq!(hits, [(0, key(), Forward), (1, key(), Reverse)]);
    Ok(())
}

/// The order in the documentation of `minimizer`, for canonical k-mers of up to 16 bases.
fn rank(word: &[u8]) -> Result<u32, Error> {
    let low = DnaKmer::encode(word)?.canonical().0.bits() as u32;
    let hash = (low ^ 0x5bd1e995).wrapping_mul(0x9e3779b1);
    Ok(hash.wrapping_mul(0x85ebca77) >> 16)
}
```

So the side has to change with the strand. Of the k-mers with the smallest rank, the leftmost counts if more than half of the bases of the window are G or T, and the rightmost if fewer are. A reverse complement has an A or C for every G or T, so it takes the other side, which is the same k-mer. [Groot Koerkamp and Martayan (2025)](https://doi.org/10.4230/LIPIcs.SEA.2025.20) count the bases like this for windows with an odd number of bases, where no draw is possible.

With an even number, exactly half can be G or T. Bitloom then compares the window with its reverse complement, and the leftmost counts unless the window comes later in alphabetical order. That also changes with the strand, unless the two are equal.

## Windows that are their own reverse complement

`ACGT` is its own reverse complement. Take its three 2-mers as a window. From either strand a scanner reads the same four bases, so it gives the same start, 0. Mirrored it would be 2.

**Claim.** Let a rule look only at the bases of a window and select one of its `w` k-mers. In a window that is its own reverse complement, the start is mirrored only if the rule selects the k-mer in the middle.

**Proof.** The rule reads the same bases from both strands and selects the same start `i`. It is mirrored if `i = w - 1 - i`.

If `w` is even, no k-mer is in the middle. If `w` is odd, a rule would have to take the middle one even if others have a smaller rank, and then it does not select minimizers. So no rule for draws can help. What remains is the key: both strands read the same window, so they select the same key.

**A window with an odd number of bases is never its own reverse complement,** since its middle base would be its own complement. If you need mirrored starts, choose `k` and `w` so that `k + w - 1` is odd.

```rust
use bitloom::kmer::Strand::Forward;
use bitloom::minimizer::{CanonicalMinimizerScanner, Error};

fn main() -> Result<(), Error> {
    let mut hits = Vec::new();
    CanonicalMinimizerScanner::new(2, 3)?.scan("ACGT", |start, key, strand| {
        hits.push((start, key.to_string(), strand));
    });
    assert_eq!(hits, [(0, "AC".to_string(), Forward)]);
    Ok(())
}
```

## Syncmers need no side

A syncmer scanner keeps or drops a whole k-mer, so there is nothing to choose between. The reverse complement of a k-mer has its s-mers in the opposite order with the same ranks. The first and the last change places, and the middle one stays. So closed and open syncmers are kept on both strands or on neither.

This needs every s-mer of the smallest rank to count, not only the first. In `CAA` with `s = 1`, both A have the smallest rank. The last one makes it a closed syncmer, but the first of the two is in the middle. In its reverse complement `TTG` the first of them is at the begin. A scanner that looks only at the first would keep `TTG` and drop `CAA`.

```rust
use bitloom::syncmer::{CanonicalSyncmerScanner, Error};

fn main() -> Result<(), Error> {
    let mut scanner = CanonicalSyncmerScanner::closed(3, 1)?;
    let mut keys = Vec::new();
    for record in ["CAA", "TTG"] {
        scanner.scan(record, |_, key, _| keys.push(key.to_string()));
    }
    assert_eq!(keys, ["CAA", "CAA"]);
    Ok(())
}
```
