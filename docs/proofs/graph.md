# When can a lookup in a graph miss a match?

A `GraphSeedIndex` limits how many walks it follows from one start. A start with more is **skipped** and named, and every other start is **complete**. Let a read be equal to a part of some walk, without a break. When is a lookup sure to hit that part?

This is about exact matches, with the same settings for the index and the read. Canonical settings cover both strands of a read. A hit tells where a seed begins, not which branch the read takes from there.

## One complete start is enough for its window

**Claim.** In a graph from `Segments::new()`, let a read be equal to a walk over the bases of one window. If the window begins at a complete start, each seed that the read has from it hits the same place in the graph.

**Proof.** A scanner selects from a window by its bases alone. So it selects the same place from the read and from the walk. The index has read every walk from a complete start, and keeps each selected seed at its own place.

Nothing here restricts the graph. Walks can go around cycles and visit a segment again. The window has `k` bases for k-mers and syncmers, the span for masks, and `k + w - 1` for minimizers.

**How long a match has to be** follows from the number of windows until one has a seed. With k-mers, masks and minimizers every window without a break has one, so a match of one window is enough. With closed syncmers, one of any `k - s` windows in a row [has a seed](gaps.md#closed-syncmers). So a match of `2 * k - s - 1` bases has a hit, if none of these starts was skipped.

**Every walk needs a selection of its own.** A minimizer depends on the bases around it, and these differ between branches. From start 1 of `GAT`, the walk `ATTAC` selects `ATT` and the walk `ATCAC` selects `CAC`, which is not in the same segment:

```rust
use bitloom::seed_index::{MinimizerRule, SeedSpec, graph::GraphSeedIndex};
use bitloom::segments::Segments;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut graph = Segments::new();
    for (number, text) in ["GAT", "TACA", "CACA"].into_iter().enumerate() {
        graph.add(number, text);
    }
    graph.link(0, 1);
    graph.link(0, 2);
    let spec = SeedSpec::canonical_minimizers(3, 3, MinimizerRule::Standard)?;
    let (index, _) = GraphSeedIndex::build(&graph, &spec, 256)?;

    let mut places = Vec::new();
    for read in ["ATTAC", "ATCAC"] {
        index.query().lookup(read, |start, _, _, hits| {
            places.extend(hits.map(|hit| (read, start, hit.record, hit.start)));
        });
    }
    assert_eq!(places, [("ATTAC", 0, 0, 1), ("ATCAC", 2, 2, 0)]);
    Ok(())
}
```

A read from the other strand gives the same key in the same window. It hits the same place too, unless the window is its own reverse complement. Then it can be [another one in the window](strands.md#windows-that-are-their-own-reverse-complement).

## With both strands, either end will do

In a graph from `Segments::both_strands()`, every walk can also be read from its other end, as a walk along the other strands. The index keeps a seed at **one** of its two ends, so that it does not hit twice. Nothing is lost by that. A window even gets a second chance:

**Claim.** Let a read be equal to a walk over one window that has a seed. The read has a hit in this window if the start at **one** of the window's two ends is complete, each on the strand that is read from there.

**Proof.** Read from one end, the window spells the bases of the read. From the other end it spells their reverse complement. Canonical scanners select the same key from both. So whichever end is complete, the index has read the window from there and has selected a seed with the key of the read. It keeps that seed at the first base of the k-mer or, on the other strand, at the last one. Both are in the window, and a lookup of the key finds either.

So a branch is lost only if the walks are too many from both ends. Below, a single walk is allowed per start. `GATTA` goes on to `CCGAT` and to `GTCAG`, so its last three starts are skipped. But from the other end, `CCGAT` comes only from `GATTA`. With a second segment in front of both, that is no longer so:

```rust
use bitloom::seed_index::{SeedSpec, graph::GraphSeedIndex};
use bitloom::segments::Segments;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let branch = [(0, 4), (0, 6)];
    assert_eq!(found(Segments::new(), &branch)?, [0, 1, 5, 6]);
    assert_eq!(found(Segments::both_strands(), &branch)?, [0, 1, 2, 3, 4, 5, 6]);

    let crossing = [(0, 4), (0, 6), (2, 4), (2, 6)];
    assert_eq!(found(Segments::both_strands(), &crossing)?, [0, 1, 5, 6]);
    Ok(())
}

/// Starts of the 4-mers in `GATTACCGAT` that have a hit.
fn found(
    mut graph: Segments<'_>,
    links: &[(usize, usize)],
) -> Result<Vec<usize>, Box<dyn std::error::Error>> {
    for (i, text) in ["GATTA", "CAGCA", "CCGAT", "GTCAG"].into_iter().enumerate() {
        graph.add(2 * i, text);
    }
    for &(from, to) in links {
        graph.link(from, to);
    }
    let (index, _) = GraphSeedIndex::build(&graph, &SeedSpec::canonical_kmers(4)?, 1)?;
    let mut starts = Vec::new();
    index.query().lookup("GATTACCGAT", |start, _, _, hits| {
        if hits.count() > 0 {
            starts.push(start);
        }
    });
    Ok(starts)
}
```

The claim says that there is a hit, not that there is exactly one. Walks that share one end of a seed but not the other can each keep a different end.

## A tie cannot tell the direction

If the seed of a read and the hit have the same `Strand`, the read goes along the strand of the segment that the hit names. If they are opposite, it goes against it. But a seed with the same key on both strands is a `Tie`, such as a k-mer that is its own reverse complement.

No rule could settle this from the seed. `GACGTT` and its reverse complement `AACGTC` both have `ACGT` at start 1. A lookup of that seed gets the same start, key and strand from both, so it has to give the same answer. But one read goes along the segment and the other against it:

```rust
use bitloom::kmer::Strand::Tie;
use bitloom::seed_index::{SeedSpec, graph::GraphSeedIndex};
use bitloom::segments::Segments;
use bitloom::spaced::StrandPolicy;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let kmers = SeedSpec::canonical_kmers(4)?;
    for read in ["GACGTT", "AACGTC"] {
        assert_eq!(ties("GACGTT", &kmers, read)?, [(1, 0, 1)]);
    }
    let mask = SeedSpec::canonical_spaced("100", StrandPolicy::Both)?;
    for read in ["ACT", "AGT"] {
        assert_eq!(ties("ACT", &mask, read)?, [(0, 0, 0)]);
    }
    Ok(())
}

/// Start in the read, number of the strand and start on it, for every hit of a tie.
fn ties(
    segment: &str,
    spec: &SeedSpec,
    read: &str,
) -> Result<Vec<(usize, usize, usize)>, Box<dyn std::error::Error>> {
    let mut graph = Segments::both_strands();
    graph.add(0, segment);
    let (index, _) = GraphSeedIndex::build(&graph, spec, 256)?;
    let mut ties = Vec::new();
    index.query().lookup(read, |start, _, strand, hits| {
        let hits = hits.filter(|hit| (strand, hit.strand) == (Tie, Tie));
        ties.extend(hits.map(|hit| (start, hit.record, hit.start)));
    });
    Ok(ties)
}
```

So try both directions there. K-mers, minimizers and syncmers with an odd `k` have no ties, since no k-mer of odd length is its own reverse complement. A mask can have them with any span: `100` keeps the A of both `ACT` and its reverse complement `AGT`.
