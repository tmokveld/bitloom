# What does `exact` promise for a pattern in a graph?

`AGCA` is in neither of the segments `AGCT` and `TGCA`. Yet a `GraphFmIndex` of order 2 says that it can begin in the first one. It also says that this is not `exact`. What does each answer promise?

| The answer | For patterns of |
| --- | --- |
| has every place where the pattern begins | any length |
| has no other place, if it is `exact` | at most `order` bases |
| has no other place, if `with_graph` checked it | any length |

A pattern **begins** at a place if at least one walk from there spells it. Walks go along a segment and over links, and end at a break or where there is no link.

## Keys

The index is a sorted list of **keys**. Each is a word, together with all places where it begins. Three things hold for them:

1. **Every walk has one key.** A walk that goes on for `order` bases, or to its end, begins with exactly one key. So no key is the begin of another one.
2. **Keys follow each other.** Let a base `c` be in front of a place with the key `X`. The walk from there has the key `cX`, or one that is a begin of `cX`. It never needs more.
3. **A key is complete, or it is marked.** It is *complete* if all its places spell the same words of up to `order` bases that begin with it.

Most keys are complete because they have one place. A place alone needs no more bases to be told apart, so keys stay short. Places that spell the same `order` bases stay together in one key, which is complete too.

A key is also complete if its walks **meet**: the walks that spell it lead from each of its places to the same set of bases. Let `TAC` and `GAC` both be in front of `GGT`. `ACG` begins in each of them, and after it both walks are at the first G of `GGT`. In general, take a longer word that begins at one place of the key. Once its walk has spelled the key, it is at one of these bases. A walk from every other place of the key gets to that base too, and can go on in the same way. So all places spell the longer word. That all of them lead to **one** common base is not enough, since one place can have a walk to another base as well, and go on from there.

This is the index of both segments with order 2:

| Key | Places |
| --- | --- |
| `A`, then the end | the last base of `TGCA` |
| `AG` | `AGCT` at 0 |
| `CA` | `TGCA` at 2 |
| `CT` | `AGCT` at 2 |
| `G` | `AGCT` at 1 **and** `TGCA` at 1 |
| `T`, then the end | the last base of `AGCT` |
| `TG` | `TGCA` at 0 |

Both G are followed by C. With two bases they spell the same, and the index looks at no more.

A search reads the pattern from its last base to the first. It begins with all keys of that base. Then it takes the base in front, and goes to the keys of all places that have this base in front of a place so far. By the second rule these are known without the graph.

## No place is left out

**Claim.** If a pattern begins at a place, this place is in the answer.

**Proof.** Take a walk from that place that spells the pattern, and follow it from its last base back. The last base has a key that begins with this base, and the search begins with all of those. Now let the search have the key of some place on the walk, with the base `c` in front. The place in front has the key that the second rule gives, so the search goes there. At the first base of the walk it has a key of the place where the pattern begins.

Nothing here asks how long the pattern is, or which keys are marked.

## When nothing else is reported

**Claim.** Let a pattern have at most `order` bases, and let no marked key on the way have fewer bases than were read by then. Then the pattern begins at every place in the answer.

**Proof.** The pattern is read from its end. We show for each part `P` read so far that all places of the answer spell it. That is clear for the last base. Let it hold for `P`, and let the search go on with the base `c` to a key `K`.

- **`K` has at least as many bases as `cP`.** Then it begins with `cP`, and so do all of its places.
- **`K` has fewer.** Then it is complete. The search got there from a place that spells `P` and has `c` in front. So one place of `K` spells `cP`. That has at most `order` bases, so all places of `K` spell it.

A key with fewer bases than were read is the only one in the answer, since any other one would begin with it. So for each base the index has to look at one key at most.

**The length matters.** Look for `AGCA` with order 2. `CA` leads to one place. The G in front of it has the key `G`, which has the place in `AGCT` too. That is allowed, since `GCA` has more than two bases. But from there the search also finds the A in front of the wrong G, and that place is all that is left:

```rust
use bitloom::fm::graph::{Error, GraphFmIndex, Place};
use bitloom::segments::Segments;

fn main() -> Result<(), Error> {
    let mut graph = Segments::new();
    graph.add(0, "AGCT");
    graph.add(1, "TGCA");
    let first = Place { segment: 0, start: 0 };

    let short = GraphFmIndex::build(&graph, 2, 100)?;
    assert!(short.find("AG").exact());
    let found = short.find("AGCA");
    assert!(!found.exact());
    assert!(found.into_iter().eq([first]));
    assert_eq!(short.with_graph(&graph)?.find("AGCA"), []);

    let long = GraphFmIndex::build(&graph, 4, 100)?;
    assert!(long.find("AGCA").is_empty());
    assert!(long.find("AGCT").into_iter().eq([first]));
    Ok(())
}
```

**`exact` does not come back** when more bases are read. A place that is one too many for `P` can have `c` in front, and then the place in front is one too many for `cP`. An empty answer is always exact, since no place is left out.

## Cuts

A base that differs here and there adds few keys. But walks multiply: with two choices at each of 40 bases in a row, 2<sup>40</sup> walks begin in front of them. Most of these need not be followed to their end. Once a place is the only one with a key, no base behind it can tell it from another, and keys next to each other with the same only place become one. What counts are the walks that begin as others do elsewhere.

If even these are too many, `limit` bounds how many are kept at one time. What does not fit is **cut**: these walks are followed less far. What they spell until then stays the key of every place where it begins, and the key is marked.

So a cut also concerns places far from the region. How many depends on what the region spells:

- **Two choices at each base** spell few of all long words. Hardly another place has one of them.
- **Four choices at each of `n` bases** spell *every* word of `n` bases. If these walks are cut there, every place in the graph shares its key with one in the region, and no answer that reads so far is exact.

The second is not a flaw of the limit alone. Each of these words does begin in the region, and only walks that are followed further could tell the places apart.

```rust
use bitloom::fm::graph::{Error, GraphFmIndex};
use bitloom::segments::Segments;

fn main() -> Result<(), Error> {
    for (choices, cut) in [("AC", false), ("ACGT", true)] {
        // Twelve bases in a row with these choices, between two segments.
        let mut graph = Segments::new();
        graph.add(0, "GATTACAGGTCAGCTT");
        let mut before = vec![0];
        for site in 1..=12 {
            let here: Vec<_> = (0..choices.len()).map(|i| 4 * site + i).collect();
            for (i, &number) in here.iter().enumerate() {
                graph.add(number, &choices[i..=i]);
                before.iter().for_each(|&from| graph.link(from, number));
            }
            before = here;
        }
        graph.add(100, "TCGGATTGCAACGTGA");
        before.iter().for_each(|&from| graph.link(from, 100));

        let index = GraphFmIndex::build(&graph, 16, 2000)?;
        assert!(index.cuts() > 0);
        let found = index.find("CGGATTGC");
        assert_eq!(found.exact(), !cut);
        // The place is there in any case.
        assert!(found.into_iter().any(|place| (place.segment, place.start) == (100, 1)));
    }
    Ok(())
}
```

A key that is made shorter can break the second rule for the keys in front of it. Then these are made shorter too, until the rule holds again. That ends, since keys only get shorter. A key made from several that had different places, or that were marked, is marked.

## At any length

`with_graph` follows the walks from each place that is not sure, and keeps the place if one of them spells the pattern. It is enough to know at which bases these walks are, not how they got there. So each base of the pattern takes at most as many steps as there are links and bases to be at, even where the number of walks doubles at every base.
