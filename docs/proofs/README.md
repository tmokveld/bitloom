# Worked examples and proofs

`GTACCATG` is the only word of eight bases without an open syncmer of `k = 3` and `s = 1`, as `SyncmerScanner` selects them. Every word of nine bases has one. So open syncmers do have a longest gap, although the limit that follows is too high to be of use with common lengths. These pages explain such facts where they are not obvious from the definitions.

| Question | Worked example |
| --- | --- |
| [How long can a match be without a syncmer?](gaps.md) | `GTACCATG`, where the ranks fall towards both ends |
| [What does the other strand select?](strands.md) | `AGGGTGAAC`, with two k-mers of equal rank, and `ACGT`, which looks the same from both strands |
| [When can a lookup in a graph miss a match?](graph.md) | A branch with too many walks that is still found from its other end |
| [What does `exact` promise for a pattern in a graph?](patterns.md) | `AGCA`, which two segments seem to have although neither does |

These are written arguments. The examples run as tests with `cargo test --doc`.
