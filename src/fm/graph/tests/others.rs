//! Comparisons with the other indexes of this crate, and regions with many walks.

use super::{Places, list, walk_sets};
use crate::fm::graph::{Found, GraphFmIndex};
use crate::fm::{FmIndex, FmIndexBuilder};
use crate::kmer::Strand;
use crate::kmer::tests::oracle::{random, record};
use crate::seed_index::SeedSpec;
use crate::seed_index::graph::GraphSeedIndex;
use crate::seed_index::graph::tests::{Plain, small};

const ALL: usize = 1 << 20;

/// Records with breaks, some with few different bases or with repeats.
fn records(draw: &mut impl FnMut() -> usize) -> Vec<Vec<u8>> {
    let unit = record(draw, 37, 0);
    let mut repeats = unit.repeat(12);
    let at = draw() % repeats.len();
    repeats[at] = b'A';
    vec![
        record(draw, 700, 5),
        record(draw, 700, 0),
        repeats,
        b"A".repeat(200),
        b"ACACACACACACAACACACACACACC".repeat(5),
        b"NNACGTNNACGTNA".to_vec(),
    ]
}

/// Parts of a record, and some with one base changed.
fn parts(draw: &mut impl FnMut() -> usize, text: &[u8], count: usize, most: usize) -> Vec<Vec<u8>> {
    let parts = (0..count).map(|_| {
        let start = draw() % text.len();
        let len = 1 + draw() % most.min(text.len() - start);
        let mut part = text[start..start + len].to_vec();
        if draw().is_multiple_of(3) {
            let at = draw() % len;
            part[at] = b"ACGT"[draw() % 4];
        }
        part
    });
    parts.collect()
}

fn answer(found: Found<'_>) -> (Places, bool) {
    let exact = found.exact();
    (list(found), exact)
}

fn plain_matches(index: &FmIndex, pattern: &[u8]) -> Places {
    let matches = index.find(pattern);
    matches.map(|found| (found.record, found.start)).collect()
}

#[test]
fn one_segment_is_as_a_record() {
    let mut draw = random(101);
    for text in records(&mut draw) {
        let graph = Plain {
            texts: [(3, text.clone())].into(),
            ..Plain::default()
        };
        let mut builder = FmIndexBuilder::new();
        builder.add(3, &text);
        let plain = builder.finish().unwrap();
        let index = GraphFmIndex::build(&graph.segments(), 32, ALL).unwrap();
        let checked = index.with_graph(&graph.segments()).unwrap();
        assert_eq!(index.cuts(), 0);
        for pattern in parts(&mut draw, &text, 300, 50) {
            let (found, exact) = answer(index.find(&pattern));
            let expected = plain_matches(&plain, &pattern);
            assert_eq!(exact, pattern.len() <= 32 || found.is_empty());
            assert!(found == expected || !exact && found.is_superset(&expected));
            assert_eq!(list(checked.find(&pattern)), expected);
        }
    }
}

/// Where the ends of segments are makes no difference, also if keys are cut.
#[test]
fn record_in_pieces_is_as_a_whole() {
    let mut draw = random(102);
    for text in records(&mut draw) {
        for limit in [text.len(), ALL] {
            let whole = Plain {
                texts: [(0, text.clone())].into(),
                ..Plain::default()
            };
            let mut cut = Plain::default();
            let (mut begins, mut begin) = (Vec::new(), 0);
            while begin < text.len() {
                let len = (1 + draw() % 9 * (draw() % 9)).min(text.len() - begin);
                cut.texts
                    .insert(begins.len(), text[begin..begin + len].to_vec());
                begins.push(begin);
                begin += len;
            }
            cut.links = (1..begins.len()).map(|i| (i - 1, i)).collect();
            let whole = GraphFmIndex::build(&whole.segments(), 16, limit).unwrap();
            let cut = GraphFmIndex::build(&cut.segments(), 16, limit).unwrap();
            assert_eq!(whole.cuts(), cut.cuts());
            for pattern in parts(&mut draw, &text, 200, 30) {
                let (found, exact) = answer(cut.find(&pattern));
                let found = found.into_iter().map(|(i, start)| (0, begins[i] + start));
                assert_eq!((found.collect(), exact), answer(whole.find(&pattern)));
            }
        }
    }
}

/// An index of k-mers that skips no start has the same places for each of them. It has no such
/// k-mers for graphs with both strands.
#[test]
fn kmers_are_as_in_the_index_of_seeds() {
    let mut draw = random(103);
    let mut found = 0;
    for _ in 0..200 {
        let graph = small(&mut draw);
        let k = 1 + draw() % 5;
        let spec = SeedSpec::kmers(k).unwrap();
        let (seeds, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, u32::MAX).unwrap();
        assert!(skipped.is_empty());
        let index = GraphFmIndex::build(&graph.segments(), 8, ALL).unwrap();
        for word in 0..1u64 << (2 * k) {
            let bases = (0..k)
                .rev()
                .map(|i| b"ACGT"[(word >> (2 * i) & 3) as usize]);
            let bases: Vec<_> = bases.collect();
            // The key of a k-mer is its bases, the first one highest.
            let hits = seeds.postings().lookup(word);
            let hits = hits.filter(|hit| hit.strand == Strand::Forward);
            let expected: Places = hits.map(|hit| (hit.record, hit.start)).collect();
            found += expected.len();
            assert_eq!(answer(index.find(&bases)), (expected, true));
        }
    }
    assert!(found > 1000, "{found}");
}

/// 40 sites in a row with as many walks as bases allow. The number of paths stays within the
/// limit, no match is lost, and what is said to be exact is. Returns how many keys were cut, how
/// many patterns are surely found, and how many at a wrong place too.
fn dense_region(choices: usize, apart: usize, order: usize, often: usize) -> [usize; 3] {
    let mut draw = random(104 + (16 * choices + apart) as u32);
    let mut graph = Plain::default();
    let mut add = |text: Vec<u8>| {
        graph.texts.insert(graph.texts.len(), text);
        graph.texts.len() - 1
    };
    let mut ends = vec![add(record(&mut draw, 300, 0))];
    let mut links = Vec::new();
    for _ in 0..40 {
        let bases = draw() % 4;
        let site: Vec<_> = (0..choices)
            .map(|i| add(vec![b"ACGT"[(bases + i) % 4]]))
            .collect();
        links.extend(
            ends.iter()
                .flat_map(|&end| site.iter().map(move |&to| (end, to))),
        );
        ends = site;
        if apart > 1 {
            let next = add(record(&mut draw, apart - 1, 0));
            links.extend(ends.iter().map(|&end| (end, next)));
            ends = vec![next];
        }
    }
    let last = add(record(&mut draw, 300, 0));
    links.extend(ends.iter().map(|&end| (end, last)));
    graph.links = links;
    let bases: usize = graph.texts.values().map(Vec::len).sum();
    let limit = often * bases;
    let index = GraphFmIndex::build(&graph.segments(), order, limit).unwrap();
    let checked = index.with_graph(&graph.segments()).unwrap();
    // And the row of the end.
    assert!(index.counts()[0] <= limit + 1);
    let (mut sure, mut wrong) = (0, 0);
    for round in 0..40 {
        // A walk from somewhere before the region.
        let mut pattern = graph.text(0)[draw() % 300..].to_vec();
        let mut at = 0;
        while let next = graph.links.iter().filter(|link| link.0 == at)
            && let next = next.map(|link| link.1).collect::<Vec<_>>()
            && !next.is_empty()
        {
            at = next[draw() % next.len()];
            pattern.extend(graph.text(at));
        }
        let start = draw() % (pattern.len() - 20);
        let len = (20 + draw() % order).min(pattern.len() - start);
        let mut pattern = pattern[start..start + len].to_vec();
        if round % 2 == 0 {
            let at = draw() % len;
            pattern[at] = b"ACGT"[draw() % 4];
        }
        let expected = walk_sets(&graph, &pattern);
        let (found, exact) = answer(index.find(&pattern));
        assert!(found.is_superset(&expected));
        assert!(!exact || found == expected);
        sure += usize::from(exact && !found.is_empty());
        wrong += usize::from(found != expected);
        assert_eq!(list(checked.find(&pattern)), expected);
    }
    [index.cuts(), sure, wrong]
}

#[test]
fn dense_regions_of_two() {
    for order in [64, 256] {
        let [cuts, _, wrong] = dense_region(2, 1, order, 8);
        assert!(cuts > 0 && wrong > 0);
        // With more bases between two sites, no key needs more than one start.
        for apart in 2..=4 {
            let [cuts, sure, wrong] = dense_region(2, apart, order, 8);
            assert!(cuts == 0 && sure > 10 && wrong == 0);
        }
    }
}

/// Most keys of 16 bases have one start here. So 32 walks for each base are enough if each key is
/// read only as far as it takes, and if rows that became one count once. Walks of 32 bases are
/// far too many.
#[test]
fn a_dense_region_without_cuts() {
    let [cuts, ..] = dense_region(2, 1, 256, 16);
    assert!(cuts > 0);
    let [cuts, sure, wrong] = dense_region(2, 1, 256, 32);
    assert!(cuts == 0 && sure > 10 && wrong == 0);
}

#[test]
fn dense_regions_of_four() {
    for order in [64, 256] {
        for apart in 1..=2 {
            let [cuts, _, wrong] = dense_region(4, apart, order, 8);
            assert!(cuts > 0 && wrong > 0);
        }
        for apart in 3..=4 {
            let [cuts, _, wrong] = dense_region(4, apart, order, 2);
            assert!(cuts > 0 && wrong > 0);
            let [cuts, sure, wrong] = dense_region(4, apart, order, 8);
            assert!(cuts == 0 && sure > 10 && wrong == 0);
        }
    }
}
