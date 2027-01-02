//! Every walk of every start is spelled by recursion, and the spelling is compared with the
//! pattern as a string. The reference knows no rows, no order and no limit.

use super::first::MOST;
use super::keys::Edges;
use super::lines::{Lines, ROWS};
use super::{Built, Error, Found, GraphFmIndex, Place};
use crate::kmer::tests::oracle::random;
use crate::seed_index::graph::tests::{Plain, small, small_with_both, spell};
use crate::segments;
use std::collections::{BTreeMap, BTreeSet};

mod file;
mod others;

type Places = BTreeSet<(usize, usize)>;

/// What the walks from a start spell.
type Spelled = ((usize, usize), BTreeSet<Vec<u8>>);

/// What the walks from every start spell, up to some length.
struct Reference {
    spelled: Vec<Spelled>,
    len: usize,
}

impl Reference {
    fn new(graph: &Plain, len: usize) -> Self {
        let numbers = graph.numbers().into_iter();
        let starts = numbers.flat_map(|n| (0..graph.text(n).len()).map(move |start| (n, start)));
        let spelled = starts.map(|(segment, start)| {
            let walks = graph.walks(segment, start, len);
            let texts = walks.iter().map(|walk| spell(walk).to_ascii_uppercase());
            ((segment, start), texts.collect())
        });
        let spelled = spelled.collect();
        Self { spelled, len }
    }

    /// Where a pattern begins.
    fn find(&self, pattern: &[u8]) -> Places {
        assert!(pattern.len() <= self.len);
        if pattern.is_empty() || pattern.iter().any(|&base| code(base).is_none()) {
            return Places::new();
        }
        let pattern = pattern.to_ascii_uppercase();
        let begins = |texts: &BTreeSet<Vec<u8>>| texts.iter().any(|t| t.starts_with(&pattern));
        let found = self.spelled.iter().filter(|(_, texts)| begins(texts));
        found.map(|&(place, _)| place).collect()
    }

    /// All patterns that a walk spells, and as many with one base changed.
    fn patterns(&self, draw: &mut impl FnMut() -> usize) -> BTreeSet<Vec<u8>> {
        let mut patterns = BTreeSet::new();
        for text in self
            .spelled
            .iter()
            .flat_map(|(_, texts)| texts.iter().take(20))
        {
            patterns.extend((1..=text.len()).map(|len| text[..len].to_vec()));
        }
        let changed = patterns.iter().cloned().map(|mut pattern| {
            let at = draw() % pattern.len();
            pattern[at] = b"ACGT"[draw() % 4];
            pattern
        });
        let changed: Vec<_> = changed.collect();
        patterns.extend(changed);
        patterns
    }
}

fn expected(graph: &Plain, pattern: &[u8]) -> Places {
    Reference::new(graph, pattern.len()).find(pattern)
}

#[test]
fn reference_follows_links() {
    // Over three segments, and twice around a cycle.
    let graph = Plain::new(&[(0, "AC"), (1, "g"), (2, "TT")], &[(0, 1), (1, 2), (2, 0)]);
    assert_eq!(expected(&graph, b"CGTT"), [(0, 1)].into());
    assert_eq!(expected(&graph, b"GTTACGTTACG"), [(1, 0)].into());
    assert!(expected(&graph, b"CGTA").is_empty());
    assert!(expected(&graph, b"").is_empty());
    // Not in the segments by themselves.
    let apart = Plain {
        links: vec![],
        ..graph
    };
    assert!(expected(&apart, b"CGTT").is_empty());
    assert_eq!(expected(&apart, b"T"), [(2, 0), (2, 1)].into());
    // Not over a break.
    let broken = Plain::new(&[(0, "AC"), (1, "NG")], &[(0, 1)]);
    assert!(expected(&broken, b"CNG").is_empty());
    assert!(expected(&broken, b"CG").is_empty());
}

fn code(base: u8) -> Option<usize> {
    b"ACGT".iter().position(|&b| b == base.to_ascii_uppercase())
}

/// Searches the rows by themselves, without lines and with counting from the first row.
struct Slow<'a>(&'a Built);

/// The sources of the edges with `base` into some rows.
fn sources(edges: &Edges, base: usize, low: usize, high: usize) -> (usize, usize) {
    let edge = |row: &usize| edges.edges[*row] >> base & 1 == 1;
    let first = |row: &usize| edge(row) && edges.edges[*row] >> (4 + base) & 1 == 1;
    if !(low..high).any(|row| edge(&row)) {
        return (0, 0);
    }
    let begin = edges.begin[base] as usize;
    let goes_on = edges.edges[low] >> (4 + base) & 1 == 0;
    let from = begin + (0..low).filter(first).count() - usize::from(goes_on);
    (from, begin + (0..high).filter(first).count())
}

impl Slow<'_> {
    /// The rows that a pattern reaches, and whether nothing else can begin there.
    fn find(&self, pattern: &[u8]) -> (core::ops::Range<usize>, bool) {
        let Built { edges, order, .. } = self.0;
        let none = (0..0, true);
        let Some(codes) = pattern.iter().map(|&b| code(b)).collect::<Option<Vec<_>>>() else {
            return none;
        };
        let mut codes = codes.into_iter().rev();
        let Some(base) = codes.next() else {
            return none;
        };
        let (mut low, mut high) = (edges.begin[base] as usize, edges.begin[base + 1] as usize);
        let mut exact = true;
        for (base, read) in codes.zip(1..) {
            exact &= !self.short(low..high, read);
            (low, high) = sources(edges, base, low, high);
            if low >= high {
                return none;
            }
        }
        if low >= high {
            return none;
        }
        exact &= !self.short(low..high, pattern.len()) && pattern.len() <= *order as usize;
        (low..high, exact)
    }

    fn short(&self, rows: core::ops::Range<usize>, read: usize) -> bool {
        let keys = &self.0.rows.keys;
        rows.len() == 1 && keys.is_cut(rows.start) && (keys.len[rows.start] as usize) < read
    }

    fn places(&self, rows: core::ops::Range<usize>) -> Places {
        let starts = rows.flat_map(|row| self.0.rows.of(row));
        starts.map(|&start| self.0.records.locate(start)).collect()
    }
}

/// The key of every row, as the edges alone spell it, with `$` behind the end of a walk. Also
/// checks that the key of a row begins the one that each of its edges spells.
fn spelled_keys(built: &Built) -> Vec<Vec<u8>> {
    let (len, edges) = (&built.rows.keys.len, &built.edges);
    // The row and the target of every edge.
    let mut all = Vec::new();
    for (base, &begin) in edges.begin[..4].iter().enumerate() {
        let mut behind = begin as usize;
        for (target, bits) in edges.edges.iter().enumerate() {
            if bits >> base & 1 == 1 {
                behind += usize::from(bits >> (4 + base) & 1);
                all.push((behind - 1, target));
            }
        }
        assert_eq!(behind, edges.begin[base + 1] as usize);
    }
    let targets: BTreeMap<_, _> = all.iter().copied().collect();
    let base = |row: usize| {
        b"ACGT"[edges.begin[1..4]
            .iter()
            .filter(|&&b| b as usize <= row)
            .count()]
    };
    let spell = |mut row: usize, len: usize| {
        let mut key = Vec::new();
        while key.len() < len {
            if row == 0 {
                key.push(b'$');
            } else {
                key.push(base(row));
                row = targets[&row];
            }
        }
        key
    };
    let keys: Vec<_> = (0..len.len())
        .map(|row| spell(row, len[row] as usize))
        .collect();
    for (row, target) in all {
        let longer = [&[base(row)], &keys[target][..]].concat();
        assert!(longer.starts_with(&keys[row]), "{row} and {target}");
    }
    keys
}

/// Check by the reference, which has longer walks than the order, what the rows promise. Returns
/// how many have several starts and no mark.
fn check_rows(built: &Built, reference: &Reference) -> usize {
    let order = built.order as usize;
    let (rows, keys) = (&built.rows, spelled_keys(built));
    // Without what follows a break, which is as the end.
    let padded = reference.spelled.iter().map(|(place, texts)| {
        let texts = texts.iter().map(|text| {
            let len = text
                .iter()
                .take_while(|&&base| code(base).is_some())
                .count();
            let mut text = text[..len].to_vec();
            text.resize(reference.len, b'$');
            text
        });
        (*place, texts.collect::<BTreeSet<_>>())
    });
    let padded: Vec<_> = padded
        .filter(|(_, t)| t.iter().all(|t| t[0] != b'$'))
        .collect();
    for (row, pair) in keys.windows(2).enumerate() {
        let common = pair[0]
            .iter()
            .zip(&pair[1])
            .take_while(|(a, b)| a == b)
            .count();
        assert!(pair[0] < pair[1] && common < pair[0].len(), "{pair:?}");
        assert_eq!(rows.keys.shared[row + 1] as usize, common);
    }
    for text in padded.iter().flat_map(|(_, texts)| texts) {
        assert_eq!(keys.iter().filter(|key| text.starts_with(key)).count(), 1);
    }
    let mut several = 0;
    for (row, key) in keys.iter().enumerate() {
        assert!(key.len() <= order);
        let with = padded.iter().map(|(place, texts)| {
            let texts = texts.iter().filter(|text| text.starts_with(key));
            (
                *place,
                texts.map(|text| &text[..order]).collect::<BTreeSet<_>>(),
            )
        });
        let with: Vec<_> = with.filter(|(_, texts)| !texts.is_empty()).collect();
        let places: Vec<_> = with.iter().map(|&(place, _)| place).collect();
        let starts = rows
            .of(row)
            .iter()
            .map(|&start| built.records.locate(start));
        assert_eq!(starts.collect::<Vec<_>>(), places, "{row}");
        // Without a mark all starts spell the same, however long it is.
        if !rows.keys.is_cut(row) {
            let text = String::from_utf8_lossy(key);
            assert!(
                with.windows(2).all(|pair| pair[0].1 == pair[1].1),
                "{text} has no mark"
            );
            several += usize::from(with.len() > 1);
        }
        for (i, base) in b"ACGT".iter().enumerate() {
            let longer = [&[*base], &key[..]].concat();
            let mut texts = padded.iter().flat_map(|(_, texts)| texts);
            let edge = texts.any(|text| text.starts_with(&longer));
            assert_eq!(built.edges.edges[row] >> i & 1 == 1, edge, "{row}");
        }
    }
    several
}

/// How often the random graphs had what they are meant to have.
#[derive(Debug, Default)]
struct Seen {
    inexact: usize,
    cut: usize,
    /// Indexes in which keys had to be made shorter, and those where once was not enough.
    closed: usize,
    closed_again: usize,
    /// Rows that have several starts and no mark.
    several: usize,
}

/// Compare what the rows say of all patterns.
fn check(
    graph: &Plain,
    order: usize,
    limit: usize,
    first: u32,
    draw: &mut impl FnMut() -> usize,
    seen: &mut Seen,
) {
    let built = Built::new(&graph.segments(), order, limit, first).unwrap();
    let case = || format!("order {order}, limit {limit}, first {first}: {graph:?}");
    let keys = &built.rows.keys;
    let cuts = (0..keys.rows()).filter(|&row| keys.is_cut(row)).count();
    if cuts == 0 {
        assert_eq!(built.passes, 0, "{}", case());
    }
    seen.cut += usize::from(cuts > 0);
    seen.closed += usize::from(built.passes > 0);
    seen.closed_again += usize::from(built.passes > 1);
    let slow = Slow(&built);
    let reference = Reference::new(graph, built.order as usize + 3);
    seen.several += check_rows(&built, &reference);
    let patterns: Vec<_> = reference.patterns(draw).into_iter().collect();
    let answers: Vec<_> = patterns.iter().map(|pattern| slow.find(pattern)).collect();
    let answers = answers
        .into_iter()
        .map(|(rows, exact)| (slow.places(rows), exact));
    let answers: Vec<_> = answers.collect();
    let most = built.order as usize;
    let index = GraphFmIndex::from_built(built, &graph.segments()).unwrap();
    assert_eq!((index.order(), index.cuts()), (most, cuts));
    // All of this is asked of an index from a file.
    let index = file::reload(&index);
    assert_eq!((index.order(), index.cuts()), (most, cuts));
    let checked = index.with_graph(&graph.segments()).unwrap();
    for (pattern, answer) in patterns.iter().zip(&answers) {
        let (found, places) = (index.find(pattern), reference.find(pattern));
        let text = String::from_utf8_lossy(pattern);
        assert_eq!(
            (list(found.clone()), found.exact()),
            *answer,
            "{text}, {}",
            case()
        );
        assert_eq!(found.is_empty(), answer.0.is_empty());
        assert!(
            answer.0.is_superset(&places),
            "{text} is missed, {}",
            case()
        );
        if answer.1 {
            assert_eq!(answer.0, places, "{text}, {}", case());
        } else {
            seen.inexact += 1;
            assert!(cuts > 0 || pattern.len() > most, "{text}, {}", case());
        }
        let sure = checked
            .find(pattern)
            .into_iter()
            .map(|p| (p.segment, p.start));
        assert_eq!(sure.collect::<Places>(), places, "{text}, {}", case());
    }
    check_many(&index, &patterns, &answers);
}

/// The places, which have to come in order.
fn list(places: impl IntoIterator<Item = Place>) -> Places {
    let places = places.into_iter().map(|place| (place.segment, place.start));
    let places: Vec<_> = places.collect();
    assert!(places.is_sorted_by(|a, b| a < b), "{places:?}");
    places.into_iter().collect()
}

/// Compare calls for many patterns with those for one.
fn check_many(index: &GraphFmIndex, patterns: &[Vec<u8>], answers: &[(Places, bool)]) {
    let mut found: Vec<Found<'_>> = Vec::new();
    index.find_all(patterns, |i, one| {
        assert_eq!((i, one.exact()), (found.len(), answers[i].1));
        found.push(one);
    });
    assert_eq!(found.len(), patterns.len());
    let mut places = vec![Vec::new(); patterns.len()];
    let mut last = 0;
    index.locate_all(&found, |i, place| {
        assert!(last <= i);
        last = i;
        places[i].push(place);
    });
    for (places, answer) in places.into_iter().zip(answers) {
        assert_eq!(list(places), answer.0);
    }
}

/// Random edges, which need not be those of any graph. Some rows have none.
fn random_edges(draw: &mut impl FnMut() -> usize, rows: usize, often: usize) -> Edges {
    let mut edges: Vec<u8> = (0..rows)
        .map(|_| match draw() % often {
            0 => (draw() % 256) as u8,
            _ => 16 << (draw() % 4) | 1 << (draw() % 4),
        })
        .collect();
    let mut begin = [1 + (draw() % 9) as u32; 5];
    for base in 0..4 {
        let mut new = true;
        begin[base + 1] = begin[base];
        for at in &mut edges {
            if *at >> base & 1 == 1 {
                // The first edge has a new source, and most others do.
                let first = new || draw() % often != 1 || *at >> (4 + base) & 1 == 1;
                *at = *at & !(16 << base) | u8::from(first) << (4 + base);
                begin[base + 1] += u32::from(first);
                new = false;
            }
        }
        let mut next = 1;
        for at in edges.iter_mut().rev() {
            if *at >> base & 1 == 1 {
                next = *at >> (4 + base) & 1;
            }
            *at = *at & !(16 << base) | next << (4 + base);
        }
    }
    begin[4] = rows as u32;
    Edges { edges, begin }
}

/// All steps between rows near the borders of lines and of their halves, and random ones.
#[test]
fn lines_count_as_the_edges_say() {
    let mut draw = random(94);
    let (mut dense, mut empty) = (0, 0);
    for round in 0..150 {
        // All numbers of rows that the last line can have.
        let rows = 1 + round % ROWS + ROWS * (round % 3);
        let often = [2, 8, 30, 200][draw() % 4];
        let edges = random_edges(&mut draw, rows, often);
        let cut: Vec<_> = (0..rows as u32)
            .filter(|_| draw().is_multiple_of(300))
            .collect();
        let lens = cut.iter().map(|_| 1 + (draw() % 9) as u32).collect();
        let lines = Lines::new(&edges, cut.clone(), lens);
        dense += usize::from(!lines.dense.is_empty());
        let near = |row: &usize| (row + 2) % (ROWS / 2) < 4 || rows - row < 3;
        let mut ends: Vec<_> = (0..=rows).filter(near).collect();
        ends.extend((0..20).map(|_| draw() % (rows + 1)));
        for &low in &ends {
            for &high in ends.iter().filter(|&&high| low < high) {
                for base in 0..4 {
                    let expected = sources(&edges, base, low, high);
                    let ((from, to), flag) = lines.step(base, low, high);
                    if expected == (0, 0) {
                        empty += 1;
                        assert!(from >= to, "{base}, {low}..{high} of {rows}");
                    } else {
                        assert_eq!((from, to), expected, "{base}, {low}..{high} of {rows}");
                    }
                    let line = low / ROWS;
                    assert_eq!(flag, cut.iter().any(|&row| row as usize / ROWS == line));
                }
            }
        }
        for row in (0..rows).filter(|&row| (edges.edges[row] & 15).is_power_of_two()) {
            let base = (edges.edges[row] & 15).trailing_zeros() as usize;
            assert_eq!(lines.source(row), sources(&edges, base, row, row + 1).0);
        }
    }
    assert!(dense > 30 && empty > 10_000, "{dense}, {empty}");
}

/// Patterns that are far longer than the order, over many links and around cycles.
#[test]
fn checked_in_the_graph() {
    let mut draw = random(95);
    let (mut inexact, mut wrong) = (0, 0);
    for round in 0..300 {
        let graph = if round % 2 == 0 {
            small(&mut draw)
        } else {
            small_with_both(&mut draw)
        };
        let limit = bases(&graph) + [0, 3, 1 << 20][draw() % 3];
        let index = GraphFmIndex::build(&graph.segments(), 1 << (draw() % 4), limit).unwrap();
        let checked = index.with_graph(&graph.segments()).unwrap();
        for _ in 0..20 {
            let (mut pattern, numbers) = (Vec::new(), graph.numbers());
            let mut segment = numbers[draw() % numbers.len()];
            while pattern.len() < 40 {
                pattern.extend(graph.text(segment));
                let links = graph
                    .all_links()
                    .into_iter()
                    .filter(|link| link.0 == segment);
                let next: Vec<_> = links.map(|link| link.1).collect();
                if next.is_empty() {
                    break;
                }
                segment = next[draw() % next.len()];
            }
            if draw().is_multiple_of(2) {
                let at = draw() % pattern.len();
                pattern[at] = b"ACGT"[draw() % 4];
            }
            let found = index.find(&pattern);
            inexact += usize::from(!found.exact());
            let (found, sure) = (list(found), list(checked.find(&pattern)));
            assert!(found.is_superset(&sure));
            wrong += usize::from(found != sure);
            assert_eq!(sure, walk_sets(&graph, &pattern), "{graph:?}");
        }
    }
    assert!(inexact > 500 && wrong > 20, "{inexact}, {wrong}");
}

/// Where a pattern begins. There can be too many walks to spell them all, so this keeps for
/// each length all places from which a walk spells the end of the pattern.
fn walk_sets(graph: &Plain, pattern: &[u8]) -> Places {
    let links = graph.all_links();
    let next = |segment| links.range((segment, 0)..=(segment, usize::MAX));
    let texts: Vec<_> = graph
        .numbers()
        .into_iter()
        .map(|n| (n, graph.text(n)))
        .collect();
    let mut behind: Option<Places> = None;
    for &last in pattern.iter().rev() {
        let mut now = Places::new();
        for (segment, text) in &texts {
            for (start, &base) in text.iter().enumerate() {
                let goes_on = behind.as_ref().is_none_or(|behind| {
                    behind.contains(&(*segment, start + 1))
                        || start + 1 == text.len()
                            && next(*segment).any(|link| behind.contains(&(link.1, 0)))
                });
                if goes_on && code(base).is_some() && code(base) == code(last) {
                    now.insert((*segment, start));
                }
            }
        }
        behind = Some(now);
    }
    behind.unwrap_or_default()
}

fn bases(graph: &Plain) -> usize {
    let numbers = graph.numbers().into_iter();
    let bases = numbers.map(|n| graph.text(n).iter().filter(|&&b| code(b).is_some()).count());
    bases.sum()
}

/// Graphs on one strand for even seeds and on both for others.
fn small_graphs(seed: u32) {
    let mut draw = random(seed);
    let mut seen = Seen::default();
    // Those with both strands have twice as many bases.
    for _ in 0..400 - 200 * (seed % 2) {
        let mut graph = if seed.is_multiple_of(2) {
            small(&mut draw)
        } else {
            small_with_both(&mut draw)
        };
        // More links than these have by themselves, so that keys have to be cut.
        let numbers = graph.numbers();
        for _ in 0..[0, 3, 6][draw() % 3] {
            let mut number = || numbers[draw() % numbers.len()];
            graph.links.push((number(), number()));
        }
        let order = [1, 2, 3, 4, 8, 8][draw() % 6];
        let limit = bases(&graph) + [0, 0, 1, 2, 5, 10, 1 << 20][draw() % 7];
        let first = [1, 2, 4, MOST][draw() % 4];
        check(&graph, order, limit, first, &mut draw, &mut seen);
    }
    let common = seen.inexact > 10_000 && seen.cut > 60 && seen.several > 400;
    assert!(
        common && seen.closed > 20 && seen.closed_again > 1,
        "{seen:?}"
    );
}

#[test]
fn small_graphs_1() {
    small_graphs(90);
}

#[test]
fn small_graphs_2() {
    small_graphs(92);
}

#[test]
fn small_graphs_with_both_strands_1() {
    small_graphs(91);
}

#[test]
fn small_graphs_with_both_strands_2() {
    small_graphs(93);
}

#[test]
fn errors() {
    let graph = Plain::new(&[(0, "ACGNT")], &[]);
    let build = |order, limit| Built::new(&graph.segments(), order, limit, MOST).err();
    assert_eq!(build(0, 9), Some(Error::Order));
    assert_eq!(build((1 << 30) + 1, 9), Some(Error::Order));
    assert_eq!(build(4, 3), Some(Error::Limit { bases: 4 }));
    assert_eq!(build(4, 4), None);
    let graph = Plain::new(&[(3, "")], &[]);
    let error = Built::new(&graph.segments(), 4, 4, MOST).err();
    assert_eq!(
        error,
        Some(Error::Graph(segments::Error::EmptySegment { segment: 3 }))
    );
}
