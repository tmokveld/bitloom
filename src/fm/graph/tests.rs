//! Every walk of every start is spelled by recursion, and the spelling is compared with the
//! pattern as a string. The reference knows no rows, no order and no limit.

use super::blocks::Sizes;
use super::lines::{Lines, ROWS};
use super::list::{List, Pool};
use super::rows::{Edges, Kind};
use super::sort::to_cut;
use super::walks::{Radix, pack};
use super::{Built, Error, Found, GraphFmIndex, Place};
use crate::kmer::tests::oracle::{random, record};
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

/// What the builder says of a row.
struct Row {
    shared: u32,
    len: u32,
    cut: bool,
    starts: Vec<u32>,
}

/// All rows, with that of the end.
fn rows(built: &Built) -> Vec<Row> {
    let rows = &built.rows;
    let end = Row {
        shared: 0,
        len: 1,
        cut: false,
        starts: Vec::new(),
    };
    let others = rows.all().map(|row| {
        let least = rows.least(row.number as usize);
        let (len, cut) = match row.kind {
            Kind::Settled => (least, false),
            Kind::Cut(len) => (len, true),
            Kind::Open { .. } => panic!("row {} is still open", row.number),
        };
        Row {
            shared: row.shared,
            len,
            cut,
            starts: row.starts.map(|at| rows.start(at)).collect(),
        }
    });
    [end].into_iter().chain(others).collect()
}

/// Searches the rows by themselves, without lines and with counting from the first row.
struct Slow<'a> {
    built: &'a Built,
    rows: &'a [Row],
}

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
        let Built { edges, order, .. } = self.built;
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
        let is_short = |row: &Row| row.cut && (row.len as usize) < read;
        rows.len() == 1 && is_short(&self.rows[rows.start])
    }

    fn places(&self, rows: core::ops::Range<usize>) -> Places {
        let starts = self.rows[rows].iter().flat_map(|row| &row.starts);
        let places = starts.map(|&start| self.built.records.locate(start));
        places.collect()
    }
}

/// The key of every row, as the edges alone spell it, with `$` behind the end of a walk. Also
/// checks that the key of a row begins the one that each of its edges spells.
fn spelled_keys(edges: &Edges, rows: &[Row]) -> Vec<Vec<u8>> {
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
    let keys = rows.iter().enumerate();
    let keys: Vec<_> = keys.map(|(i, row)| spell(i, row.len as usize)).collect();
    for (row, target) in all {
        let longer = [&[base(row)], &keys[target][..]].concat();
        assert!(longer.starts_with(&keys[row]), "{row} and {target}");
    }
    keys
}

/// Check by the reference, which has longer walks than the order, what the rows promise. Returns
/// how many have several starts and no mark.
fn check_rows(built: &Built, rows: &[Row], reference: &Reference) -> usize {
    let order = built.order as usize;
    let keys = spelled_keys(&built.edges, rows);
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
        assert_eq!(rows[row + 1].shared as usize, common);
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
        let starts = rows[row].starts.iter();
        let starts = starts.map(|&start| built.records.locate(start));
        assert_eq!(starts.collect::<Vec<_>>(), places, "{row}");
        // Without a mark all starts spell the same, however long it is.
        if !rows[row].cut {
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
    /// Rows that have several starts and no mark.
    several: usize,
    /// Indexes that are the same however the work was divided, and those with other cuts.
    same: usize,
    other: usize,
}

/// Any way to divide the work.
fn any_sizes(draw: &mut impl FnMut() -> usize) -> Sizes {
    Sizes {
        block: 1 + (draw() % 4) as u32,
        depth: [1, 2, 4, 8, 32, 256][draw() % 6],
        enough: [0, 5, 1 << 22][draw() % 3],
    }
}

/// Compare what the rows say of all patterns.
fn check(
    graph: &Plain,
    order: usize,
    limit: usize,
    draw: &mut impl FnMut() -> usize,
    seen: &mut Seen,
) {
    let sizes = any_sizes(draw);
    let built = Built::with(&graph.segments(), order, limit, |_| sizes).unwrap();
    let case = || format!("order {order}, limit {limit}, {sizes:?}: {graph:?}");
    let rows = rows(&built);
    let cuts = rows.iter().filter(|row| row.cut).count();
    let pairs = rows.iter().map(|row| row.starts.len()).sum::<usize>();
    assert!(pairs <= limit, "{}", case());
    if cuts == 0 {
        assert_eq!(built.passes, 0, "{}", case());
    }
    seen.cut += usize::from(cuts > 0);
    seen.closed += usize::from(built.passes > 0);
    assert!(built.passes < 2, "{}", case());
    let slow = Slow {
        built: &built,
        rows: &rows,
    };
    let reference = Reference::new(graph, built.order as usize + 3);
    seen.several += check_rows(&built, &rows, &reference);
    let patterns: Vec<_> = reference.patterns(draw).into_iter().collect();
    let answers: Vec<_> = patterns.iter().map(|pattern| slow.find(pattern)).collect();
    let answers = answers
        .into_iter()
        .map(|(rows, exact)| (slow.places(rows), exact));
    let answers: Vec<_> = answers.collect();
    let most = built.order as usize;
    let index = GraphFmIndex::from_built(built, &graph.segments()).unwrap();
    assert_eq!((index.order(), index.cuts()), (most, cuts));
    let usual = GraphFmIndex::build(&graph.segments(), order, limit).unwrap();
    if cuts == 0 && usual.cuts() == 0 {
        assert!(
            file::save(&usual, b"") == file::save(&index, b""),
            "{}",
            case()
        );
        seen.same += 1;
    } else {
        seen.other += 1;
    }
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
    let at = [0; 4];
    Edges { edges, begin, at }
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
            let mut pattern = walk(&graph, 40, &mut draw);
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

/// What a walk spells from the begin of any segment on, until it has `len` bases or ends.
fn walk(graph: &Plain, len: usize, draw: &mut impl FnMut() -> usize) -> Vec<u8> {
    let (mut text, numbers) = (Vec::new(), graph.numbers());
    let links = graph.all_links();
    let mut segment = numbers[draw() % numbers.len()];
    loop {
        text.extend(graph.text(segment));
        let next = links.range((segment, 0)..=(segment, usize::MAX));
        let next: Vec<_> = next.map(|link| link.1).collect();
        if text.len() >= len || next.is_empty() {
            return text;
        }
        segment = next[draw() % next.len()];
    }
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
    for _ in 0..600 - 300 * (seed % 2) {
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
        check(&graph, order, limit, &mut draw, &mut seen);
    }
    let common = seen.inexact > 10_000 && seen.cut > 60 && seen.several > 400;
    assert!(
        common && seen.closed > 20 && seen.same > 100 && seen.other > 50,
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

/// One pass closes the rows, even if keys have to be made shorter to different lengths and some of
/// them lie within others, or if what rows share takes two bytes. That is so in few graphs, so
/// this only builds them.
#[test]
fn closed_at_once() {
    let mut draw = random(99);
    let mut closed = [0; 2];
    for i in 0..8000 {
        let long = i % 16 == 0;
        let mut graph = if long {
            repeats(&mut draw)
        } else {
            small(&mut draw)
        };
        let numbers = graph.numbers();
        for _ in 0..if long { 0 } else { draw() % 8 } {
            let mut number = || numbers[draw() % numbers.len()];
            graph.links.push((number(), number()));
        }
        let order = if long { 512 } else { 64 };
        let bases = bases(&graph);
        let limit = bases + draw() % (1 + bases);
        let sizes = any_sizes(&mut draw);
        let built = Built::with(&graph.segments(), order, limit, |_| sizes).unwrap();
        assert!(built.passes < 2, "limit {limit}, {sizes:?}: {graph:?}");
        closed[usize::from(long)] += built.passes;
    }
    assert!(closed[0] > 500 && closed[1] > 50, "{closed:?}");
}

/// Copies of a text with some bases changed, one behind the other, and with sites of several
/// bases in some. If there are few of both, keys get very long. Walks can go back.
fn repeats(draw: &mut impl FnMut() -> usize) -> Plain {
    let len = 30 + draw() % 60;
    let unit = record(draw, len, 0);
    let mut graph = Plain::default();
    let mut ends: Vec<usize> = Vec::new();
    let often = [1, 2, 9][draw() % 3];
    let add = |graph: &mut Plain, ends: &[usize], text: Vec<u8>| {
        let number = graph.texts.len();
        graph.texts.insert(number, text);
        graph.links.extend(ends.iter().map(|&end| (end, number)));
        number
    };
    for _ in 0..3 + draw() % 4 {
        let mut copy = unit.clone();
        if draw().is_multiple_of(often) {
            let at = draw() % copy.len();
            copy[at] = b"ACGT"[draw() % 4];
        }
        let mut begin = 0;
        let sites = if draw().is_multiple_of(often) {
            draw() % 3
        } else {
            0
        };
        for _ in 0..sites {
            let at = (begin + 1 + draw() % 20).min(copy.len() - 1);
            ends = vec![add(&mut graph, &ends, copy[begin..at].to_vec())];
            let first = draw();
            let site = 0..2 + draw() % 2;
            let site = site.map(|i| add(&mut graph, &ends, vec![b"ACGT"[(first + i) % 4]]));
            ends = site.collect();
            begin = at;
        }
        ends = vec![add(&mut graph, &ends, copy[begin..].to_vec())];
    }
    let count = graph.texts.len();
    for _ in 0..draw() % 3 {
        graph.links.push((draw() % count, draw() % count));
    }
    graph
}

/// Keys of hundreds of bases, which are read in many steps, joined, or cut on the way.
fn long_keys(seed: u32) {
    let mut draw = random(seed);
    let (mut same, mut cut, mut inexact) = (0, 0, 0);
    for _ in 0..60 {
        let graph = repeats(&mut draw);
        let order = 32 << (draw() % 5);
        let build = |limit, sizes: Option<Sizes>| {
            let usual = Sizes::new(bases(&graph));
            let sizes = sizes.unwrap_or(usual);
            let built = Built::with(&graph.segments(), order, limit, |_| sizes).unwrap();
            assert!(built.passes < 2, "{graph:?}");
            GraphFmIndex::from_built(built, &graph.segments()).unwrap()
        };
        let whole = build(1 << 22, None);
        let bytes = file::save(&whole, b"");
        let limit = bases(&graph) * (100 + draw() % 100) / 100;
        let mut indexes = vec![build(limit, None)];
        for _ in 0..4 {
            let sizes = any_sizes(&mut draw);
            let index = build(1 << 22, Some(sizes));
            if whole.cuts() == 0 && index.cuts() == 0 {
                assert!(file::save(&index, b"") == bytes, "{sizes:?}: {graph:?}");
                same += 1;
            }
            indexes.push(build(limit, Some(sizes)));
        }
        cut += indexes.iter().filter(|index| index.cuts() > 0).count();
        indexes.push(whole);
        for _ in 0..15 {
            let mut pattern = walk(&graph, 2 * order, &mut draw);
            if draw().is_multiple_of(2) {
                let at = draw() % pattern.len();
                pattern[at] = b"ACGT"[draw() % 4];
            }
            pattern.truncate(1 + draw() % pattern.len());
            let expected = walk_sets(&graph, &pattern);
            for index in &indexes {
                let found = index.find(&pattern);
                let exact = found.exact();
                let found = list(found);
                assert!(found.is_superset(&expected), "{graph:?}");
                assert!(!exact || found == expected, "{graph:?}");
                let sure = index.cuts() == 0 && pattern.len() <= order;
                assert!(exact || !sure, "{graph:?}");
                inexact += usize::from(!exact);
            }
        }
    }
    assert!(
        same > 150 && cut > 50 && inexact > 100,
        "{same}, {cut}, {inexact}"
    );
}

#[test]
fn long_keys_1() {
    long_keys(96);
}

#[test]
fn long_keys_2() {
    long_keys(97);
}

/// Those that would grow most for each start they have are cut first, and no more than it takes.
#[test]
fn which_keys_are_cut() {
    // How many pairs each would get, how many it has, and its number.
    let keys = [(4, 2, 0), (9, 3, 1), (2, 2, 2), (6, 2, 3), (6, 2, 4)];
    let cut = |most| to_cut(keys.into_iter(), 5, most);
    for (most, expected) in [
        (32, &[][..]),
        (31, &[1]),
        (26, &[1]),
        (25, &[1, 3]),
        (22, &[1, 3]),
        (21, &[1, 3, 4]),
        (17, &[0, 1, 3, 4]),
        (16, &[0, 1, 3, 4]),
    ] {
        assert_eq!(cut(most), expected, "at most {most}");
    }
}

/// Two walks that spell the same and meet again are one. Else there would be 2^30 here.
#[test]
fn sites_with_the_same_base_twice() {
    let mut draw = random(98);
    let texts: Vec<_> = (0..30)
        .map(|_| (record(&mut draw, 3, 0), record(&mut draw, 1, 0)))
        .collect();
    let mut graph = Plain::default();
    for (text, base) in texts.iter().chain(&texts) {
        let number = graph.texts.len();
        graph.texts.insert(number, text.clone());
        for site in [number + 1, number + 2] {
            graph.texts.insert(site, base.clone());
            graph.links.extend([(number, site), (site, number + 3)]);
        }
    }
    graph.texts.insert(graph.texts.len(), b"ACGT".to_vec());
    for depth in [8, 256] {
        let sizes = Sizes {
            depth,
            ..Sizes::new(bases(&graph))
        };
        let limit = 2 * bases(&graph);
        let built = Built::with(&graph.segments(), 256, limit, |_| sizes).unwrap();
        let index = GraphFmIndex::from_built(built, &graph.segments()).unwrap();
        assert_eq!(index.cuts(), 0);
        let pattern = walk(&graph, 200, &mut draw);
        let found = index.find(&pattern);
        assert!(found.exact());
        assert_eq!(list(found), walk_sets(&graph, &pattern));
    }
}

/// Some parts of this graph need more than their share, and the last one of them only has enough
/// once others are done.
#[test]
fn what_others_leave() {
    let copy = "GTTAATACAGTCGGGGGCTTCGCGCGCCAAGT";
    let last = "ATACAGTCGGTGGCTTCGCGCGCCAAGT";
    let first = "GTTAATACAGTCGGGGGCTTCGCGCGCCAATT";
    let texts = [first, "GTTA", "C", "G", "T", last, copy];
    let texts: Vec<_> = texts.into_iter().enumerate().collect();
    let links = [
        (0, 1),
        (1, 2),
        (1, 3),
        (1, 4),
        (2, 5),
        (3, 5),
        (4, 5),
        (5, 6),
        (5, 3),
    ];
    let graph = Plain::new(&texts, &links);
    let sizes = Sizes {
        block: 3,
        ..Sizes::new(bases(&graph))
    };
    let cuts = |limit| {
        let built = Built::with(&graph.segments(), 64, limit, |_| sizes).unwrap();
        rows(&built).iter().filter(|row| row.cut).count()
    };
    assert_eq!(cuts(134), 0);
    assert!(cuts(110) > 0);
}

/// Lists of many walks are sorted in two steps.
#[test]
fn many_walks_in_order() {
    let mut draw = random(99);
    let mut radix = Radix::default();
    for len in [0, 1, 2047, 2048, 5000, 70_000, 3000] {
        for bits in [3, 64] {
            let walks = (0..len).map(|_| {
                let key = (draw() as u64) << 32 ^ draw() as u64;
                let key = key >> (64 - bits) << (64 - bits);
                pack(key, 0, (draw() % 1000) as u32, 0)
            });
            let mut walks: Vec<_> = walks.collect();
            let mut expected = walks.clone();
            expected.sort_unstable();
            radix.sort(&mut walks);
            assert!(walks == expected, "{len} walks with {bits} bits");
        }
    }
}

/// Lists of several pieces, which are used again.
#[test]
fn long_lists() {
    let mut pool = Pool::default();
    for len in [0, 1, 16_384, 16_385, 40_000, 7] {
        let mut list = List::default();
        let number = |i: usize| (i * i) as u32 ^ len as u32;
        for i in 0..len {
            list.push(number(i), &mut pool);
        }
        assert_eq!(list.len(), len);
        assert!((0..len).all(|i| list.get(i) == number(i)));
        assert!(list.iter().eq((0..len).map(number)));
        let mut drained = Vec::new();
        list.drain(&mut pool, |number| drained.push(number));
        assert!(drained.into_iter().eq((0..len).map(number)));
    }
}

#[test]
fn errors() {
    let graph = Plain::new(&[(0, "ACGNT")], &[]);
    let build = |order, limit| Built::new(&graph.segments(), order, limit).err();
    assert_eq!(build(0, 9), Some(Error::Order));
    assert_eq!(build((1 << 30) + 1, 9), Some(Error::Order));
    assert_eq!(build(4, 3), Some(Error::Limit { bases: 4 }));
    assert_eq!(build(4, 4), None);
    let graph = Plain::new(&[(3, "")], &[]);
    let error = Built::new(&graph.segments(), 4, 4).err();
    assert_eq!(
        error,
        Some(Error::Graph(segments::Error::EmptySegment { segment: 3 }))
    );
}
