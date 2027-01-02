//! Files that are whole, damaged, and made up on purpose.
//!
//! The other tests also save and load what they build.

use super::super::{GraphFmIndex, Place, ReadError};
use super::{Edges, Places, list};
use crate::file::tests::{Slow, seal, set, word};
use crate::fm::graph::lines::{self, Bits, Line, Lines, Parts};
use crate::fm::graph::starts::Starts;
use crate::fm::places;
use crate::fm::{FmIndex, FmIndexBuilder};
use crate::kmer::tests::oracle::{random, record};
use crate::seed_index::graph::tests::Plain;

mod fixed;

pub(super) fn save(index: &GraphFmIndex, metadata: &[u8]) -> Vec<u8> {
    let mut bytes = Vec::new();
    index.write_to(&mut bytes, metadata).unwrap();
    assert_eq!(bytes.len() as u64, word(&bytes, 24));
    bytes
}

/// Save and load. The input goes on behind the index.
pub(super) fn reload(index: &GraphFmIndex) -> GraphFmIndex {
    let mut bytes = save(index, b"what the index does not know");
    bytes.push(1);
    let mut input = &bytes[..];
    let (loaded, metadata) = GraphFmIndex::read_from(&mut input).unwrap();
    assert_eq!(input, [1]);
    assert_eq!(metadata, b"what the index does not know");
    bytes.pop();
    assert!(save(&loaded, &metadata) == bytes);
    loaded
}

/// A graph with a cycle, a break, a dead end, several starts in a row, and links that share
/// an end. With more links it has dense lines, and with fewer paths cut rows.
fn graph(long: bool) -> Plain {
    let mut draw = random(111);
    let mut graph = Plain::default();
    let repeat = record(&mut draw, if long { 150 } else { 30 }, 0);
    for i in 0..8 {
        let len = if long { 20 } else { 3 } + draw() % 5;
        let mut text = record(&mut draw, len, 0);
        if i == 3 {
            text[1] = b'N';
        }
        graph.texts.insert(3 * i, text);
    }
    graph.texts.insert(30, repeat.clone());
    graph.texts.insert(40, repeat);
    graph.links = vec![
        (0, 3),
        (0, 6),
        (3, 9),
        (6, 9),
        (9, 0),
        (9, 12),
        (12, 30),
        (15, 30),
    ];
    graph
        .links
        .extend([(15, 40), (30, 18), (40, 18), (18, 18), (18, 21)]);
    if long {
        // Three sites with every base make dense lines.
        for (site, base) in (0..3).flat_map(|site| (0..4).map(move |base| (site, base))) {
            let number = 50 + 4 * site + base;
            graph.texts.insert(number, vec![b"ACGT"[base]]);
            let before = [18..19, 50..54, 54..58][site].clone();
            graph.links.extend(before.map(|from| (from, number)));
            graph.links.extend((site == 2).then_some((number, 12)));
        }
    }
    graph
}

/// One with cut rows, one without.
fn indexes(long: bool) -> [GraphFmIndex; 2] {
    let graph = graph(long);
    let bases = super::bases(&graph);
    let index = |limit| GraphFmIndex::build(&graph.segments(), 16, limit).unwrap();
    // With less, hardly any row is left. With a few other limits, one bit of a line moves an edge
    // to a row where it is as good, and no reader can tell.
    let least = bases * if long { 29 } else { 22 } / 20;
    let (cut, whole) = (index(least), index(100 * bases));
    assert!(cut.cuts() > 0 && whole.cuts() == 0);
    [cut, whole]
}

/// Search every base and some longer patterns in both ways. Every place has to be in a segment.
fn places_of_all(index: &GraphFmIndex) -> Vec<Places> {
    let patterns = ["A", "C", "G", "T", "AC", "GTA", "TTTTTTTTT", "GATTACA"];
    let mut found = Vec::new();
    index.find_all(patterns, |_, one| found.push(one));
    let mut all = vec![Vec::new(); found.len()];
    index.locate_all(&found, |i, place| all[i].push(place));
    let end = u64::from(index.stored.end);
    for (one, all) in found.into_iter().zip(&all) {
        assert!(one.into_iter().eq(all.iter().copied()));
        for &Place { segment, start } in all {
            let entries = &index.records.entries;
            let i = entries.ids().position(|id| id == segment as u64).unwrap();
            let begin = |i: usize| entries.low().get(i).map_or(end, |entry| entry.begin.into());
            assert!(begin(i) + (start as u64) < begin(i + 1));
        }
    }
    all.into_iter().map(list).collect()
}

/// Read a file after a change with right checksums, and search everything if that works.
fn tampered(bytes: &[u8], change: impl Fn(&mut Vec<u8>)) -> Result<GraphFmIndex, ReadError> {
    let mut bytes = bytes.to_vec();
    change(&mut bytes);
    seal(&mut bytes);
    let (index, _) = GraphFmIndex::read_from(&bytes[..])?;
    places_of_all(&index);
    Ok(index)
}

fn half(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(*bytes[at..].first_chunk().unwrap())
}

fn add_half(bytes: &mut [u8], at: usize, more: u32) {
    let sum = half(bytes, at).wrapping_add(more);
    bytes[at..at + 4].copy_from_slice(&sum.to_le_bytes());
}

/// Where the header has its numbers of 32 bits.
const ROWS: usize = 64;
const FORM: usize = 68;
const END: usize = 72;
const CUTS: usize = 76;
const DENSE: usize = 80;
const LATER: usize = 84;
const STORED: usize = 88;
const LISTS: usize = 92;
const STRANDS: usize = 96;
const LIMIT: usize = 100;
const ZEROS: usize = 104;
const DIGEST: usize = 112;

/// Where each section begins and how many bytes of it are in use.
fn sections(bytes: &[u8]) -> [(usize, usize); 10] {
    let count = |at: usize| half(bytes, at) as usize;
    let rows = count(ROWS);
    let lens = [
        4 * count(STRANDS),
        8 * count(STRANDS),
        64 * (rows / lines::ROWS + 1),
        128 * count(DENSE),
        4 * count(LATER),
        4 * count(CUTS),
        4 * count(CUTS),
        64 * rows.div_ceil(places::ROWS),
        4 * count(STORED),
        4 * count(LISTS),
    ];
    let mut at = 128 + (word(bytes, 32) as usize + 8).next_multiple_of(64);
    let sections = lens.map(|len| {
        let begin = at;
        at += len.next_multiple_of(64);
        (begin, len)
    });
    assert_eq!(at + 64, bytes.len());
    sections
}

/// If this fails, files that others have saved can no longer be read, or would give wrong
/// places. Then raise `VERSION` and store the new bytes here.
#[test]
fn fixed_bytes() {
    for fixed in [fixed::ONE_STRAND, fixed::BOTH_STRANDS] {
        let graph = Plain {
            both: fixed.both,
            ..Plain::new(fixed.texts, fixed.links)
        };
        let index = GraphFmIndex::build(&graph.segments(), fixed.order, fixed.limit).unwrap();
        let mut bytes = vec![0; fixed.len];
        for &(at, word) in fixed.words {
            set(&mut bytes, at, word);
        }
        let saved = save(&index, b"names");
        for at in (0..fixed.len.min(saved.len())).step_by(8) {
            let same = word(&saved, at) == word(&bytes, at);
            assert!(same, "the format has changed at byte {at}");
        }
        assert_eq!(saved.len(), fixed.len);
        let (loaded, metadata) = GraphFmIndex::read_from(&bytes[..]).unwrap();
        assert_eq!(metadata, b"names");
        assert_eq!(places_of_all(&loaded), places_of_all(&index));
        assert_eq!(loaded.limit(), fixed.limit);
    }
}

/// Another order of the links, or a link twice, gives the same bytes. Another graph does not,
/// and its index is not for this one.
#[test]
fn the_same_bytes_for_the_same_graph() {
    let mut graph = graph(true);
    let bases = super::bases(&graph);
    let build = |graph: &Plain| GraphFmIndex::build(&graph.segments(), 16, 2 * bases).unwrap();
    let index = build(&graph);
    let bytes = save(&index, b"");
    graph.links.reverse();
    graph.links.push(graph.links[2]);
    graph
        .texts
        .values_mut()
        .for_each(|text| text.make_ascii_lowercase());
    assert!(save(&build(&graph), b"") == bytes);
    assert!(reload(&index).with_graph(&graph.segments()).is_ok());
    let other = |graph: &Plain| {
        let result = index.with_graph(&graph.segments());
        assert_eq!(result.unwrap_err(), super::Error::OtherGraph);
        assert!(save(&build(graph), b"") != bytes);
    };
    let mut less = graph.clone();
    less.links.retain(|&link| link != (18, 21));
    other(&less);
    let mut base = graph.clone();
    let text = base.texts.get_mut(&9).unwrap();
    text[4] = if text[4] == b'a' { b'c' } else { b'a' };
    other(&base);
    let mut moved = graph.clone();
    let text = moved.texts.remove(&40).unwrap();
    moved.texts.insert(41, text);
    moved.links.iter_mut().for_each(|link| {
        link.0 += usize::from(link.0 == 40);
        link.1 += usize::from(link.1 == 40);
    });
    other(&moved);
}

/// Without links the digest is the same for one strand and for both, but places are not.
#[test]
fn strands_make_another_graph() {
    let one = Plain::new(&[(0, "ACGGT"), (2, "CAT")], &[]);
    let two = Plain {
        both: true,
        ..one.clone()
    };
    let digest = |graph: &Plain| graph.segments().digest().unwrap();
    assert_eq!(digest(&one), digest(&two));
    for (graph, other) in [(&one, &two), (&two, &one)] {
        let index = GraphFmIndex::build(&graph.segments(), 4, 100).unwrap();
        let index = reload(&index);
        assert!(index.with_graph(&graph.segments()).is_ok());
        let error = index.with_graph(&other.segments()).unwrap_err();
        assert_eq!(error, super::Error::OtherGraph);
    }
}

/// Graphs in which nothing can be found.
#[test]
fn no_base() {
    for texts in [&[][..], &[(3, "N")], &[(0, "NN"), (4, "n-")]] {
        let graph = Plain::new(texts, &[]);
        let index = GraphFmIndex::build(&graph.segments(), 64, 0).unwrap();
        let index = reload(&index);
        assert_eq!((index.cuts(), index.limit()), (0, 0));
        assert!(places_of_all(&index).iter().all(Places::is_empty));
        let checked = index.with_graph(&graph.segments()).unwrap();
        assert_eq!(checked.find("A"), []);
    }
}

#[test]
fn every_flip_and_every_cut() {
    for index in indexes(false) {
        let mut bytes = save(&index, b"some metadata");
        for len in 0..bytes.len() {
            let result = GraphFmIndex::read_from(&bytes[..len]);
            assert!(matches!(result, Err(ReadError::Damaged)), "{len} bytes");
        }
        for bit in 0..8 * bytes.len() {
            bytes[bit / 8] ^= 1 << (bit % 8);
            assert!(GraphFmIndex::read_from(&bytes[..]).is_err(), "bit {bit}");
            bytes[bit / 8] ^= 1 << (bit % 8);
        }
        assert!(GraphFmIndex::read_from(&bytes[..]).is_ok());
    }
}

/// What the rows say has to agree, so most changes are refused. Others can only give wrong
/// places, and every search of them ends.
fn every_byte(index: &GraphFmIndex, step: usize) -> [usize; 2] {
    let bytes = save(index, b"some metadata");
    let mut again = bytes.clone();
    let mut counts = [0; 2];
    for at in (0..bytes.len()).step_by(step) {
        let old = bytes[at];
        let flips = (0..8).map(|bit| old ^ 1 << bit);
        for new in flips.chain([0, 1, 255, old.wrapping_add(1), old.wrapping_sub(1)]) {
            again.copy_from_slice(&bytes);
            again[at] = new;
            seal(&mut again);
            let taken = match GraphFmIndex::read_from(&again[..]) {
                Ok((index, _)) => {
                    places_of_all(&index);
                    true
                }
                Err(_) => false,
            };
            counts[usize::from(taken)] += 1;
        }
    }
    counts
}

#[test]
fn every_byte_with_right_checksums() {
    for index in indexes(false) {
        let [refused, taken] = every_byte(&index, 1);
        assert!(refused > 5_000 && taken > 300, "{refused} {taken}");
    }
    // These have several lines, dense ones and lists.
    for index in indexes(true) {
        let [refused, taken] = every_byte(&index, 7);
        assert!(refused > 1_000 && taken > 100, "{refused} {taken}");
    }
}

/// One file for every rule.
#[test]
fn files_made_up_on_purpose() {
    let [cut, whole] = indexes(true);
    for index in [cut, whole] {
        let bytes = save(&index, b"some metadata");
        let at = sections(&bytes);
        let refused = |what: &str, change: &dyn Fn(&mut Vec<u8>)| {
            let result = tampered(&bytes, change);
            let damaged = matches!(result, Err(ReadError::Damaged));
            assert!(damaged, "{what}: {result:?}");
        };
        assert!(tampered(&bytes, |_| ()).is_ok());
        let count = |at: usize| half(&bytes, at) as usize;
        let counts = [DENSE, LATER, LISTS].map(count);
        assert!(
            counts[0] > 0 && counts[1] > 8 && counts[2] > 0,
            "{counts:?}"
        );

        // The header. Most numbers one more or less need no other length.
        for number in [ROWS, CUTS, DENSE, LATER, STORED, LISTS, STRANDS] {
            for more in [1, u32::MAX] {
                let what = format!("number at {number}, {more} more");
                refused(&what, &|bytes| add_half(bytes, number, more));
            }
        }
        refused("fewer places", &|bytes| add_half(bytes, END, u32::MAX));
        refused("an order of more than 2^30", &|bytes| bytes[FORM] = 31);
        refused("a key longer than the order", &|bytes| {
            // The same file, if nothing was cut.
            bytes[FORM] = 0;
            bytes[FORM + 1] |= 2 * u8::from(count(CUTS) == 0);
        });
        refused("another number of strands", &|bytes| bytes[FORM + 1] = 2);
        refused("another width of rows", &|bytes| bytes[FORM + 2] = 40);
        refused("another width of places", &|bytes| bytes[FORM + 3] = 40);
        refused("what may come later", &|bytes| set(bytes, ZEROS, 1));

        // Zeros behind every section that does not fill its last block.
        for (begin, len) in at {
            if !len.is_multiple_of(64) {
                refused("bytes behind a section", &|bytes| bytes[begin + len] = 1);
            }
        }
        let [
            (begins, _),
            (ids, _),
            lines,
            dense,
            later,
            cuts,
            lens,
            marks,
            stored,
            lists,
        ] = at;
        refused("the first strand begins at 1", &|bytes| {
            add_half(bytes, begins, 1)
        });
        refused("two strands with a number", &|bytes| {
            let first = word(bytes, ids);
            set(bytes, ids + 8, first);
        });

        // Lines: every number in the middle, and every bit, entry and flag.
        for line in (lines.0..lines.0 + lines.1).step_by(64) {
            for at in 0..4 {
                let what = "a source more before the middle";
                refused(what, &|bytes| add_half(bytes, line + 4 * at, 1));
            }
            for byte in 16..64 {
                refused("a bit of a line", &|bytes| bytes[line + byte] ^= 4);
            }
        }
        for byte in (dense.0..dense.0 + dense.1).step_by(3) {
            refused("a bit of a dense line", &|bytes| bytes[byte] ^= 16);
        }
        // One that is neither the first nor the last edge of its source can be in another row,
        // if that has none. Then it is as good an edge as before.
        let moved = (later.0..later.0 + later.1).step_by(4).flat_map(|row| {
            [1, u32::MAX].map(|more| tampered(&bytes, |bytes| add_half(bytes, row, more)).is_ok())
        });
        let moved: Vec<_> = moved.collect();
        let taken = moved.iter().filter(|&&taken| taken).count();
        assert!(10 * taken < moved.len(), "{taken} of {}", moved.len());
        for row in (cuts.0..cuts.0 + cuts.1).step_by(4).take(3) {
            refused("a cut row twice", &|bytes| {
                let next = half(bytes, row + 4);
                let now = half(bytes, row);
                add_half(bytes, row, next.wrapping_sub(now));
            });
            refused("a cut row behind the last", &|bytes| {
                add_half(bytes, row, 1 << 30)
            });
        }
        for len in (lens.0..lens.0 + lens.1).step_by(4) {
            refused("a key of no base", &|bytes| {
                let now = half(bytes, len);
                add_half(bytes, len, 0u32.wrapping_sub(now));
            });
            refused("a key longer than the order", &|bytes| {
                add_half(bytes, len, 16)
            });
        }

        // Marks and what is stored.
        for line in (marks.0..marks.0 + marks.1).step_by(64) {
            for more in [1, u32::MAX] {
                refused("a mark more before a line", &|bytes| {
                    add_half(bytes, line, more)
                });
            }
            for byte in 4..64 {
                refused("a mark more or less", &|bytes| bytes[line + byte] ^= 32);
            }
        }
        let end = half(&bytes, END);
        for number in (stored.0..stored.0 + stored.1).step_by(4) {
            let now = half(&bytes, number);
            refused("no such list", &|bytes| {
                add_half(bytes, number, (u32::MAX - 9).wrapping_sub(now));
            });
            if now >= end {
                for more in [1, u32::MAX] {
                    refused("another list", &|bytes| add_half(bytes, number, more));
                }
            }
        }
        let list = lists.0;
        refused("a list with more starts", &|bytes| add_half(bytes, list, 1));
        refused("a list with fewer starts", &|bytes| {
            add_half(bytes, list, u32::MAX)
        });
        refused("a start twice", &|bytes| {
            let pair = [1, 2].map(|i| half(bytes, list + 4 * i));
            add_half(bytes, list + 4, pair[1] - pair[0]);
        });
        let last = list + 4 * half(&bytes, list) as usize;
        refused("a start at the end", &|bytes| {
            let now = half(bytes, last);
            add_half(bytes, last, end - now);
        });

        // These are only claims about the graph. They make no difference to a search.
        for (number, what) in [(LIMIT, "limit"), (DIGEST, "digest")] {
            let other = tampered(&bytes, |bytes| add_half(bytes, number, 1));
            let other = other.unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_eq!(places_of_all(&other), places_of_all(&index));
            let graph = graph(true);
            assert_eq!(other.with_graph(&graph.segments()).is_ok(), number == LIMIT);
        }
    }
}

/// Edges into `rows` rows from all rows, the first `start` ones excepted. Each source has one
/// edge or more, all with its base, and in the order of the sources.
fn edges_from(draw: &mut impl FnMut() -> usize, rows: usize, start: usize) -> Edges {
    let mut ends = [start, 0, 0, 0, rows];
    ends[1..4].fill_with(|| start + draw() % (rows + 1 - start));
    ends.sort_unstable();
    let mut edges = vec![0; rows];
    let often = [2, 9, 100][draw() % 3];
    for base in 0..4 {
        let sources = ends[base + 1] - ends[base];
        let more = (0..rows - sources)
            .filter(|_| draw().is_multiple_of(often))
            .count();
        // Of all rows so many have an edge with this base.
        let (mut targets, mut later) = (sources + usize::from(sources > 0) * more, more);
        let (mut first, mut new) = (true, Vec::new());
        for (row, at) in edges.iter_mut().enumerate() {
            if draw() % (rows - row) < targets {
                targets -= 1;
                // The first one has a new source, and so many are left to have none.
                let old = !first && draw() % (targets + 1) < later;
                later -= usize::from(old);
                *at |= 1 << base;
                new.push((row, !old));
                first = false;
            }
        }
        let mut next = 1;
        for (row, at) in edges.iter_mut().enumerate().rev() {
            if let Some((_, new)) = new.pop_if(|&mut (target, _)| target == row) {
                next = u8::from(new);
            }
            *at |= next << (4 + base);
        }
    }
    Edges {
        at: [0; 4],
        edges,
        begin: ends.map(|end| end as u32),
    }
}

fn parts(lines: &Lines) -> Parts {
    let lines = lines.clone();
    Parts {
        lines: lines.lines,
        dense: lines.dense,
        later: lines.later,
        cuts: lines.cuts,
        lens: lines.lens,
    }
}

/// Lines that no graph has, but all that could be right are taken and give the same edges. In
/// others a single thing is wrong, which no other rule notices.
#[test]
fn lines_from_a_file() {
    let mut draw = random(112);
    let mut seen = [0; 5];
    for round in 0..600 {
        let rows = 3 + round % lines::ROWS + lines::ROWS * (round % 3);
        let edges = edges_from(&mut draw, rows, 1);
        let lines = Lines::new(&edges, vec![], vec![]);
        let refused = |what: &str, change: &dyn Fn(&mut Parts)| {
            let mut parts = parts(&lines);
            change(&mut parts);
            let taken = Lines::from_file(parts, rows, |_, _| ()).is_some();
            assert!(!taken, "{what}, {rows} rows");
        };
        let mut row = rows;
        let again = Lines::from_file(parts(&lines), rows, |at, fronts| {
            row -= 1;
            assert_eq!((at, fronts), (row, edges.edges[row] & 15));
        });
        let again = again.unwrap();
        assert_eq!((row, again.rows()), (0, rows));
        assert!((0..4).all(|base| again.one(base) == lines.one(base)));

        refused("a later edge behind the last row", &|parts| {
            parts.later[round % 4].push(rows as u32);
        });
        for (base, later) in lines.later.iter().enumerate() {
            if later.len() > 1 {
                seen[0] += 1;
                refused("later edges out of order", &|parts| {
                    parts.later[base].swap(0, 1)
                });
            }
        }
        // Two more in front of the bits of dense lines, which know where theirs are.
        refused("bits of no line", &|parts| {
            parts.dense.splice(..0, [Bits::default(); 2]);
            for line in &mut parts.lines {
                let mut bytes = line.to_bytes();
                if bytes[62] & 16 != 0 {
                    add_half(&mut bytes, 48, 2);
                }
                *line = Line::from_bytes(&bytes);
            }
        });
        seen[1] += usize::from(!lines.dense.is_empty());

        // One source too many or too few.
        for start in [0, 2] {
            let other = Lines::new(&edges_from(&mut draw, rows, start), vec![], vec![]);
            assert!(Lines::from_file(parts(&other), rows, |_, _| ()).is_none());
            seen[2 + start / 2] += 1;
        }
        // The first edge with a base comes from the row before those of the base.
        let mut early = edges_from(&mut draw, rows, 0);
        let base = (0..4)
            .find(|&base| early.begin[base] < early.begin[base + 1])
            .unwrap();
        let first = early
            .edges
            .iter()
            .position(|at| at >> base & 1 == 1)
            .unwrap();
        early.edges[..=first]
            .iter_mut()
            .for_each(|at| *at &= !(16 << base));
        early.begin[..=base]
            .iter_mut()
            .for_each(|begin| *begin += 1);
        let early = Lines::new(&early, vec![], vec![]);
        assert!(Lines::from_file(parts(&early), rows, |_, _| ()).is_none());
        seen[4] += 1;
    }
    assert!(seen.iter().all(|&seen| seen > 100), "{seen:?}");
}

/// A row without starts can only be left by a single edge, and the end has no starts.
#[test]
fn starts_that_a_walk_needs() {
    let mut counts = [0; 2];
    for index in indexes(true) {
        let rows = index.lines.rows();
        let mut fronts = vec![0; rows];
        let lines = Lines::from_file(parts(&index.lines), rows, |row, edges| fronts[row] = edges);
        assert!(lines.is_some());
        // Store these starts for each row instead.
        let with = |starts: &dyn Fn(usize) -> Vec<u32>| {
            let (mut other, mut lists) = (index.clone(), Vec::new());
            let numbers = (0..rows).map(|row| match starts(row)[..] {
                [] => None,
                [start] => Some(start),
                ref starts => {
                    let number = index.stored.end + lists.len() as u32;
                    lists.push(starts.len() as u32);
                    lists.extend(starts);
                    Some(number)
                }
            });
            other.stored.places = places::Places::store(numbers);
            other.stored.lists = lists;
            let result = GraphFmIndex::read_from(&save(&other, b"")[..]);
            result.map(|(index, _)| places_of_all(&index))
        };
        let stored = |row| match index
            .stored
            .get(row)
            .map(|number| index.stored.starts(number))
        {
            None => vec![],
            Some(Starts::One(start)) => vec![start],
            Some(Starts::Several(starts)) => starts.to_vec(),
        };
        assert_eq!(with(&stored).unwrap(), places_of_all(&index));
        let end = with(&|row| if row == 0 { vec![0] } else { stored(row) });
        assert!(matches!(end, Err(ReadError::Damaged)));
        for none in (1..rows).filter(|&row| !stored(row).is_empty()) {
            let result = with(&|row| if row == none { vec![] } else { stored(row) });
            let single = fronts[none].is_power_of_two();
            assert_eq!(result.is_ok(), single, "row {none}");
            counts[usize::from(single)] += 1;
        }
    }
    assert!(counts.iter().all(|&count| count > 20), "{counts:?}");
}

/// Without places every walk would go on for ever, if it had no limit.
#[test]
fn walks_in_a_circle() {
    let cycle = Plain::new(&[(0, "ACGGT"), (1, "CAT")], &[(0, 1), (1, 0)]);
    let index = GraphFmIndex::build(&cycle.segments(), 8, 100).unwrap();
    let bytes = save(&index, b"");
    let [_, _, _, _, _, _, _, marks, stored, _] = sections(&bytes);
    assert_eq!(stored.1, 4, "place 0 alone");
    let circle = tampered(&bytes, |bytes| {
        // The number that is left has no section.
        bytes.drain(stored.0..stored.0 + 64);
        bytes[marks.0..marks.0 + 64].fill(0);
        add_half(bytes, STORED, u32::MAX);
        let len = bytes.len() as u64;
        set(bytes, 24, len);
    });
    let circle = circle.unwrap();
    let found = circle.find("ACG");
    assert!(!found.is_empty());
    assert_eq!(found.into_iter().count(), 0);
}

#[test]
fn slow_and_failing_files() {
    let [index, _] = indexes(false);
    let bytes = save(&index, b"some metadata");
    let mut output = Slow::new(Vec::new(), usize::MAX);
    index.write_to(&mut output, b"some metadata").unwrap();
    assert!(output.flushed && output.inner == bytes);
    let (loaded, _) = GraphFmIndex::read_from(Slow::new(&bytes[..], usize::MAX)).unwrap();
    assert_eq!(places_of_all(&loaded), places_of_all(&index));
    for left in [0, 1, 127, 128, 500, bytes.len() - 1] {
        let output = Slow::new(Vec::new(), left);
        assert!(index.write_to(output, b"some metadata").is_err());
        let result = GraphFmIndex::read_from(Slow::new(&bytes[..], left));
        assert!(matches!(result, Err(ReadError::Io(_))));
    }
}

#[test]
fn other_kinds_and_versions() {
    let [index, _] = indexes(false);
    let bytes = save(&index, b"");
    let error = FmIndex::read_from(&bytes[..]).unwrap_err();
    assert!(matches!(error, ReadError::OtherKind(3)));
    assert_eq!(
        error.to_string(),
        "the input contains an FM-index of a graph instead"
    );
    let mut builder = FmIndexBuilder::new();
    builder.add(0, "ACGT");
    let mut other = Vec::new();
    builder.finish().unwrap().write_to(&mut other, b"").unwrap();
    let error = GraphFmIndex::read_from(&other[..]).unwrap_err();
    assert!(matches!(error, ReadError::OtherKind(2)));
    let mut newer = bytes.clone();
    newer[16] += 1;
    let error = GraphFmIndex::read_from(&newer[..]).unwrap_err();
    assert!(matches!(error, ReadError::Version(2)));
}
