//! Every walk of every start is spelled by recursion, and each spelling is read by itself by
//! the reference for records. Nothing here shares work between starts or walks.
use super::super::tests::seeds;
use super::{Error, GraphSeedIndex, ReadError};
use crate::dna::{PackedDna, Record};
use crate::file::Checksum;
use crate::kmer::Strand::{self, *};
use crate::kmer::tests::oracle::{opposite, random, record};
use crate::postings::{Hit, MANY, Postings};
use crate::sample::Sample;
use crate::seed_index::{
    self, MinimizerRule::*, SeedIndex, SeedIndexBuilder, SeedMethod, SeedSpec, SyncmerRule::*,
};
use crate::segments::{self, Segments, Skipped};
use crate::spaced::StrandPolicy::{Both, Either};
use std::collections::{BTreeMap, BTreeSet};

/// A graph that owns its bases.
#[derive(Clone, Debug, Default)]
pub(crate) struct Plain {
    pub(crate) texts: BTreeMap<usize, Vec<u8>>,
    pub(crate) links: Vec<(usize, usize)>,
    /// Numbers of segments are even then, and the next one is the reverse complement.
    pub(crate) both: bool,
}

/// For every start that is complete its keys with their strands. A minimizer can also begin at a
/// start that is not.
type Expected = BTreeMap<(usize, usize), BTreeSet<(u64, u8)>>;

/// What a walk spells, with the segment and start of each base.
pub(crate) type Walk = Vec<(u8, (usize, usize))>;

pub(crate) fn spell(walk: &Walk) -> Vec<u8> {
    walk.iter().map(|base| base.0).collect()
}

impl Plain {
    pub(crate) fn new(texts: &[(usize, &str)], links: &[(usize, usize)]) -> Self {
        Self {
            texts: texts.iter().map(|&(id, text)| (id, text.into())).collect(),
            links: links.to_vec(),
            both: false,
        }
    }

    /// The same numbers and links, which are those of strands now.
    pub(crate) fn with_both(self) -> Self {
        Self { both: true, ..self }
    }

    pub(crate) fn segments(&self) -> Segments<'_> {
        let mut graph = if self.both {
            Segments::both_strands()
        } else {
            Segments::new()
        };
        for (&id, text) in &self.texts {
            graph.add(id, text);
        }
        for &(from, to) in &self.links {
            graph.link(from, to);
        }
        graph
    }

    /// All links, also as they are from the other end.
    pub(crate) fn all_links(&self) -> BTreeSet<(usize, usize)> {
        let links = self.links.iter().flat_map(|&(from, to)| {
            let other = self.both.then_some((to ^ 1, from ^ 1));
            [Some((from, to)), other]
        });
        links.flatten().collect()
    }

    fn next(&self, segment: usize) -> BTreeSet<usize> {
        let links = self.all_links().into_iter();
        links
            .filter(|link| link.0 == segment)
            .map(|link| link.1)
            .collect()
    }

    /// Every segment, or every strand.
    pub(crate) fn numbers(&self) -> Vec<usize> {
        let numbers = self
            .texts
            .keys()
            .flat_map(|&n| n..=n + usize::from(self.both));
        numbers.collect()
    }

    pub(crate) fn text(&self, number: usize) -> Vec<u8> {
        if self.both && number % 2 == 1 {
            opposite(&self.texts[&(number - 1)])
        } else {
            self.texts[&number].clone()
        }
    }

    /// The hit of a seed with its first and its last base at these places, and if it can be read
    /// from the other end the hit there.
    fn ends(&self, first: (usize, usize), last: (usize, usize), strand: Strand) -> Vec<Hit> {
        let mut ends = vec![hit(first.0, first.1, strand)];
        if self.both {
            let start = self.texts[&(last.0 & !1)].len() - 1 - last.1;
            ends.push(hit(last.0 ^ 1, start, other(strand)));
            // The first one is kept: on a forward strand if possible.
            ends.sort_by_key(|h| (h.record % 2, h.record, h.start, h.strand as u8));
        }
        ends
    }

    /// Each walk of `need` bases from a start, or all of it if it ends early.
    pub(crate) fn walks(&self, segment: usize, start: usize, need: usize) -> Vec<Walk> {
        let text = self.text(segment).into_iter().enumerate().skip(start);
        let text: Walk = text.map(|(i, base)| (base, (segment, i))).collect();
        let next = self.next(segment);
        if text.len() >= need || next.is_empty() {
            return vec![text[..text.len().min(need)].to_vec()];
        }
        let walks = next
            .iter()
            .flat_map(|&to| self.walks(to, 0, need - text.len()));
        walks.map(|rest| [&text[..], &rest].concat()).collect()
    }

    /// The seeds that the walks of all complete starts select, and the starts that are skipped.
    fn expected(&self, spec: &SeedSpec, max: usize) -> (Expected, BTreeSet<(usize, usize)>) {
        let (mut complete, mut skipped) = (Expected::new(), BTreeSet::new());
        for segment in self.numbers() {
            for start in 0..self.text(segment).len() {
                let walks = self.walks(segment, start, spec.window());
                if walks.len() > max {
                    skipped.insert((segment, start));
                    continue;
                }
                complete.entry((segment, start)).or_default();
                for walk in walks {
                    for (at, key, strand) in seeds(spec, &spell(&walk)) {
                        assert!(at <= spec.window() - spec.span());
                        let last = walk[at + spec.span() - 1].1;
                        let hit = self.ends(walk[at].1, last, strand)[0];
                        let found = complete.entry((hit.record, hit.start)).or_default();
                        found.insert((key, hit.strand as u8));
                    }
                }
            }
        }
        (complete, skipped)
    }
}

fn hit(record: usize, start: usize, strand: Strand) -> Hit {
    Hit {
        record,
        start,
        strand,
    }
}

fn other(strand: Strand) -> Strand {
    match strand {
        Forward => Reverse,
        Reverse => Forward,
        Tie => Tie,
    }
}

fn starts(skipped: &[Skipped]) -> Vec<(usize, usize)> {
    let starts = skipped
        .iter()
        .map(|s| (s.segment, s.starts.clone()))
        .inspect(|s| assert!(!s.1.is_empty()));
    starts
        .flat_map(|(segment, starts)| starts.map(move |start| (segment, start)))
        .collect()
}

/// Compare all hits of every start.
fn check(graph: &Plain, spec: &SeedSpec, max: u32) {
    let (complete, skipped) = graph.expected(spec, max as usize);
    let segments = graph.segments();
    let (index, named) = GraphSeedIndex::build(&segments, spec, max).unwrap();
    let case = || format!("{spec}, {max}: {graph:?}");
    assert!(starts(&named).iter().eq(&skipped), "{}", case());
    assert_eq!(index.skipped(), skipped.len() as u64);
    assert_eq!(segments.skipped(spec.window(), max).unwrap(), named);
    assert_eq!((index.spec(), index.max_walks()), (spec, max));
    let mut keys = BTreeMap::<u64, Vec<Hit>>::new();
    for (&(segment, start), found) in &complete {
        for &(key, strand) in found {
            let strand = [Forward, Reverse, Tie][strand as usize];
            keys.entry(key)
                .or_default()
                .push(hit(segment, start, strand));
        }
    }
    for (&key, hits) in &keys {
        let found: Vec<_> = index.postings().lookup(key).collect();
        assert_eq!(&found, hits, "key {key}, {}", case());
    }
    let count: usize = keys.values().map(Vec::len).sum();
    assert_eq!(index.postings().len(), count, "{}", case());
}

fn specs() -> Vec<SeedSpec> {
    let mut specs = vec![
        SeedSpec::kmers(1).unwrap(),
        SeedSpec::kmers(5).unwrap(),
        SeedSpec::canonical_kmers(3).unwrap(),
        SeedSpec::canonical_kmers(4).unwrap(),
        SeedSpec::spaced("1101").unwrap(),
        SeedSpec::spaced("01*10").unwrap(),
        SeedSpec::canonical_spaced("1101", Both).unwrap(),
        SeedSpec::canonical_spaced("0110", Both).unwrap(),
        SeedSpec::canonical_spaced("1101", Either).unwrap(),
        SeedSpec::canonical_spaced("100", Either).unwrap(),
    ];
    for (k, s, rule) in [(5, 2, Closed), (7, 4, Closed), (6, 2, Open), (7, 3, Open)] {
        specs.push(SeedSpec::syncmers(k, s, rule).unwrap());
        specs.push(SeedSpec::canonical_syncmers(k, s, rule).unwrap());
    }
    for (k, w, rule) in [
        (2, 3, Standard),
        (3, 1, Standard),
        (5, 4, Standard),
        (3, 5, Modulo),
        (7, 2, Modulo),
    ] {
        specs.push(SeedSpec::minimizers(k, w, rule).unwrap());
        specs.push(SeedSpec::canonical_minimizers(k, w, rule).unwrap());
    }
    let half = Sample::one_in(2).unwrap();
    let sampled: Vec<_> = specs.iter().map(|spec| spec.clone().sample(half)).collect();
    specs.extend(sampled);
    specs
}

/// Both walks have the same key at the same start, on different strands.
#[test]
fn both_strands_of_a_key() {
    let graph = Plain::new(&[(0, "A"), (1, "AT"), (2, "TT")], &[(0, 1), (0, 2)]);
    let spec = SeedSpec::canonical_kmers(3).unwrap();
    let (complete, skipped) = graph.expected(&spec, 2);
    let aat = 0b00_00_11;
    assert_eq!(complete[&(0, 0)], [(aat, 0), (aat, 1)].into());
    assert!(skipped.is_empty());
    let (index, _) = GraphSeedIndex::build(&graph.segments(), &spec, 2).unwrap();
    let hits: Vec<_> = index.postings().lookup(aat).collect();
    assert_eq!(hits, [hit(0, 0, Forward), hit(0, 0, Reverse)]);
}

/// Few segments, most of them short, with cycles, loops, dead ends and breaks.
pub(crate) fn small(draw: &mut impl FnMut() -> usize) -> Plain {
    let count = 1 + draw() % 7;
    let texts = (0..count).map(|i| {
        let len = [1, 1, 1, 2, 3, 4, 9][draw() % 7];
        let bases: &[u8] = [&b"ACGTacgtACGTN"[..], b"AT", b"ACGT"][draw() % 3];
        let text = (0..len).map(|_| bases[draw() % bases.len()]).collect();
        (3 * i + draw() % 3, text)
    });
    let texts: BTreeMap<_, _> = texts.collect();
    let numbers: Vec<_> = texts.keys().copied().collect();
    let links = (0..draw() % (2 * count)).map(|_| {
        let mut number = || numbers[draw() % count];
        (number(), number())
    });
    Plain {
        links: links.collect(),
        texts,
        both: false,
    }
}

/// The same with links between any strands.
pub(crate) fn small_with_both(draw: &mut impl FnMut() -> usize) -> Plain {
    let mut graph = small(draw).with_both();
    graph.texts = graph.texts.into_iter().map(|(n, t)| (2 * n, t)).collect();
    for link in &mut graph.links {
        *link = (2 * link.0 + draw() % 2, 2 * link.1 + draw() % 2);
    }
    graph
}

fn canonical(specs: Vec<SeedSpec>) -> impl Iterator<Item = SeedSpec> {
    let canonical = |spec: &SeedSpec| spec.to_string().starts_with("canonical");
    specs.into_iter().filter(canonical)
}

#[test]
fn small_graphs_with_both_strands() {
    let mut draw = random(82);
    let specs: Vec<_> = canonical(specs()).collect();
    assert_eq!(specs.len(), 30);
    for _ in 0..200 {
        let graph = small_with_both(&mut draw);
        for spec in &specs {
            check(&graph, spec, [1, 2, 3, 5, 1000][draw() % 5]);
        }
    }
}

/// These random graphs have what they are meant to have.
#[test]
fn small_graphs_with_both_strands_are_diverse() {
    let mut draw = random(82);
    let names = [
        "hit on a forward strand from a link",
        "hit on a reverse complement",
        "kept at the end of a walk",
        "seed that is its own reverse complement",
        "link to the other strand of itself",
        "link that is the same from both ends",
        "link given from both ends",
        "start that is skipped on one strand only",
        "window that is its own reverse complement",
        "minimizer with another start from there",
    ];
    let mut seen = [0; 10];
    let words = SeedSpec::canonical_kmers(4).unwrap();
    let least = SeedSpec::canonical_minimizers(3, 2, Standard).unwrap();
    for _ in 0..200 {
        let graph = small_with_both(&mut draw);
        let (_, skipped) = graph.expected(&words, 2);
        for &(from, to) in &graph.links {
            seen[4] += usize::from(from ^ 1 == to);
            seen[5] += usize::from((to ^ 1, from ^ 1) == (from, to));
            seen[6] += usize::from(from ^ 1 != to && graph.links.contains(&(to ^ 1, from ^ 1)));
        }
        for number in graph.numbers() {
            let len = graph.text(number).len();
            for start in 0..len {
                for walk in graph.walks(number, start, 4) {
                    let crosses = walk.iter().any(|base| base.1.0 != number);
                    if let Some(&(_, last)) = walk.get(3) {
                        let end = (last.0 ^ 1, graph.text(last.0).len() - 1 - last.1);
                        let skips = [(number, start), end].map(|at| skipped.contains(&at));
                        seen[7] += usize::from(skips[0] != skips[1]);
                    }
                    for (at, _, strand) in seeds(&words, &spell(&walk)) {
                        let ends = graph.ends(walk[at].1, walk[at + 3].1, strand);
                        let even = ends[0].record.is_multiple_of(2);
                        seen[0] += usize::from(crosses && even);
                        seen[1] += usize::from(!even);
                        seen[2] += usize::from((ends[0].record, ends[0].start) != walk[at].1);
                        seen[3] += usize::from(strand == Tie);
                    }
                    let text = spell(&walk).to_ascii_uppercase();
                    if text == opposite(&text) && !text.contains(&b'N') && text.len() == 4 {
                        seen[8] += 1;
                        let starts: Vec<_> = seeds(&least, &text).iter().map(|s| s.0).collect();
                        let mirrored = starts.iter().map(|start| 1 - start);
                        seen[9] += usize::from(!mirrored.eq(starts.iter().copied()));
                    }
                }
            }
        }
    }
    for (name, seen) in names.into_iter().zip(seen) {
        assert!(seen >= 10, "{name}: {seen}");
    }
}

/// Every link can be given from either end or from both, and nothing changes.
#[test]
fn links_from_the_other_end() {
    let mut draw = random(83);
    for spec in canonical(specs()) {
        for _ in 0..5 {
            let graph = small_with_both(&mut draw);
            let want = save(&graph.segments(), &spec, 3, b"");
            let (mut turned, mut both) = (graph.clone(), graph.clone());
            for link in &mut turned.links {
                if !draw().is_multiple_of(3) {
                    *link = (link.1 ^ 1, link.0 ^ 1);
                }
            }
            both.links.extend(&turned.links);
            assert_eq!(save(&turned.segments(), &spec, 3, b""), want);
            assert_eq!(save(&both.segments(), &spec, 3, b""), want);
        }
    }
}

/// If all links happen to be forward, the hits are those of a graph with only such links.
#[test]
fn forward_links_with_both_strands() {
    let mut draw = random(85);
    for spec in canonical(specs()) {
        for _ in 0..12 {
            let graph = small(&mut draw);
            let mut doubled = graph.clone().with_both();
            doubled.texts = graph
                .texts
                .iter()
                .map(|(n, t)| (2 * n, t.clone()))
                .collect();
            for link in &mut doubled.links {
                *link = (2 * link.0, 2 * link.1);
            }
            let [(one, skipped), (two, others)] = [&graph, &doubled]
                .map(|graph| GraphSeedIndex::build(&graph.segments(), &spec, 1 << 16).unwrap());
            assert!(skipped.is_empty() && others.is_empty());
            let mut keys = BTreeSet::new();
            for number in graph.numbers() {
                for start in 0..graph.text(number).len() {
                    for walk in graph.walks(number, start, spec.window()) {
                        keys.extend(seeds(&spec, &spell(&walk)).iter().map(|seed| seed.1));
                    }
                }
            }
            for key in keys {
                let hits = one.postings().lookup(key);
                let hits: Vec<_> = hits.map(|h| hit(2 * h.record, h.start, h.strand)).collect();
                let found: Vec<_> = two.postings().lookup(key).collect();
                if spec.window() == spec.span() {
                    assert_eq!(found, hits, "{spec}: {graph:?}");
                } else {
                    // More from windows that are their own reverse complement.
                    assert!(
                        hits.iter().all(|hit| found.contains(hit)),
                        "{spec}: {graph:?}"
                    );
                }
            }
            if spec.window() == spec.span() {
                assert_eq!(one.postings().len(), two.postings().len());
            }
        }
    }
}

/// Pieces of a record, some of them stored as their reverse complement, have the seeds of the
/// whole record, each once and wherever it is kept.
#[test]
fn a_record_in_turned_pieces() {
    let mut draw = random(86);
    for spec in canonical(specs()).chain(canonical(long_specs())) {
        for longest in [1, 3, 20, 90, 700] {
            let breaks = [0, 2][draw() % 2];
            let text = record(&mut draw, 900, breaks);
            let mut graph = Plain::default().with_both();
            let (mut ends, mut at, mut before) = (Vec::new(), 0, None);
            while at < text.len() {
                let end = text.len().min(at + 1 + draw() % longest);
                let (number, turned) = (2 * ends.len(), draw() % 2);
                let piece = &text[at..end];
                let stored = if turned == 1 {
                    opposite(piece)
                } else {
                    piece.to_vec()
                };
                graph.texts.insert(number, stored);
                // This strand of it reads as the record does.
                if let Some(before) = before.replace(number + turned) {
                    graph.links.push((before, number + turned));
                }
                ends.push((at, end, turned));
                at = end;
            }
            let (pieces, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, 1).unwrap();
            assert!(skipped.is_empty());
            // From both ends, since minimizers can differ.
            let mut want = BTreeMap::<u64, BTreeSet<(usize, u8)>>::new();
            for (start, key, strand) in seeds(&spec, &text) {
                want.entry(key).or_default().insert((start, strand as u8));
            }
            for (start, key, strand) in seeds(&spec, &opposite(&text)) {
                let start = text.len() - spec.span() - start;
                want.entry(key)
                    .or_default()
                    .insert((start, other(strand) as u8));
            }
            for (&key, want) in &want {
                let hits = pieces.postings().lookup(key).map(|h| {
                    let (begin, end, turned) = ends[h.record / 2];
                    if h.record % 2 == turned {
                        (begin + h.start, h.strand as u8)
                    } else {
                        (end - h.start - spec.span(), other(h.strand) as u8)
                    }
                });
                let hits: Vec<_> = hits.collect();
                assert_eq!(hits.len(), want.len(), "{spec}, {longest}");
                assert_eq!(&hits.into_iter().collect::<BTreeSet<_>>(), want, "{spec}");
            }
            let count: usize = want.values().map(BTreeSet::len).sum();
            assert_eq!(pieces.postings().len(), count, "{spec}, {longest}");
        }
    }
}

#[test]
fn small_graphs() {
    let mut draw = random(81);
    let specs = specs();
    for _ in 0..300 {
        let graph = small(&mut draw);
        for spec in &specs {
            check(&graph, spec, [1, 2, 3, 5, 1000][draw() % 5]);
        }
    }
}

/// The random graphs have what they are meant to have.
#[test]
fn small_graphs_are_diverse() {
    let mut draw = random(81);
    let gapped = SeedSpec::canonical_spaced("1101", Both).unwrap();
    let names = [
        "loop",
        "cycle",
        "one base",
        "dead end",
        "equal walks",
        "N at a link",
        "N skipped",
        "both strands",
        "three segments",
        "at the limit",
        "over it",
        "minimizer in a later segment",
        "in an earlier one",
        "at a skipped start",
    ];
    let least = SeedSpec::canonical_minimizers(3, 5, Standard).unwrap();
    let mut seen = [0; 14];
    for _ in 0..300 {
        let graph = small(&mut draw);
        let loops = graph.links.iter().filter(|(from, to)| from == to).count();
        let back = graph.links.iter().filter(|(from, to)| from > to).count();
        seen[0] += loops;
        seen[1] += back;
        let (found, skipped) = graph.expected(&least, 2);
        let skipped = skipped.iter().filter(|start| found.contains_key(start));
        seen[13] += skipped.count();
        let (complete, _) = graph.expected(&gapped, 1000);
        for (&segment, text) in &graph.texts {
            for start in 0..text.len() {
                for walk in graph.walks(segment, start, least.window()) {
                    for (at, _, _) in seeds(&least, &spell(&walk)) {
                        seen[11] += usize::from(walk[at].1.0 > segment);
                        seen[12] += usize::from(walk[at].1.0 < segment);
                    }
                }
            }
            let next = graph.next(segment);
            seen[2] += usize::from(text.len() == 1);
            seen[3] += usize::from(next.is_empty());
            seen[5] += usize::from(!next.is_empty() && text.last() == Some(&b'N'));
            for start in text.len().saturating_sub(3)..text.len() {
                let walks = graph.walks(segment, start, 4);
                let different: BTreeSet<_> = walks.iter().map(spell).collect();
                let found = &complete[&(segment, start)];
                let keys: BTreeSet<_> = found.iter().map(|seed| seed.0).collect();
                seen[4] += walks.len() - different.len();
                seen[6] += usize::from(
                    !found.is_empty()
                        && walks
                            .iter()
                            .any(|walk| walk.get(2).is_some_and(|base| base.0 == b'N')),
                );
                seen[7] += found.len() - keys.len();
                let short = |to: &usize| graph.texts[to].len() == 1 && !graph.next(*to).is_empty();
                seen[8] += usize::from(text.len() == 1 && next.iter().any(short));
                seen[9] += usize::from([2, 3, 5].contains(&walks.len()));
                seen[10] += usize::from([2, 3, 4, 6].contains(&walks.len()));
            }
        }
    }
    for (name, seen) in names.into_iter().zip(seen) {
        assert!(seen >= 10, "{name}: {seen}");
    }
}

/// Seeds of the lengths that are used in practice, and around the widths of the scanners.
fn long_specs() -> Vec<SeedSpec> {
    let wide = ["1", &"0".repeat(70), "1101", &"0".repeat(9)].concat();
    let mut specs = vec![
        SeedSpec::kmers(31).unwrap(),
        SeedSpec::kmers(32).unwrap(),
        SeedSpec::canonical_kmers(32).unwrap(),
        SeedSpec::canonical_kmers(15).unwrap(),
        SeedSpec::syncmers(15, 9, Open).unwrap(),
        SeedSpec::canonical_syncmers(21, 11, Closed).unwrap(),
        SeedSpec::canonical_syncmers(31, 15, Open).unwrap(),
        SeedSpec::canonical_syncmers(8, 7, Closed).unwrap(),
        SeedSpec::spaced("110100110010101111").unwrap(),
        SeedSpec::canonical_spaced("110100110010101111", Both).unwrap(),
        SeedSpec::canonical_spaced("110100110010101111", Either).unwrap(),
        SeedSpec::canonical_spaced(&wide, Either).unwrap(),
        SeedSpec::minimizers(31, 11, Modulo).unwrap(),
        SeedSpec::canonical_minimizers(21, 11, Modulo).unwrap(),
        SeedSpec::canonical_minimizers(21, 11, Standard).unwrap(),
        SeedSpec::canonical_minimizers(32, 3, Standard).unwrap(),
        SeedSpec::canonical_minimizers(9, 60, Modulo).unwrap(),
    ];
    let third = Sample::one_in(3).unwrap();
    specs.push(SeedSpec::canonical_kmers(21).unwrap().sample(third));
    specs
}

/// Segments in a row have the seeds of the whole record, at the same places. Each is there once,
/// while the scan of a record can give a minimizer again.
#[test]
fn a_record_in_pieces() {
    let mut draw = random(4);
    for spec in specs().into_iter().chain(long_specs()) {
        for longest in [1, 3, 20, 90, 700] {
            let breaks = [0, 2][draw() % 2];
            let text = record(&mut draw, 900, breaks);
            let packed = PackedDna::encode(&text);
            let mut graph = Segments::new();
            let (mut begins, mut at) = (Vec::new(), 0);
            while at < text.len() {
                let end = text.len().min(at + 1 + draw() % longest);
                let number = begins.len();
                if draw().is_multiple_of(2) {
                    graph.add(number, &text[at..end]);
                } else {
                    graph.add(number, packed.view().slice(at..end).unwrap());
                }
                if number > 0 {
                    graph.link(number - 1, number);
                }
                begins.push(at);
                at = end;
            }
            let (pieces, skipped) = GraphSeedIndex::build(&graph, &spec, 1).unwrap();
            assert!(skipped.is_empty());
            let mut builder = SeedIndexBuilder::new(spec.clone());
            builder.add(0, &text);
            let whole = builder.finish().unwrap();
            let all = seeds(&spec, &text);
            let unique: BTreeSet<_> = all.iter().map(|seed| (seed.0, seed.1)).collect();
            assert_eq!(pieces.postings().len(), unique.len(), "{spec}");
            for (_, key, _) in all {
                let hits = pieces.postings().lookup(key);
                let hits = hits.map(|h| hit(0, begins[h.record] + h.start, h.strand));
                let mut want: Vec<_> = whole.postings().lookup(key).collect();
                want.sort_by_key(|hit| hit.start);
                want.dedup();
                assert!(hits.eq(want), "{spec}, {longest}");
            }
        }
    }
}

/// A graph in which every segment goes on, sometimes two ways. With it what one long walk
/// spells, and the place of each base.
fn long_walk(
    draw: &mut impl FnMut() -> usize,
    round: usize,
    both: bool,
) -> (Plain, Vec<u8>, Vec<(usize, usize)>) {
    let count = 2 + draw() % 30;
    let texts = (0..count).map(|i| {
        let len = 1 + draw() % [2, 12, 50][round % 3];
        (5 * i, record(draw, len, round % 2))
    });
    let mut graph = Plain {
        texts: texts.collect(),
        links: Vec::new(),
        both: false,
    };
    for i in 0..count {
        graph.links.push((5 * i, 5 * ((i + 1) % count)));
        if draw().is_multiple_of(3) {
            graph.links.push((5 * i, 5 * (draw() % count)));
        }
    }
    if both {
        graph = graph.with_both();
        graph.texts = graph.texts.into_iter().map(|(n, t)| (2 * n, t)).collect();
        // Each strand of a segment goes on to one of the next, and some to any.
        let strands: Vec<_> = (0..count).map(|_| draw() % 2).collect();
        for (from, to) in &mut graph.links {
            let strand = |n: usize| 2 * n + strands[n / 5];
            let any = draw().is_multiple_of(4) && *to != (*from + 5) % (5 * count);
            (*from, *to) = (strand(*from), strand(*to) ^ usize::from(any));
        }
        for (i, strand) in strands.iter().enumerate() {
            let end = 10 * i + 1 - strand;
            if graph.next(end).is_empty() {
                graph.links.push((end, end ^ 1));
            }
        }
    }
    let (mut read, mut places, mut segment) = (Vec::new(), Vec::new(), 0);
    while read.len() < 2 * MANY + 50 {
        let text = graph.text(segment);
        read.extend(&text);
        places.extend((0..text.len()).map(|start| (segment, start)));
        let next: Vec<_> = graph.next(segment).into_iter().collect();
        segment = next[draw() % next.len()];
    }
    (graph, read, places)
}

/// A read of a walk finds the place of each of its seeds, and so does its other strand with
/// canonical seeds. With both strands it is enough that a window is complete from one end.
#[test]
fn reads_of_walks() {
    let mut draw = random(77);
    let (mut found, mut missing, mut elsewhere, mut rescued) = (0, 0, 0, 0);
    for spec in specs().into_iter().chain(long_specs()) {
        // How much earlier than a seed the window can begin that selects it.
        let before = spec.window() - spec.span();
        let canonical = spec.to_string().starts_with("canonical");
        for round in 0..if canonical { 24 } else { 12 } {
            let (graph, read, places) = long_walk(&mut draw, round, round >= 12);
            let segments = graph.segments();
            let (index, skipped) = GraphSeedIndex::build(&segments, &spec, 40).unwrap();
            let skipped: BTreeSet<_> = starts(&skipped).into_iter().collect();
            let mut query = index.query();
            let mut follow = |read: &[u8], turned: bool| {
                let expected = seeds(&spec, read);
                let mut calls = 0;
                query.lookup(read, |start, key, strand, mut hits| {
                    assert_eq!((start, key, strand), expected[calls]);
                    calls += 1;
                    let (at, strand) = if turned {
                        (read.len() - start - spec.span(), other(strand))
                    } else {
                        (start, strand)
                    };
                    let windows = at.saturating_sub(before)..=at.min(read.len() - spec.window());
                    let complete = |i: usize| !skipped.contains(&places[i]);
                    let from_other_end = |i: usize| {
                        let last = places[i + spec.window() - 1];
                        let start = graph.texts[&(last.0 & !1)].len() - 1 - last.1;
                        !skipped.contains(&(last.0 ^ 1, start))
                    };
                    let all = windows.clone().all(complete);
                    let either =
                        graph.both && windows.clone().all(|i| complete(i) || from_other_end(i));
                    // A window that is its own reverse complement can select another start from
                    // the other strand, with the same key.
                    let wide = turned || !all;
                    let near = if wide { before } else { 0 };
                    let near = at.saturating_sub(near)..=(at + near).min(places.len() - 1);
                    let near = *near.start()..=(*near.end()).min(places.len() - spec.span());
                    let kept = near.map(|i| {
                        let last = places[i + spec.span() - 1];
                        let end = graph.ends(places[i], last, strand)[0];
                        elsewhere += usize::from(places[i] != (end.record, end.start));
                        end
                    });
                    let kept: Vec<_> = kept.collect();
                    let hit = hits.any(|hit| {
                        let same = |end: &Hit| (end.record, end.start) == (hit.record, hit.start);
                        kept.contains(&hit) || before > 0 && wide && kept.iter().any(same)
                    });
                    if all || either {
                        assert!(hit, "{spec}, {turned}");
                        rescued += usize::from(!all);
                    } else if before == 0 && !graph.both {
                        assert!(!hit, "{spec}, {turned}");
                    }
                    found += usize::from(hit);
                    missing += usize::from(!hit);
                });
                assert_eq!(calls, expected.len());
            };
            follow(&read, false);
            if canonical {
                follow(&opposite(&read), true);
            }
        }
    }
    assert!(found > 10_000 && missing > 100, "{found}, {missing}");
    assert!(elsewhere > 1000 && rescued > 100, "{elsewhere}, {rescued}");
}

/// An exact match on a walk has a hit if it is long enough, unless one of its starts was
/// skipped: `2k - s - 1` bases with closed syncmers and `k + w - 1` with minimizers. One base
/// less is not enough.
#[test]
fn long_matches_have_hits() {
    let is_base = |base: &u8| b"ACGTacgt".contains(base);
    let mut cases = Vec::new();
    for canonical in [false, true] {
        let new = [SeedSpec::syncmers, SeedSpec::canonical_syncmers][usize::from(canonical)];
        for (k, s) in [(3, 1), (6, 2), (9, 5), (21, 11), (32, 20)] {
            cases.push((new(k, s, Closed).unwrap(), 2 * k - s - 1, canonical));
        }
        let new = [SeedSpec::minimizers, SeedSpec::canonical_minimizers][usize::from(canonical)];
        for (k, w, rule) in [
            (2, 3, Standard),
            (4, 7, Standard),
            (21, 11, Standard),
            (7, 2, Modulo),
            (21, 11, Modulo),
        ] {
            cases.push((new(k, w, rule).unwrap(), k + w - 1, canonical));
        }
    }
    let mut draw = random(78);
    let (mut long, mut short, mut missing) = ([0; 2], [0; 2], [0; 2]);
    for (spec, enough, canonical) in cases {
        let wide = usize::from(spec.window() > spec.span());
        for round in 0..if canonical { 24 } else { 12 } {
            let (graph, walk, places) = long_walk(&mut draw, round, round >= 12);
            let max = [2, 40][round / 6 % 2];
            let (index, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, max).unwrap();
            let skipped: BTreeSet<_> = starts(&skipped).into_iter().collect();
            let mut query = index.query();
            let mut has_hit = |start: usize, len: usize, turned: bool| {
                let mut read = walk[start..start + len].to_vec();
                if turned {
                    read = opposite(&read);
                }
                let last = len - spec.span();
                let mut hit = false;
                query.lookup(&read, |at, _, _, mut hits| {
                    let at = if turned { last - at } else { at };
                    // A minimizer of the other strand can be elsewhere in the match.
                    let at = if turned && wide == 1 {
                        0..=last
                    } else {
                        at..=at
                    };
                    let ends = at.map(|i| {
                        let last = places[start + i + spec.span() - 1];
                        let end = graph.ends(places[start + i], last, Tie)[0];
                        (end.record, end.start)
                    });
                    let ends: Vec<_> = ends.collect();
                    hit |= hits.any(|h| ends.contains(&(h.record, h.start)));
                });
                hit
            };
            for len in [enough, enough - 1] {
                for start in 0..=walk.len() - len {
                    if !walk[start..start + len].iter().all(is_base) {
                        continue;
                    }
                    let last = (start + len).saturating_sub(spec.window());
                    let complete = (start..=last).all(|start| !skipped.contains(&places[start]));
                    for turned in [false, true] {
                        if turned && !canonical {
                            continue;
                        }
                        let hit = has_hit(start, len, turned);
                        if len < enough {
                            short[wide] += usize::from(complete && !hit);
                        } else if complete {
                            assert!(hit, "{spec}, {max}, {start}, {turned}: {graph:?}");
                            long[wide] += 1;
                        } else {
                            missing[wide] += usize::from(!hit);
                        }
                    }
                }
            }
        }
    }
    assert!(
        long.iter().all(|&n| n > 10_000) && short.iter().chain(&missing).all(|&n| n > 100),
        "{long:?}, {short:?}, {missing:?}"
    );
}

/// The first two starts of segment 0 have 2 walks of six bases, the others 10.
#[test]
fn exactly_at_the_limit() {
    let mut graph = Plain::new(
        &[(0, "ACGT"), (1, "GG"), (2, "TC"), (9, "A")],
        &[(0, 1), (0, 2), (2, 9), (1, 9)],
    );
    for i in 0..5 {
        graph.texts.insert(10 + i, b"C".repeat(1 + i));
        graph.links.push((9, 10 + i));
    }
    for (max, first) in [(1, 0), (2, 2), (9, 2), (10, 4)] {
        let mut skipped = graph.segments().skipped(6, max).unwrap();
        skipped.retain(|s| s.segment == 0);
        let want = (first < 4).then_some(Skipped {
            segment: 0,
            starts: first..4,
        });
        assert_eq!(skipped, Vec::from_iter(want));
    }
    for spec in specs() {
        for max in 1..12 {
            check(&graph, &spec, max);
        }
    }
}

/// Links between all segments give four times as many walks for every base. That takes
/// little time, since starts over the limit are given up early.
#[test]
fn too_many_walks_end_early() {
    let texts = ["A", "C", "G", "T"].into_iter().enumerate();
    let graph = Plain {
        texts: texts.map(|(i, text)| (i, text.into())).collect(),
        links: (0..16).map(|i| (i / 4, i % 4)).collect(),
        both: false,
    };
    for (k, max, over) in [(4, 64, false), (4, 63, true), (32, 1 << 12, true)] {
        let spec = SeedSpec::kmers(k).unwrap();
        let (index, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, max).unwrap();
        assert_eq!(index.skipped(), if over { 4 } else { 0 });
        let all = (0..4).map(|segment| (segment, 0));
        assert!(starts(&skipped).into_iter().eq(all.filter(|_| over)));
        assert_eq!(index.postings().len(), if over { 0 } else { 256 });
    }
}

/// A walk of thousands of steps, which would not fit the call stack.
#[test]
fn wide_masks() {
    let mask = ["1", &"0".repeat(20_000), "1"].concat();
    for spec in [
        SeedSpec::spaced(&mask).unwrap(),
        SeedSpec::canonical_spaced(&mask, Both).unwrap(),
    ] {
        let graph = Plain::new(&[(3, "a")], &[(3, 3)]);
        let (index, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, 1).unwrap();
        assert!(skipped.is_empty());
        assert_eq!(index.postings().lookup(0).next(), Some(hit(3, 0, Forward)));
        assert_eq!(index.postings().len(), 1);
        // All walks end before they have as many bases.
        let graph = Plain::new(&[(0, "ACG"), (1, "T"), (2, "GG")], &[(0, 1), (0, 2)]);
        let (index, skipped) = GraphSeedIndex::build(&graph.segments(), &spec, 2).unwrap();
        assert!(index.postings().is_empty() && skipped.is_empty());
        let skipped = graph.segments().skipped(spec.span(), 1).unwrap();
        assert_eq!(starts(&skipped), [(0, 0), (0, 1), (0, 2)]);
    }
}

/// Neither the order of the links nor how the bases are stored makes a difference.
#[test]
fn same_graph_same_bytes() {
    let mut draw = random(5);
    let bytes = |graph: &Segments, spec: &SeedSpec| {
        let (index, skipped) = GraphSeedIndex::build(graph, spec, 3).unwrap();
        let mut bytes = Vec::new();
        index.write_to(&mut bytes, b"").unwrap();
        (bytes, skipped)
    };
    for spec in specs() {
        let mut graph = small(&mut draw);
        for text in graph.texts.values_mut() {
            text.retain(|base| *base != b'N');
            text.push(b'c');
        }
        let want = bytes(&graph.segments(), &spec);
        let packed: Vec<_> = graph.texts.values().map(|t| PackedDna::encode(t)).collect();
        for kind in 0..3 {
            let mut other = Segments::new();
            let (mut links, mut left) = (Vec::new(), graph.links.clone());
            while !left.is_empty() {
                let link = left.swap_remove(draw() % left.len());
                links.extend(vec![link; 1 + draw() % 3]);
            }
            // Links can come before their segments.
            links.iter().for_each(|&(from, to)| other.link(from, to));
            for ((&id, text), packed) in graph.texts.iter().zip(&packed) {
                match kind {
                    0 => other.add(id, text),
                    1 => other.add(id, Record::Trusted(text)),
                    _ => other.add(id, packed),
                }
            }
            assert_eq!(bytes(&other, &spec), want);
        }
    }
}

#[test]
fn errors() {
    let spec = SeedSpec::canonical_kmers(3).unwrap();
    let build = |graph: &Plain, max| {
        let segments = graph.segments();
        let error = GraphSeedIndex::build(&segments, &spec, max).unwrap_err();
        let Error::Segments(inner) = error else {
            panic!("{error}");
        };
        assert_eq!(segments.skipped(3, max).unwrap_err(), inner);
        inner
    };
    let sound = Plain::new(&[(2, "ACGT"), (7, "A")], &[(2, 7)]);
    assert_eq!(build(&sound, 0), segments::Error::NoWalks);
    for (from, to) in [(2, 3), (3, 2), (0, 1), (7, 8)] {
        let mut graph = sound.clone();
        graph.links.push((from, to));
        let error = build(&graph, 1);
        assert_eq!(error, segments::Error::UnknownSegment { from, to });
    }
    let mut graph = sound.clone();
    graph.texts.insert(5, Vec::new());
    let error = build(&graph, 1);
    assert_eq!(error, segments::Error::EmptySegment { segment: 5 });
    let (index, skipped) = GraphSeedIndex::build(&Segments::new(), &spec, 1).unwrap();
    assert!(index.postings().is_empty() && skipped.is_empty());
}

#[test]
fn errors_with_both_strands() {
    let sound = Plain::new(&[(2, "ACGT"), (8, "A")], &[(2, 9), (3, 3)]).with_both();
    for spec in specs().into_iter().chain(long_specs()) {
        let result = GraphSeedIndex::build(&sound.segments(), &spec, 1);
        let canonical = spec.to_string().starts_with("canonical");
        assert_eq!(result.err(), (!canonical).then_some(Error::OneStrand));
    }
    let spec = SeedSpec::canonical_kmers(3).unwrap();
    for (from, to) in [(2, 4), (5, 2), (0, 1), (9, 10)] {
        let mut graph = sound.clone();
        graph.links.push((from, to));
        let error = GraphSeedIndex::build(&graph.segments(), &spec, 1).unwrap_err();
        let unknown = segments::Error::UnknownSegment { from, to };
        assert_eq!(error, Error::Segments(unknown));
    }
}

#[test]
#[should_panic(expected = "a segment with an odd number")]
fn numbers_are_even_with_both_strands() {
    let mut graph = Segments::both_strands();
    graph.add(4, b"A");
    graph.add(7, b"C");
}

/// A key that is its own reverse complement does not say which way a read goes.
#[test]
fn a_tie_leaves_the_direction_open() {
    let graph = Plain::new(&[(0, "GACGTT")], &[]).with_both();
    let spec = SeedSpec::canonical_kmers(4).unwrap();
    let (index, _) = GraphSeedIndex::build(&graph.segments(), &spec, 1).unwrap();
    for read in ["GACGTT", "AACGTC"] {
        let mut hits = Vec::new();
        index.query().lookup(read, |start, _, strand, found| {
            hits.extend(found.map(|hit| (start, strand, hit)));
        });
        assert_eq!(hits.len(), 3);
        assert_eq!(hits[1], (1, Tie, hit(0, 1, Tie)), "{read}");
        let same = read == "GACGTT";
        assert!(
            [0, 2]
                .into_iter()
                .all(|i| (hits[i].1 == hits[i].2.strand) == same)
        );
    }
}

/// The number behind the largest even one exists as well.
#[test]
fn the_largest_number() {
    let last = usize::MAX - 1;
    let graph = Plain::new(&[(0, "ACG"), (last, "GGT")], &[(0, last + 1)]).with_both();
    for spec in canonical(specs()) {
        check(&graph, &spec, 9);
    }
}

#[test]
#[should_panic(expected = "the segments are not in order")]
fn numbers_increase() {
    let mut graph = Segments::new();
    graph.add(4, b"A");
    graph.add(4, b"C");
}

fn save(graph: &Segments, spec: &SeedSpec, max: u32, metadata: &[u8]) -> Vec<u8> {
    let (index, _) = GraphSeedIndex::build(graph, spec, max).unwrap();
    let mut bytes = Vec::new();
    index.write_to(&mut bytes, metadata).unwrap();
    bytes
}

/// The digest, from all bytes at once.
fn digest(graph: &Plain) -> u64 {
    let links = graph.all_links();
    let mut bytes = Vec::new();
    let number = |bytes: &mut Vec<u8>, n: usize| bytes.extend((n as u64).to_le_bytes());
    number(&mut bytes, graph.texts.len());
    number(&mut bytes, links.len());
    for (&segment, text) in &graph.texts {
        number(&mut bytes, segment);
        number(&mut bytes, text.len());
        bytes.extend(opposite(&opposite(text)));
    }
    for (from, to) in links {
        number(&mut bytes, from);
        number(&mut bytes, to);
    }
    bytes.resize(bytes.len().next_multiple_of(64), 0);
    let mut sum = Checksum::new();
    sum.add(&bytes);
    sum.get()
}

#[test]
fn saved_and_loaded() {
    let mut draw = random(31);
    let all = || specs().into_iter().chain(long_specs());
    let both = canonical(all().collect()).map(|spec| (spec, true));
    for (spec, both) in all().map(|spec| (spec, false)).chain(both) {
        let mut graph = if both {
            small_with_both(&mut draw)
        } else {
            small(&mut draw)
        };
        // Longer than what the digest takes at once.
        let len = [3, 4095, 4096, 9000][draw() % 4];
        graph.texts.insert(98, record(&mut draw, len, 3));
        graph.links.push((98, *graph.texts.keys().next().unwrap()));
        let max = 1 + draw() as u32 % 4;
        let segments = graph.segments();
        let (built, skipped) = GraphSeedIndex::build(&segments, &spec, max).unwrap();
        assert_eq!(segments.digest().unwrap(), digest(&graph));
        let packed = PackedDna::encode(&graph.texts[&98]);
        let mut other = Segments::new();
        other.add(98, &packed);
        let alone = Plain {
            texts: [(98, graph.texts[&98].clone())].into(),
            links: Vec::new(),
            both: false,
        };
        assert_eq!(other.digest().unwrap(), digest(&alone));
        let bytes = save(&segments, &spec, max, b"\0mine");
        // One index follows the other.
        let mut stream = [&bytes[..], &bytes].concat();
        let end = stream.len();
        stream.extend(b"rest");
        let mut input = &stream[..];
        for checked in [false, true] {
            let (loaded, metadata) = if checked {
                GraphSeedIndex::read_from_checked(&mut input, &spec, &segments).unwrap()
            } else {
                GraphSeedIndex::read_from(&mut input).unwrap()
            };
            assert_eq!(metadata, b"\0mine");
            assert_eq!((loaded.spec(), loaded.max_walks()), (&spec, max));
            assert_eq!(loaded.skipped(), starts(&skipped).len() as u64);
            let mut again = Vec::new();
            loaded.write_to(&mut again, &metadata).unwrap();
            assert_eq!(again, bytes);
            let mut old = Vec::new();
            let read = record(&mut draw, 500, 1);
            let mut query = built.query();
            query.lookup(&read, |start, key, _, hits| old.push((start, key, hits)));
            let mut i = 0;
            loaded.query().lookup(&read, |start, key, _, hits| {
                assert_eq!((start, key), (old[i].0, old[i].1));
                assert!(hits.eq(old[i].2.clone()));
                i += 1;
            });
            assert_eq!(i, old.len());
        }
        assert_eq!(input, &stream[end..]);
        assert!(matches!(
            SeedIndex::read_from(&bytes[..]),
            Err(seed_index::ReadError::MissingSpec)
        ));
    }
}

/// The prefix, written by hand. The last three starts of segment 1 have two walks each.
#[test]
fn fixed_prefix() {
    let graph = Plain::new(
        &[(1, "acgtN"), (4, "GG"), (300, "T")],
        &[(4, 300), (1, 4), (300, 300), (1, 300), (1, 4)],
    );
    let spec = SeedSpec::canonical_spaced("1011", Either).unwrap();
    let bytes = save(&graph.segments(), &spec, 1, b"mine");
    let (_, metadata) = Postings::read_from(&bytes[..]).unwrap();
    let mut want = b"bitwalk\0\x01\0\0\0\x01\0\0\0\x01\0\0\0\0\0\0\0\x03\0\0\0\0\0\0\0".to_vec();
    // From a program that only follows the description. A change needs a new version.
    let pinned = 0x348d_6da5_9e95_374c;
    assert_eq!(digest(&graph), pinned);
    want.extend(pinned.to_le_bytes());
    want.extend(b"bitseed\0\x01\0\0\0\x06\x02\x03\0\x04\0\0\0\0\0\0\0\0\0\0\0\0\0\0\x001011mine");
    assert_eq!(metadata, want);
}

/// The same with links between strands. One of them is the same from both ends.
#[test]
fn fixed_prefix_with_both_strands() {
    let graph = Plain::new(
        &[(2, "acgtN"), (4, "GG"), (300, "T")],
        &[(4, 301), (2, 5), (300, 300), (3, 2), (4, 3)],
    );
    let graph = graph.with_both();
    let spec = SeedSpec::canonical_kmers(4).unwrap();
    let bytes = save(&graph.segments(), &spec, 7, b"mine");
    let (_, metadata) = Postings::read_from(&bytes[..]).unwrap();
    let mut want = b"bitwalk\0\x01\0\0\0\x02\0\0\0\x07\0\0\0\0\0\0\0\0\0\0\0\0\0\0\0".to_vec();
    let pinned = 0xfe0c_5566_8935_9745;
    assert_eq!(digest(&graph), pinned);
    want.extend(pinned.to_le_bytes());
    assert_eq!(metadata[..40], want);
    assert_eq!(metadata[40..48], *b"bitseed\0");
}

/// A graph with both strands is another one than that with the same numbers, bases and links.
#[test]
fn both_strands_or_not() {
    // All links are the same from both ends, so the checksum is the same.
    let graph = Plain::new(&[(0, "ACGT"), (2, "GG")], &[]);
    let spec = SeedSpec::canonical_kmers(3).unwrap();
    let graphs = [graph.clone(), graph.with_both()];
    assert_eq!(digest(&graphs[0]), digest(&graphs[1]));
    for (i, graph) in graphs.iter().enumerate() {
        let bytes = save(&graph.segments(), &spec, 1, b"");
        for (j, other) in graphs.iter().enumerate() {
            let result = GraphSeedIndex::read_from_checked(&bytes[..], &spec, &other.segments());
            match result {
                Ok(_) => assert_eq!(i, j),
                Err(error) => assert!(i != j && matches!(error, ReadError::OtherGraph)),
            }
        }
    }
    // Seeds of one strand cannot be in an index of both.
    let bytes = save(&graphs[0].segments(), &SeedSpec::kmers(3).unwrap(), 1, b"");
    let (postings, mut metadata) = Postings::read_from(&bytes[..]).unwrap();
    metadata[12] = 2;
    let mut bytes = Vec::new();
    postings.write_to(&mut bytes, &metadata).unwrap();
    let result = GraphSeedIndex::read_from(&bytes[..]);
    assert!(matches!(result, Err(ReadError::InvalidGraph)));
}

/// Every change of the graph is noticed before the tables are read, and no other way to write
/// it down is.
#[test]
fn another_graph() {
    let graph = Plain::new(
        &[(0, "ACGTTGCA"), (1, "GGA"), (5, "GNATTACA"), (6, "T")],
        &[(0, 1), (1, 5), (0, 5), (5, 0)],
    );
    let spec = SeedSpec::canonical_syncmers(5, 2, Closed).unwrap();
    let bytes = save(&graph.segments(), &spec, 9, b"");
    let read = |graph: &Plain, spec: &SeedSpec| {
        let mut input = &bytes[..];
        let result = GraphSeedIndex::read_from_checked(&mut input, spec, &graph.segments());
        (result.map(|_| ()), input.is_empty())
    };
    let mut same = graph.clone();
    same.links.reverse();
    same.links.push((1, 5));
    for text in same.texts.values_mut() {
        text.make_ascii_lowercase();
    }
    same.texts.get_mut(&5).unwrap()[1] = b'-';
    assert!(matches!(read(&same, &spec), (Ok(()), true)));

    let mut others = Vec::new();
    for (&segment, text) in &graph.texts {
        for i in 0..text.len() {
            for base in *b"ACGTN" {
                let mut other = graph.clone();
                other.texts.get_mut(&segment).unwrap()[i] = base;
                others.push(other);
            }
        }
        let mut longer = graph.clone();
        longer.texts.get_mut(&segment).unwrap().push(b'A');
        others.push(longer);
    }
    for i in 0..graph.links.len() {
        let mut fewer = graph.clone();
        let (from, to) = fewer.links.remove(i);
        others.push(fewer.clone());
        fewer.links.push((to, from));
        others.push(fewer);
    }
    for link in [(0, 6), (6, 6), (6, 0)] {
        let mut more = graph.clone();
        more.links.push(link);
        others.push(more);
    }
    // Another number, one segment less, and a base that moves from one to the next.
    let mut number = graph.clone();
    let text = number.texts.remove(&6).unwrap();
    others.push(number.clone());
    number.texts.insert(7, text);
    others.push(number);
    let mut moved = graph.clone();
    let base = moved.texts.get_mut(&0).unwrap().pop().unwrap();
    moved.texts.get_mut(&1).unwrap().insert(0, base);
    others.push(moved);
    others.retain(|other| (&other.texts, &other.links) != (&graph.texts, &graph.links));
    assert!(others.len() > 90);
    for other in &others {
        assert!(matches!(
            read(other, &spec),
            (Err(ReadError::OtherGraph), false)
        ));
    }

    // The settings are compared first, and the graph has to be sound.
    let wrong = spec.clone().sample(Sample::one_in(2).unwrap());
    for graph in [&graph, &others[0]] {
        let (result, done) = read(graph, &wrong);
        let Err(ReadError::Seeds(seed_index::ReadError::Mismatch { expected, found })) = result
        else {
            panic!("{result:?}");
        };
        assert_eq!(
            (expected, found, done),
            (wrong.clone(), spec.clone(), false)
        );
    }
    let mut unsound = graph.clone();
    unsound.links.push((0, 2));
    let (error, _) = read(&unsound, &spec);
    let unknown = segments::Error::UnknownSegment { from: 0, to: 2 };
    assert!(matches!(error, Err(ReadError::Segments(e)) if e == unknown));
}

#[test]
fn invalid_files() {
    let graph = Plain::new(&[(0, "ACGTT"), (1, "GGA")], &[(0, 1)]);
    let spec = SeedSpec::canonical_kmers(4).unwrap();
    let bytes = save(&graph.segments(), &spec, 2, b"mine");
    let (postings, metadata) = Postings::read_from(&bytes[..]).unwrap();
    // With sound checksums, so that the description itself is checked.
    let read = |metadata: &[u8]| {
        let mut bytes = Vec::new();
        postings.write_to(&mut bytes, metadata).unwrap();
        GraphSeedIndex::read_from(&bytes[..]).map(|(index, _)| index)
    };
    assert_eq!(read(&metadata).unwrap().max_walks(), 2);
    // Neither postings nor a seed index come from a graph.
    for other in [b"", &metadata[1..], &metadata[40..], b"bitwalk!"] {
        assert!(matches!(read(other), Err(ReadError::MissingGraph)));
    }
    for len in 8..40 {
        let result = read(&metadata[..len]);
        assert!(matches!(result, Err(ReadError::InvalidGraph)), "{len}");
    }
    let changed = |at: usize, new: &[u8]| {
        let mut bytes = metadata.clone();
        bytes[at..at + new.len()].copy_from_slice(new);
        read(&bytes)
    };
    for version in [0, 2, 1 << 24] {
        let result = changed(8, &u32::to_le_bytes(version));
        assert!(matches!(result, Err(ReadError::Version(v)) if v == version));
    }
    for links in [0, 3, 1 << 16, u32::MAX] {
        let result = changed(12, &links.to_le_bytes());
        assert!(matches!(result, Err(ReadError::InvalidGraph)));
    }
    for max in [0, 1 << 32, u64::MAX] {
        let result = changed(16, &max.to_le_bytes());
        assert!(matches!(result, Err(ReadError::InvalidGraph)));
    }
    let most = changed(16, &u64::from(u32::MAX).to_le_bytes()).unwrap();
    assert_eq!(most.max_walks(), u32::MAX);
    let many = changed(24, &u64::MAX.to_le_bytes()).unwrap();
    assert_eq!(many.skipped(), u64::MAX);
    // The settings of the seeds are missing or damaged, or others with as many bases in a key.
    use seed_index::ReadError::{InvalidSpec, MissingSpec};
    let result = read(&metadata[..40]);
    assert!(matches!(result, Err(ReadError::Seeds(MissingSpec))));
    let result = changed(40 + 12, &[9]);
    assert!(matches!(result, Err(ReadError::Seeds(InvalidSpec))));
    let other = changed(40 + 12, &[2, 1, 4, 0, 3]).unwrap();
    assert!(matches!(
        other.spec().method(),
        SeedMethod::Minimizers { .. }
    ));

    for at in 0..bytes.len() {
        let mut damaged = bytes.clone();
        damaged[at] ^= 1 << (at % 8);
        assert!(GraphSeedIndex::read_from(&damaged[..]).is_err(), "{at}");
    }
    for len in 0..bytes.len() {
        assert!(GraphSeedIndex::read_from(&bytes[..len]).is_err(), "{len}");
    }
}
