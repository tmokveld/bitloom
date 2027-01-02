//! Find where patterns of any length begin in a sequence graph.
//!
//! A [`GraphFmIndex`] is for a graph in [`Segments`]. It finds every place where a walk
//! begins that spells the pattern, **also if the walk crosses links**.
//!
//! ```
//! use bitloom::fm::graph::{GraphFmIndex, Place};
//! use bitloom::segments::Segments;
//!
//! // A base that differs: C or T.
//! let mut graph = Segments::new();
//! for (number, text) in ["ACGTTGCA", "C", "T", "GGATCCA"].into_iter().enumerate() {
//!     graph.add(number, text);
//! }
//! for (from, to) in [(0, 1), (0, 2), (1, 3), (2, 3)] {
//!     graph.link(from, to);
//! }
//! let bases = 17;
//! let limit = (4 * bases).max(5_000_000);
//! let index = GraphFmIndex::build(&graph, 256, limit)?;
//!
//! for pattern in ["GCACGGA", "gcatgga"] {
//!     let found = index.find(pattern);
//!     assert!(found.exact());
//!     assert!(found.into_iter().eq([Place { segment: 0, start: 5 }]));
//! }
//! assert!(index.find("GCAAGGA").is_empty());
//! # Ok::<(), bitloom::fm::graph::Error>(())
//! ```
//!
//! A place tells where the pattern begins, not which way it goes on. Settle that with an
//! alignment. For seeds of one length, a
//! [`GraphSeedIndex`](crate::seed_index::graph::GraphSeedIndex) is faster, and for records
//! without links an [`FmIndex`](super::FmIndex) is smaller.
//!
//! # What an answer promises
//!
//! **No place is ever left out**, however long the pattern is. [`exact`](Found::exact) says
//! whether the pattern surely begins at all places. If it is `false`, it can be missing at
//! some of them. That happens in two cases:
//!
//! - The pattern has more than [`order`](GraphFmIndex::order) bases.
//! - A part of the graph has so many walks that the index does not tell all of them apart,
//!   and a part of the pattern is as in there.
//!
//! [`with_graph`](GraphFmIndex::with_graph) checks such places in the graph, and then every
//! answer is exact.
//!
//! ```
//! use bitloom::fm::graph::{GraphFmIndex, Place};
//! use bitloom::segments::Segments;
//!
//! let mut graph = Segments::new();
//! graph.add(0, "AGCT");
//! graph.add(1, "TGCA");
//! let index = GraphFmIndex::build(&graph, 2, 100)?;
//!
//! // Too long for this index, which cannot tell the two G apart.
//! let found = index.find("AGCA");
//! assert!(!found.exact());
//! assert!(found.into_iter().eq([Place { segment: 0, start: 0 }]));
//! assert_eq!(index.with_graph(&graph)?.find("AGCA"), []);
//! # Ok::<(), bitloom::fm::graph::Error>(())
//! ```
//!
//! A [worked example with proofs][proof] shows why.
//!
//! # Order and limit
//!
//! Begin with an order of 256 and a limit of four times the number of bases in all strands, or
//! of five million if that is more.
//!
//! - **The order** is rounded up to a power of two. A higher one costs little, since most
//!   places can be told apart by a few bases. Building for 256 takes up to one and a half
//!   times as long as for 64. The index has about the same size, and can even be smaller,
//!   since it tells more repeats apart.
//! - **The limit** is how many walks the builder keeps at one time, over the whole graph. It
//!   bounds the memory for building, at about 70 bytes for each. What does not fit is cut:
//!   these walks are followed less far than the order. Nothing is cut for bases that differ
//!   here and there, and in a chromosome not even for 40 in a row with two choices each.
//! - **Cuts** depend on the graph, the order and the limit alone.
//!   [`cuts`](GraphFmIndex::cuts) counts them. They concern patterns from anywhere in the
//!   graph. With 17,000 of them for 64 million bases, 1.5% of the answers for 250 bases were
//!   not exact. A region with every choice at each of many bases in a row spells all short
//!   words, so they are cut everywhere. Then no answer is exact. Leave such a region out, or
//!   put an N there.
//!
//! # Patterns, breaks and strands
//!
//! Segments and patterns can be ASCII or packed, and case makes no difference. Every byte
//! other than A, C, G and T is a break. No walk goes over one, and a pattern with a break is
//! found nowhere. Neither is an empty one.
//!
//! In a graph from [`Segments::both_strands`], one search finds a pattern on both strands. A
//! place names the strand by its number, and the start is counted along that strand. In one
//! from [`Segments::new`], search the reverse complement of the pattern too.
//!
//! # Many patterns
//!
//! [`find_all`](GraphFmIndex::find_all) and [`locate_all`](GraphFmIndex::locate_all) are
//! several times as fast as single calls if the index does not fit the caches.
//!
//! ```
//! # use bitloom::{fm::graph::{GraphFmIndex, Place}, segments::Segments};
//! # let mut graph = Segments::new();
//! # graph.add(0, "AGCT");
//! # graph.add(1, "TGCA");
//! # let index = GraphFmIndex::build(&graph, 2, 100)?;
//! let mut found = Vec::new();
//! index.find_all(["GC", "TT", "CA"], |_, one| found.push(one));
//! let mut places = Vec::new();
//! index.locate_all(&found, |i, place| places.push((i, place.segment, place.start)));
//! places.sort();
//! assert_eq!(places, [(0, 0, 1), (0, 1, 1), (2, 1, 2)]);
//! # Ok::<(), bitloom::fm::graph::Error>(())
//! ```
//!
//! # Memory
//!
//! An index takes about 0.8 to 1.3 bytes for each base. To build it takes about 70 to 150
//! bytes for each base, or more if there are dense regions and the limit allows it, and one
//! thread. All strands together can have up to 2^32 - 2 bases and breaks.
//!
//! # Files
//!
//! [`write_to`](GraphFmIndex::write_to) saves an index and
//! [`read_from`](GraphFmIndex::read_from) loads it, as for an
//! [`FmIndex`](super#files). The graph is not in the file, and neither are the names of the
//! segments. `with_graph` notices if the graph is another one.
//!
//! # References
//!
//! [Sirén, Välimäki and Mäkinen (2014)](https://doi.org/10.1109/TCBB.2013.2297101) index the
//! walks of a graph by sorting what they spell. [Sirén (2017)][gcsa2] stops at a fixed
//! length, which is the order here, and merges keys with equal starts.
//!
//! [proof]: https://github.com/tmokveld/bitloom/blob/main/docs/proofs/patterns.md
//! [gcsa2]: https://doi.org/10.1137/1.9781611974768.2

use super::MANY;
use super::places::STEP;
use super::search::base;
use crate::dna::Record;
pub use crate::file::ReadError;
use crate::records::Records;
use crate::segments::{self, Segments};
use core::hint::black_box;
use core::iter::FusedIterator;
use core::ops::Range;
use core::{fmt, ptr};
use keys::{Edges, Keys, Paths, Rows};
use lines::Lines;
use starts::{Starts, Stored};
use std::vec;
use text::{END, Text};

mod file;
mod first;
mod keys;
mod lines;
mod starts;
#[cfg(test)]
mod tests;
mod text;

/// Why a graph cannot be indexed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The graph is not as [`Segments`] describes it.
    Graph(segments::Error),
    /// The order is 0 or more than 2^30.
    Order,
    /// The limit is less than the number of bases, each of which has at least one key.
    Limit {
        /// How many bases the graph has.
        bases: usize,
    },
    /// The graph has more than 2^32 - 2 bases and breaks, or so many places with a long
    /// pattern in common that their lists exceed 32 bits.
    TooLarge,
    /// The index was built from another graph.
    OtherGraph,
}

impl From<segments::Error> for Error {
    fn from(error: segments::Error) -> Self {
        Self::Graph(error)
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Graph(error) => error.fmt(f),
            Self::Order => f.write_str("the order has to be from 1 to 2^30"),
            Self::Limit { bases } => write!(f, "the limit is less than the {bases} bases"),
            Self::TooLarge => f.write_str("the graph exceeds 32 bits"),
            Self::OtherGraph => f.write_str("the index was built from another graph"),
        }
    }
}

impl core::error::Error for Error {}

/// What an index is made from.
struct Built {
    rows: Rows,
    edges: Edges,
    text: Text,
    records: Records,
    /// How long patterns can be.
    order: u32,
    /// The most paths at one time.
    limit: u32,
    /// How often keys had to be made shorter because of the keys behind them.
    #[cfg_attr(not(test), expect(dead_code))]
    passes: usize,
}

impl Built {
    /// With first keys of at most `first` bases.
    fn new(graph: &Segments<'_>, order: usize, limit: usize, first: u32) -> Result<Self, Error> {
        if !(1..=1 << 30).contains(&order) {
            return Err(Error::Order);
        }
        let order = order.next_power_of_two() as u32;
        let (text, records) = Text::new(graph)?;
        // No row may have the number that stands for none.
        let limit = limit.min(u32::MAX as usize - 2) as u32;
        let k = order.min(first);
        let grow = |k: u32, first: Option<(Keys, Paths)>, cut: bool| {
            let (mut keys, mut paths) = first?;
            let mut k = k;
            while k < order && keys::double(&mut keys, &mut paths, &text, limit, cut)? {
                k *= 2;
            }
            Some((keys, paths))
        };
        let first = |k: u32, cut: bool| first::keys(&text, k, limit, cut);
        let whole = first(k, false);
        let grown = if whole.is_some() {
            grow(k, whole, true)
        } else {
            // Many walks of half the length are the only ones with their key, and need not be
            // followed. That can be enough to cut none.
            let half = (k / 2).max(1);
            grow(half, first(half, false), false).or_else(|| grow(k, first(k, true), true))
        };
        let Some((keys, paths)) = grown else {
            let bases = text.bases();
            return Err(Error::Limit { bases });
        };
        let mut rows = Rows::new(keys, paths);
        rows.merge();
        let (edges, passes) = rows.close(&text);
        Ok(Self {
            rows,
            edges,
            text,
            records,
            order,
            limit,
            passes,
        })
    }
}

/// Finds where patterns begin in a graph.
#[derive(Clone)]
pub struct GraphFmIndex {
    lines: Lines,
    stored: Stored,
    records: Records,
    order: u32,
    limit: u32,
    /// Whether the graph has both strands.
    both: bool,
    /// Of the graph.
    digest: u64,
}

const _: () = {
    const fn shared<T: Send + Sync>() {}
    shared::<GraphFmIndex>();
};

impl fmt::Debug for GraphFmIndex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("GraphFmIndex").finish_non_exhaustive()
    }
}

/// How far the search for a pattern has come.
#[derive(Clone, Copy)]
struct Search<'p> {
    pattern: Record<'p>,
    /// Bases to go.
    left: usize,
    /// The first row that begins with the bases so far, and the end.
    rows: (usize, usize),
    /// Whether no row was cut before all of these bases.
    exact: bool,
}

impl<'p> Search<'p> {
    /// The search for an empty pattern, which is found nowhere.
    const NONE: Self = Self {
        pattern: Record::Ascii(&[]),
        left: 0,
        rows: (0, 0),
        exact: true,
    };

    #[inline(always)]
    fn new(index: &GraphFmIndex, pattern: Record<'p>) -> Self {
        let mut search = Self {
            pattern,
            left: pattern.len(),
            rows: (0, 0),
            exact: pattern.len() <= index.order as usize,
        };
        if search.left > 0 {
            search.left -= 1;
            let base = base(&pattern, search.left);
            if base < 4 {
                search.rows = index.lines.one(base);
            }
        }
        search
    }

    #[inline(always)]
    fn goes_on(&self) -> bool {
        (self.rows.0 < self.rows.1) & (self.left > 0)
    }

    /// Take one base more, of which there must be one.
    #[inline(always)]
    fn step(&mut self, index: &GraphFmIndex) {
        let read = self.pattern.len() - self.left;
        self.left -= 1;
        let base = base(&self.pattern, self.left);
        if base > 3 {
            self.rows = (0, 0);
            return;
        }
        let (low, high) = self.rows;
        // If there are several rows, each has a longer key than was read.
        let (rows, cut) = index.lines.step(base, low, high);
        if cut && high == low + 1 {
            self.exact &= !index.lines.is_short(low, read);
        }
        self.rows = rows;
        if (self.left == 0) & (rows.1 == rows.0 + 1) && index.lines.may_be_cut(rows.0) {
            self.exact &= !index.lines.is_short(rows.0, self.pattern.len());
        }
    }
}

impl GraphFmIndex {
    /// Index a graph, for exact answers to patterns of up to `order` bases. `limit` is how many
    /// walks to keep at one time. See [how to choose both](self#order-and-limit).
    ///
    /// # Errors
    /// Returns an [`Error`] if the graph is not sound or too large, or if the numbers are not
    /// possible.
    pub fn build(graph: &Segments<'_>, order: usize, limit: usize) -> Result<Self, Error> {
        Self::from_built(Built::new(graph, order, limit, first::MOST)?, graph)
    }

    fn from_built(built: Built, graph: &Segments<'_>) -> Result<Self, Error> {
        let Built {
            rows,
            edges,
            text,
            records,
            order,
            limit,
            ..
        } = built;
        let end = text.len() as u32;
        drop(text);
        let cuts = (0..rows.len()).filter(|&row| rows.keys.is_cut(row));
        let cuts: Vec<_> = cuts.map(|row| row as u32).collect();
        let lens = cuts.iter().map(|&row| rows.keys.len[row as usize]);
        let lens = lens.collect();
        let lines = Lines::new(&edges, cuts, lens);
        // A file has one more number for each base.
        if lines.later.iter().map(Vec::len).sum::<usize>() > u32::MAX as usize - 4 {
            return Err(Error::TooLarge);
        }
        let stored = Stored::new(&rows, &edges.edges, &lines, end).ok_or(Error::TooLarge)?;
        Ok(Self {
            lines,
            stored,
            records,
            order,
            limit,
            both: graph.has_both(),
            digest: graph.digest()?,
        })
    }

    /// The most bases for which an answer can be [`exact`](Found::exact).
    pub fn order(&self) -> usize {
        self.order as usize
    }

    /// The limit with which the index was built, or 2^32 - 3 if that is less.
    pub fn limit(&self) -> usize {
        self.limit as usize
    }

    /// How many keys are shorter than it takes to tell their places apart. A pattern that is
    /// longer than one of them, where it has that key, has no exact answer. Without any, all
    /// patterns of up to [`order`](Self::order) bases have one.
    pub fn cuts(&self) -> usize {
        self.lines.cuts.len()
    }

    /// Where a pattern begins.
    ///
    /// Use [`find_all`](Self::find_all) for many patterns.
    pub fn find<'p>(&self, pattern: impl Into<Record<'p>>) -> Found<'_> {
        let mut search = Search::new(self, pattern.into());
        while search.goes_on() {
            search.step(self);
        }
        self.found(&search)
    }

    /// Call `visit(i, found)` for each pattern in turn, where `found` is the result of
    /// [`find`](Self::find) for the pattern with the number `i`, from 0. There is a call for
    /// patterns that are not found too.
    pub fn find_all<'a, 'p>(
        &'a self,
        patterns: impl IntoIterator<Item: Into<Record<'p>>>,
        mut visit: impl FnMut(usize, Found<'a>),
    ) {
        let mut patterns = patterns.into_iter().map(Into::into).fuse();
        let mut searches = [Search::NONE; MANY];
        let mut first = 0;
        loop {
            let mut count = 0;
            for (search, pattern) in searches.iter_mut().zip(&mut patterns) {
                *search = Search::new(self, pattern);
                count += 1;
            }
            if count == 0 {
                break;
            }
            self.search_all(&mut searches);
            for search in &searches[..count] {
                visit(first, self.found(search));
                first += 1;
            }
        }
    }

    fn found(&self, search: &Search<'_>) -> Found<'_> {
        let (low, high) = search.rows;
        // That there is nothing is always sure.
        let exact = search.exact || low >= high;
        Found {
            index: self,
            rows: low..high.max(low),
            exact,
        }
    }

    /// Finish all searches. Each round takes one base of every pattern that is not done. Those
    /// of an earlier block are, so they can stay behind the last ones.
    #[inline(never)]
    fn search_all(&self, searches: &mut [Search<'_>; MANY]) {
        // Noted without a branch, since it is hard to foresee when a search ends.
        let mut active = [0; MANY];
        let mut count = 0;
        for (i, search) in searches.iter().enumerate() {
            active[count] = i as u8;
            count += usize::from(search.goes_on());
        }
        while count > 0 {
            // A jump that is foreseen wrongly can only be taken back once its line is there.
            // So read all lines of this round first, which takes no jumps.
            let rows = active[..count]
                .iter()
                .map(|&i| searches[usize::from(i)].rows);
            black_box(rows.fold(0, |sum, rows| sum ^ self.lines.touch(rows)));
            let mut left = 0;
            for at in 0..count {
                let i = active[at];
                let search = &mut searches[usize::from(i)];
                search.step(self);
                active[left] = i;
                left += usize::from(search.goes_on());
            }
            count = left;
        }
    }

    /// Call `visit(i, place)` for each place of `found[i]`, for one `i` after the other and in
    /// the order of the places. The number `i` is the position in this slice.
    ///
    /// # Panics
    /// Panics if one of them is from another index.
    pub fn locate_all(&self, found: &[Found<'_>], mut visit: impl FnMut(usize, Place)) {
        assert!(
            found.iter().all(|found| ptr::eq(found.index, self)),
            "the places are from another index"
        );
        let rows = found.iter().map(|found| found.rows.clone());
        self.starts(rows, |i, starts| {
            starts.iter().for_each(|&start| visit(i, self.place(start)));
        });
    }

    /// Call `visit` with the number of every range of rows and all of its starts, in order and
    /// each once.
    fn starts(
        &self,
        ranges: impl Iterator<Item = Range<usize>>,
        mut visit: impl FnMut(usize, &[u32]),
    ) {
        let mut rows = ranges
            .enumerate()
            .flat_map(|(i, rows)| rows.map(move |row| (i, row)));
        let mut of = [0; MANY];
        let mut walks = [(0, 0); MANY];
        let mut starts = Vec::new();
        let mut last = 0;
        let mut finish = |i: usize, starts: &mut Vec<u32>| {
            starts.sort_unstable();
            starts.dedup();
            // Only in a file made up on purpose one can be behind the end.
            starts.truncate(starts.partition_point(|&start| start < self.stored.end));
            if !starts.is_empty() {
                visit(i, starts);
            }
            starts.clear();
        };
        loop {
            let mut count = 0;
            for ((of, walk), (i, row)) in of.iter_mut().zip(&mut walks).zip(&mut rows) {
                (*of, *walk) = (i, (row as u32, 0));
                count += 1;
            }
            if count == 0 {
                break;
            }
            self.walk_all(&mut walks[..count]);
            for (&i, &(number, steps)) in of.iter().zip(&walks[..count]) {
                if i != last {
                    finish(last, &mut starts);
                    last = i;
                }
                if number == END {
                    continue;
                }
                match self.stored.starts(number) {
                    Starts::One(start) => starts.push(start.saturating_add(steps)),
                    Starts::Several(list) => {
                        starts.extend(list.iter().map(|start| start.saturating_add(steps)));
                    }
                }
            }
        }
        finish(last, &mut starts);
    }

    /// Go from each row to a source until one has its starts stored. Replaces the row by what
    /// is stored and the number of steps.
    #[inline(never)]
    fn walk_all(&self, walks: &mut [(u32, u32)]) {
        let mut active: [u8; MANY] = core::array::from_fn(|i| i as u8);
        let (mut count, mut steps) = (walks.len(), 0);
        while count > 0 && steps < STEP {
            let mut left = 0;
            for at in 0..count {
                let i = active[at];
                let walk = &mut walks[usize::from(i)];
                if let Some(number) = self.stored.get(walk.0 as usize) {
                    *walk = (number, steps);
                } else {
                    walk.0 = self.lines.source(walk.0 as usize) as u32;
                    active[left] = i;
                    left += 1;
                }
            }
            count = left;
            steps += 1;
        }
        // Only in a file made up on purpose, in which it could go on for ever.
        for &i in &active[..count] {
            walks[usize::from(i)].0 = END;
        }
    }

    #[inline]
    fn place(&self, start: u32) -> Place {
        let (segment, start) = self.records.locate(start);
        Place { segment, start }
    }

    /// Bytes that the index takes, without those of the segments.
    #[doc(hidden)]
    pub fn bytes(&self) -> [usize; 4] {
        let Stored { places, lists, .. } = &self.stored;
        let marks = 64 * places.marks.len();
        [
            self.lines.bytes(),
            marks,
            4 * places.places.len(),
            4 * lists.len(),
        ]
    }

    /// How many rows there are, lines with many edges, and edges that are not the first one of
    /// their source.
    #[doc(hidden)]
    pub fn counts(&self) -> [usize; 3] {
        let later = self.lines.later.iter().map(Vec::len).sum();
        [self.lines.rows(), self.lines.dense.len() / 2, later]
    }
}

/// Where a pattern begins.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Place {
    /// Number of the segment, or of the strand in a graph with both.
    pub segment: usize,
    /// Start in the segment.
    pub start: usize,
}

/// What a [`GraphFmIndex`] found for a pattern.
#[derive(Clone)]
pub struct Found<'a> {
    index: &'a GraphFmIndex,
    rows: Range<usize>,
    exact: bool,
}

impl fmt::Debug for Found<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // To find all places could take long.
        f.debug_struct("Found")
            .field("rows", &self.rows())
            .field("exact", &self.exact)
            .finish_non_exhaustive()
    }
}

impl Found<'_> {
    /// Whether the pattern surely begins at all of the places. If not, it can be missing at
    /// some of them, and [`WithGraph::find`] tells. There is never one that is left out.
    pub fn exact(&self) -> bool {
        self.exact
    }

    /// Whether there is no place.
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// How many keys begin with the pattern. That is about how many places there are, but a
    /// place can have several keys, and a key several places.
    pub fn rows(&self) -> usize {
        self.rows.len()
    }
}

impl<'a> IntoIterator for Found<'a> {
    type Item = Place;
    type IntoIter = Places<'a>;

    /// Find the places, which takes time and memory for all of them.
    fn into_iter(self) -> Places<'a> {
        let mut all = Vec::new();
        let rows = core::iter::once(self.rows);
        self.index
            .starts(rows, |_, starts| all.extend_from_slice(starts));
        Places {
            index: self.index,
            starts: all.into_iter(),
        }
    }
}

/// The places of a [`Found`], each once, by segment as they were added and then by start.
#[derive(Clone)]
pub struct Places<'a> {
    index: &'a GraphFmIndex,
    starts: vec::IntoIter<u32>,
}

impl fmt::Debug for Places<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Places")
            .field("len", &self.len())
            .finish_non_exhaustive()
    }
}

impl Iterator for Places<'_> {
    type Item = Place;

    #[inline]
    fn next(&mut self) -> Option<Place> {
        self.starts.next().map(|start| self.index.place(start))
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        self.starts.size_hint()
    }
}

impl ExactSizeIterator for Places<'_> {}
impl FusedIterator for Places<'_> {}

/// A [`GraphFmIndex`] together with its graph.
#[derive(Clone)]
pub struct WithGraph<'a> {
    index: &'a GraphFmIndex,
    text: Text,
}

impl fmt::Debug for WithGraph<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("WithGraph").finish_non_exhaustive()
    }
}

impl GraphFmIndex {
    /// Check places in the graph, so that answers are exact for patterns of any length. Only
    /// those of an answer that is not exact need it. Keep the result for many patterns, since
    /// each call reads the whole graph.
    ///
    /// # Errors
    /// Returns [`Error::OtherGraph`] if the index was built from another graph.
    pub fn with_graph(&self, graph: &Segments<'_>) -> Result<WithGraph<'_>, Error> {
        // The digest does not say whether the graph has both strands.
        if graph.digest()? != self.digest || graph.has_both() != self.both {
            return Err(Error::OtherGraph);
        }
        let (text, _) = Text::new(graph)?;
        Ok(WithGraph { index: self, text })
    }
}

impl WithGraph<'_> {
    /// Where a pattern begins, in order.
    pub fn find<'p>(&self, pattern: impl Into<Record<'p>>) -> Vec<Place> {
        let pattern = pattern.into();
        let found = self.index.find(pattern);
        let exact = found.exact;
        let mut places = Vec::new();
        let mut walks = Walks::default();
        let rows = core::iter::once(found.rows);
        self.index.starts(rows, |_, starts| {
            let starts = starts.iter();
            let sure = starts.filter(|&&start| exact || walks.spell(&self.text, start, &pattern));
            places.extend(sure.map(|&start| self.index.place(start)));
        });
        places
    }
}

/// Where the walks from a start are that spell a pattern so far.
#[derive(Default)]
struct Walks {
    now: Vec<u32>,
    next: Vec<u32>,
}

impl Walks {
    /// Whether one of the walks from a start spells a pattern. Takes at most as many steps for
    /// each base as there are places with it, however many walks meet there.
    fn spell(&mut self, text: &Text, start: u32, pattern: &Record<'_>) -> bool {
        self.now.clear();
        self.now.push(start);
        for at in 0..pattern.len() {
            let base = base(pattern, at);
            self.now
                .retain(|&place| place != END && text.base(place).map(usize::from) == Some(base));
            if self.now.is_empty() {
                return false;
            }
            if at + 1 < pattern.len() {
                self.next.clear();
                self.next
                    .extend(self.now.iter().flat_map(|&place| text.after(place)));
                if self.next.len() > 1 {
                    self.next.sort_unstable();
                    self.next.dedup();
                }
                core::mem::swap(&mut self.now, &mut self.next);
            }
        }
        true
    }
}
