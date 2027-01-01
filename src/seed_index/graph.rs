//! Index the seeds of a sequence graph, including those that cross links.
//!
//! A [`GraphSeedIndex`] is a [`SeedIndex`] of [`Segments`] and the links between them. Every
//! hit has the number of a segment as its `record`, and a start in that segment.
//!
//! ```
//! use bitloom::seed_index::{SeedSpec, graph::GraphSeedIndex};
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
//! let spec = SeedSpec::canonical_kmers(5)?;
//! let (index, skipped) = GraphSeedIndex::build(&graph, &spec, 256)?;
//! assert!(skipped.is_empty());
//!
//! // A read with the T. All of its seeds begin in segment 0 and cross links.
//! let mut places = Vec::new();
//! index.query().lookup("GCATGGA", |start, _, _, hits| {
//!     places.extend(hits.map(|hit| (start, hit.record, hit.start)));
//! });
//! assert_eq!(places, [(0, 0, 5), (1, 0, 6), (2, 0, 7)]);
//!
//! let mut bytes = Vec::new();
//! index.write_to(&mut bytes, b"names")?;
//! let (loaded, metadata) = GraphSeedIndex::read_from_checked(&bytes[..], &spec, &graph)?;
//! assert_eq!((loaded.skipped(), &metadata[..]), (0, &b"names"[..]));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Hits
//!
//! Each start of a segment is either complete or skipped:
//!
//! - **Complete:** at most `max_walks` [walks](crate::segments#walks) of [`SeedSpec::window`]
//!   bases begin there. Every seed that the settings select from any of them, each read by
//!   itself, has a hit at its own place.
//! - **Skipped:** more walks begin there. None of them adds a hit, and
//!   [`build`](GraphSeedIndex::build) names the start.
//!
//! K-mers, syncmers and masks begin where their walk does, so a skipped start has no hits at
//! all. A minimizer can lie up to `w - 1` bases behind the start of its window, also in
//! another segment. It has a hit as soon as one complete start leads to it.
//!
//! A seed has one hit, however many walks lead to it. If walks from one start give one key on
//! different strands, these are two.
//!
//! **A hit tells where a seed begins, not which way it goes on.** Two seeds of a read can hit
//! the same segment on different branches. An alignment to the graph has to settle that.
//!
//! # What a lookup cannot miss
//!
//! Let a read have some bases in common with a walk, without a break or a difference. If no
//! start in that part was skipped, it has a hit there as soon as it is this long:
//!
//! | Seeds | Bases |
//! | --- | --- |
//! | K-mers, a mask | [`SeedSpec::span`]: every start has a seed |
//! | Minimizers | [`SeedSpec::window`], `k + w - 1` |
//! | Closed syncmers | `2 * k - s - 1` |
//! | Open syncmers, or any seeds with a [sample](crate::sample) | no length is enough |
//!
//! Canonical settings cover reads of both strands, the others only reads in the direction of
//! the links. If [`GraphSeedIndex::skipped`] is not zero, a read without hits shows nothing
//! unless you check that none of the skipped starts matter to it.
//!
//! # The limit on walks
//!
//! Where many short segments branch in a row, the number of walks can double with every few
//! bases. `max_walks` bounds the work and the number of hits of one start. A start inside of a
//! segment has one walk, so only its last [`SeedSpec::window`]` - 1` starts can be skipped.
//!
//! Start with 256 for windows of up to about 32 bases, and with 4096 for wider ones. A larger
//! limit costs little if few starts need it. If more than a few starts are skipped, raise the
//! limit or use shorter windows. [`Segments::skipped`] counts them for a window and a limit
//! without building an index.
//!
//! # Files
//!
//! A file has the format of a [seed index](super#files), with a description of the graph ahead
//! of the settings. [`SeedIndex::read_from`] refuses it. The description has the limit, the
//! number of skipped starts, and a checksum of the numbers, bases and links of the graph, but
//! not the graph itself. [`GraphSeedIndex::read_from_checked`] compares it with a graph that you
//! have. Graphs with the same segments and links give the same file, whatever the order of the
//! links.

use super::{Query, SeedIndex, SeedIndexBuilder, SeedSpec};
use crate::dna::Record;
use crate::kmer::Strand;
use crate::postings::{self, Postings, STRANDS};
use crate::segments::{self, Segments, Skipped, Walks};
use core::fmt;
use core::iter::Peekable;
use core::slice;

mod file;
#[cfg(test)]
mod tests;

pub use file::ReadError;

/// Why a graph could not be indexed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The graph is not sound, or the limit on walks is zero.
    Segments(segments::Error),
    /// The segments or the seeds are too many, see [`postings::Error::TooLarge`].
    Postings(postings::Error),
}

impl From<segments::Error> for Error {
    fn from(error: segments::Error) -> Self {
        Self::Segments(error)
    }
}

impl From<postings::Error> for Error {
    fn from(error: postings::Error) -> Self {
        Self::Postings(error)
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Segments(error) => error.fmt(f),
            Self::Postings(error) => error.fmt(f),
        }
    }
}

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Segments(error) => Some(error),
            Self::Postings(error) => Some(error),
        }
    }
}

/// Places of all segments in a row, with the strand of a seed in the low two bits.
struct Places {
    begins: Vec<u64>,
}

impl Places {
    fn new(graph: &Segments<'_>) -> Self {
        let mut end = 0;
        let begins = (0..graph.len()).map(|i| {
            let begin = end;
            end += graph.get(i).1.len() as u64;
            begin
        });
        Self {
            begins: begins.collect(),
        }
    }

    fn of(&self, index: usize, start: usize, strand: Strand) -> u64 {
        (self.begins[index] + start as u64) << 2 | strand as u64
    }
}

/// A place and the key there.
type Seed = (u64, u64);

/// Seeds of windows that cross links.
#[derive(Default)]
struct Linked {
    /// Those of the current segment, until it is known which of its starts are skipped.
    new: Vec<Seed>,
    seeds: Vec<Seed>,
    /// So many of `seeds` are sorted and unique.
    sorted: usize,
}

impl Linked {
    /// Fewer seeds than this are not sorted on the way, except in tests.
    const FEW: usize = if cfg!(test) { 4 } else { 1 << 16 };

    fn keep(&mut self) {
        // Most duplicates come from walks of one segment.
        self.new.sort_unstable();
        self.new.dedup();
        self.seeds.append(&mut self.new);
        // The others are dropped whenever there can be as many as seeds, which bounds both the
        // memory and the time.
        if self.seeds.len() > 2 * self.sorted.max(Self::FEW) {
            self.sort();
        }
    }

    fn sort(&mut self) {
        self.seeds.sort_unstable();
        self.seeds.dedup();
        self.sorted = self.seeds.len();
    }

    fn clear(&mut self) {
        self.seeds.clear();
        self.sorted = 0;
    }
}

/// Add the seeds of one segment in order and each once: those inside of it, and those of `linked`
/// that lie in it.
fn add_segment(
    builder: &mut SeedIndexBuilder,
    graph: &Segments<'_>,
    places: &Places,
    index: usize,
    linked: &mut Peekable<slice::Iter<'_, Seed>>,
    inside: &mut Vec<Seed>,
) {
    let (segment, record) = graph.get(index);
    let wide = builder.spec.window() > builder.spec.span();
    inside.clear();
    if wide {
        // Each window settles ties by itself, so a later one can select an earlier seed, and
        // also one that came before.
        let (scanner, sample) = (&mut builder.scanner, builder.spec.sampling());
        scanner.scan(record, sample, |start, key, strand| {
            inside.push((places.of(index, start, strand), key));
        });
        inside.sort_unstable();
        inside.dedup();
    } else {
        // These come before all that cross the end of the segment.
        builder.add_record(segment, record);
    }
    let begin = places.begins[index];
    let mut add = |(place, key): Seed| {
        let strand = STRANDS[place as usize & 3];
        let start = (place >> 2) - begin;
        builder.postings.add(segment, start as usize, key, strand);
    };
    for &seed in &*inside {
        while let Some(&before) = linked.next_if(|linked| linked.0 < seed.0) {
            add(before);
        }
        // At the same place there is the same seed, since all of its bases are in here.
        linked.next_if_eq(&&seed);
        add(seed);
    }
    let end = places.of(index, record.len(), Strand::Forward);
    while let Some(&seed) = linked.next_if(|seed| seed.0 < end) {
        add(seed);
    }
}

/// The seeds of a graph with the settings they were selected with.
#[derive(Clone, Debug)]
pub struct GraphSeedIndex {
    /// Not public, since it would save a file that does not mention the graph.
    seeds: SeedIndex,
    max_walks: u32,
    skipped: u64,
    /// Of the graph, to compare it with another one after loading.
    digest: u64,
}

impl GraphSeedIndex {
    /// Index the seeds of `graph` that `spec` selects, and list the starts that are skipped
    /// because more than `max_walks` walks begin there.
    ///
    /// # Errors
    /// Returns an [`Error`] if the graph has an empty segment or a link to an unknown one, if
    /// `max_walks` is zero, or at the limits of
    /// [`PostingsBuilder::finish`](postings::PostingsBuilder::finish).
    pub fn build(
        graph: &Segments<'_>,
        spec: &SeedSpec,
        max_walks: u32,
    ) -> Result<(Self, Vec<Skipped>), Error> {
        let mut walks = Walks::new(graph, spec.window(), max_walks)?;
        let places = Places::new(graph);
        // A window that is wider than its seed can select one in any other segment.
        let wide = spec.window() > spec.span();
        let mut builder = SeedIndexBuilder::new(spec.clone());
        let (mut linked, mut skipped) = (Linked::default(), Vec::new());
        let mut left = 0;
        for i in 0..graph.len() {
            let mut known = None;
            loop {
                linked.new.clear();
                let over = walks.across(i, known.as_ref(), |walk| {
                    let text = Record::Ascii(walk.text);
                    builder
                        .scanner
                        .scan(text, spec.sampling(), |start, key, strand| {
                            let (segment, start) = walk.locate(start);
                            linked.new.push((places.of(segment, start, strand), key));
                        });
                });
                if over == known {
                    break;
                }
                known = over;
            }
            skipped.extend(known);
            linked.keep();
            if !wide || i + 1 == graph.len() {
                linked.sort();
                let mut seeds = linked.seeds.iter().peekable();
                for i in left..=i {
                    add_segment(&mut builder, graph, &places, i, &mut seeds, &mut linked.new);
                }
                left = i + 1;
                linked.clear();
            }
        }
        let index = Self {
            seeds: builder.finish()?,
            max_walks,
            skipped: skipped.iter().map(|over| over.starts.len() as u64).sum(),
            digest: walks.digest(),
        };
        Ok((index, skipped))
    }

    /// The settings used to build this index.
    pub fn spec(&self) -> &SeedSpec {
        self.seeds.spec()
    }

    /// The most walks that a start can have without being skipped.
    pub fn max_walks(&self) -> u32 {
        self.max_walks
    }

    /// Number of starts that were skipped. To list them, pass the window of the seeds and
    /// [`max_walks`](Self::max_walks) to [`Segments::skipped`].
    pub fn skipped(&self) -> u64 {
        self.skipped
    }

    /// Access the underlying postings. You must supply compatible keys yourself.
    pub fn postings(&self) -> &Postings {
        self.seeds.postings()
    }

    /// Prepare a scanner and a fixed amount of space for batched lookups.
    /// Reuse the query across records.
    pub fn query(&self) -> Query<'_> {
        self.seeds.query()
    }
}
