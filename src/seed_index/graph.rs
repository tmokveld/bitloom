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
//! - **Complete:** at most `max_walks` [walks](crate::segments#walks) of [`SeedSpec::span`]
//!   bases begin there. It has one hit for every key and strand that the settings select from
//!   any of them, each read by itself. Walks that agree in both give one hit.
//! - **Skipped:** more walks begin there. It has no hits at all, and
//!   [`build`](GraphSeedIndex::build) names it.
//!
//! **A hit tells where a seed begins, not which way it goes on.** Two seeds of a read can hit
//! the same segment on different branches. An alignment to the graph has to settle that.
//!
//! The seeds are k-mers, syncmers or those of one mask, with or without a
//! [sample](crate::sample). Minimizers also depend on the bases next to them, which differ
//! between walks, so they give [`Error::Minimizers`].
//!
//! # What a lookup cannot miss
//!
//! Let a read have some bases in common with a walk, without a break or a difference. If no
//! start in that part was skipped, it has a hit at its place as soon as it is this long:
//!
//! | Seeds | Bases |
//! | --- | --- |
//! | K-mers, a mask | [`SeedSpec::span`]: every start has a seed |
//! | Closed syncmers | `2 * k - s - 1` |
//! | Open syncmers, or any seeds with a sample | no length is enough |
//!
//! Canonical settings cover reads of both strands, the others only reads in the direction of
//! the links. If [`GraphSeedIndex::skipped`] is not zero, a read without hits shows nothing
//! unless you check that none of the skipped starts matter to it.
//!
//! # The limit on walks
//!
//! Where many short segments branch in a row, the number of walks can double with every few
//! bases. `max_walks` bounds the work and the number of hits of one start. A start inside of a
//! segment has one walk, so only the last `span - 1` starts of each segment can be skipped.
//!
//! Start with 256 for seeds of up to about 32 bases, and with 4096 for masks that span twice as
//! many. A larger limit costs little if few starts need it. If more than a few starts are
//! skipped, raise the limit or use shorter seeds. [`Segments::skipped`] counts them for a span
//! and a limit without building an index.
//!
//! # Files
//!
//! A file has the format of a [seed index](super#files), with a description of the graph ahead
//! of the settings. [`SeedIndex::read_from`] refuses it. The description has the limit, the
//! number of skipped starts, and a checksum of the numbers, bases and links of the graph, but
//! not the graph itself. [`GraphSeedIndex::read_from_checked`] compares it with a graph that you
//! have. Graphs with the same segments and links give the same file, whatever the order of the
//! links.

use super::{Query, SeedIndex, SeedIndexBuilder, SeedMethod, SeedSpec};
use crate::dna::Record;
use crate::postings::{self, Postings};
use crate::segments::{self, Segments, Skipped, Walks};
use core::fmt;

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
    /// The settings are for minimizers.
    Minimizers,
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
            Self::Minimizers => f.write_str(
                "minimizers depend on the bases next to them, which differ between the walks \
                 of a graph: use k-mers, syncmers or a mask",
            ),
            Self::Postings(error) => error.fmt(f),
        }
    }
}

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Segments(error) => Some(error),
            Self::Minimizers => None,
            Self::Postings(error) => Some(error),
        }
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
    /// Returns an [`Error`] if `spec` is for minimizers, if the graph has an empty segment or
    /// a link to an unknown one, if `max_walks` is zero, or at the limits of
    /// [`PostingsBuilder::finish`](postings::PostingsBuilder::finish).
    pub fn build(
        graph: &Segments<'_>,
        spec: &SeedSpec,
        max_walks: u32,
    ) -> Result<(Self, Vec<Skipped>), Error> {
        if matches!(spec.method(), SeedMethod::Minimizers { .. }) {
            return Err(Error::Minimizers);
        }
        let mut walks = Walks::new(graph, spec.span(), max_walks)?;
        let mut builder = SeedIndexBuilder::new(spec.clone());
        let (mut found, mut skipped) = (Vec::new(), Vec::new());
        for i in 0..graph.len() {
            let (segment, record) = graph.get(i);
            builder.add_record(segment, record);
            found.clear();
            let over = walks.across(i, |first, text| {
                let text = Record::Ascii(text);
                builder
                    .scanner
                    .scan(text, spec.sampling(), |start, key, strand| {
                        found.push((first + start, key, strand));
                    });
            });
            if let Some(over) = over {
                found.retain(|seed| seed.0 < over.starts.start);
                skipped.push(over);
            }
            // Walks that agree in a seed give it once. On two strands it is two seeds.
            found.sort_unstable_by_key(|&(start, key, strand)| (start, key, strand as u8));
            found.dedup();
            for &(start, key, strand) in &found {
                builder.postings.add(segment, start, key, strand);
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

    /// Number of starts that were skipped. To list them, pass the span of the seeds and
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
