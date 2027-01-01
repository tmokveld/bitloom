//! Seeds of a graph, including those that cross links.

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
