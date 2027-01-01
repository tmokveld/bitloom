//! Build and query postings with the same scanner, even after saving and loading.
//!
//! A [`SeedSpec`] describes the scanner, its lengths or mask, strand handling and
//! optional [sample](crate::sample). A [`SeedIndexBuilder`] takes whole records.
//! The finished [`SeedIndex`] needs only the settings and [`Postings`]. Each thread
//! can have a [`Query`] with its own scanner and buffers. For a sequence graph use
//! [`graph`].
//!
//! ```
//! use bitloom::seed_index::{MinimizerRule, ReadError, SeedIndex, SeedIndexBuilder, SeedSpec};
//!
//! let read = b"ACGTGCTCAGAGACTCAGAGGA";
//! let spec = SeedSpec::canonical_minimizers(10, 5, MinimizerRule::Modulo)?;
//! let mut builder = SeedIndexBuilder::new(spec);
//! builder.add(7, read);
//! let index = builder.finish()?;
//! let mut bytes = Vec::new();
//! index.write_to(&mut bytes, b"reference")?;
//!
//! let (loaded, metadata) = SeedIndex::read_from(&bytes[..])?;
//! assert_eq!(metadata, b"reference");
//! assert_eq!(loaded.spec(), index.spec());
//! let mut query = loaded.query();
//! let mut pairs = Vec::new();
//! query.lookup(read, |start, key, strand, hits| {
//!     pairs.extend(hits.map(|hit| (start, hit.record, hit.start)));
//! });
//! assert_eq!(pairs, [(2, 7, 2), (4, 7, 4), (9, 7, 9), (12, 7, 12)]);
//!
//! let other = SeedSpec::canonical_minimizers(10, 5, MinimizerRule::Standard)?;
//! assert!(matches!(SeedIndex::read_from_checked(&bytes[..], &other),
//!                  Err(ReadError::Mismatch { .. })));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Keys
//!
//! All keys use [`AcgtMsb`](crate::format::AcgtMsb). Forward scans report
//! [`Strand::Forward`]. Canonical scans report the chosen strand, including ties.
//! The order, breaks and repeated starts are those of the selected scanner. A
//! [sample](crate::sample) filters the keys after selection. Each spaced mask
//! needs its own index.
//!
//! For other encodings or custom selection, use [`postings`] directly.
//!
//! # Files
//!
//! These are ordinary postings files. A versioned description of the scan precedes
//! your bytes in the metadata. [`SeedIndex::read_from`] separates the two.
//! [`Postings::read_from`] returns the combined bytes. Ordinary postings with no
//! description give [`ReadError::MissingSpec`] when read as a seed index.
//! As for postings, use files from a trusted source. The checks detect accidental
//! damage. They cannot establish which scanner actually produced a set of keys.

use crate::dna::Record;
use crate::kmer::Strand;
use crate::postings::{self, Hits, MANY, Postings, PostingsBuilder};
use scan::Scanner;

mod file;
pub mod graph;
mod scan;
mod spec;
#[cfg(test)]
mod tests;

pub use file::ReadError;
pub use spec::{MinimizerRule, SeedMethod, SeedSpec, SyncmerRule};

/// Collects the seeds of a sequence of records for a [`SeedIndex`].
#[derive(Debug)]
pub struct SeedIndexBuilder {
    spec: SeedSpec,
    scanner: Scanner,
    postings: PostingsBuilder,
    last: Option<usize>,
}

impl SeedIndexBuilder {
    /// Prepare to scan each record with `spec`.
    pub fn new(spec: SeedSpec) -> Self {
        Self {
            scanner: Scanner::new(&spec),
            postings: PostingsBuilder::new(spec.k()).expect("a valid key length"),
            spec,
            last: None,
        }
    }

    /// Scan one ASCII or packed record. Every start is relative to this record.
    ///
    /// # Panics
    /// Record numbers must strictly increase, even for records without seeds.
    pub fn add<'a>(&mut self, record: usize, sequence: impl Into<Record<'a>>) {
        self.add_record(record, sequence.into());
    }

    fn add_record(&mut self, record: usize, sequence: Record<'_>) {
        assert!(
            self.last.is_none_or(|last| last < record),
            "the records are not in order"
        );
        self.last = Some(record);
        self.scanner
            .scan(sequence, self.spec.sampling(), |start, key, strand| {
                self.postings.add(record, start, key, strand);
            });
    }

    /// Sort the seeds and release the scanner.
    ///
    /// # Errors
    /// Returns [`postings::Error::TooLarge`] at the limits of [`PostingsBuilder::finish`].
    pub fn finish(self) -> Result<SeedIndex, postings::Error> {
        Ok(SeedIndex {
            spec: self.spec,
            postings: self.postings.finish()?,
        })
    }
}

/// A scan specification and the postings built with it. Threads can share an index.
#[derive(Clone, Debug)]
pub struct SeedIndex {
    spec: SeedSpec,
    postings: Postings,
}

impl SeedIndex {
    /// The settings used to build this index.
    pub fn spec(&self) -> &SeedSpec {
        &self.spec
    }

    /// Access the underlying postings. You must supply compatible keys yourself.
    pub fn postings(&self) -> &Postings {
        &self.postings
    }

    /// Prepare a scanner and a fixed amount of space for batched lookups.
    /// Reuse the query across records.
    pub fn query(&self) -> Query<'_> {
        Query {
            index: self,
            scanner: Scanner::new(&self.spec),
            batch: Box::new(Batch {
                keys: [0; MANY],
                starts: [0; MANY],
                strands: [Strand::Forward; MANY],
            }),
        }
    }
}

/// A scanner and lookup buffers for one thread, borrowing a [`SeedIndex`].
pub struct Query<'a> {
    index: &'a SeedIndex,
    scanner: Scanner,
    batch: Box<Batch>,
}

struct Batch {
    keys: [u64; MANY],
    starts: [usize; MANY],
    strands: [Strand; MANY],
}

impl<'a> Query<'a> {
    /// Scan one ASCII or packed record. Call `visit(start, key, strand, hits)`
    /// for every selected seed in scanner order, including those without hits.
    /// The first three arguments describe the query seed. The [`Hits`] describe
    /// indexed seeds in insertion order and can outlive this call.
    pub fn lookup<'r>(
        &mut self,
        sequence: impl Into<Record<'r>>,
        mut visit: impl FnMut(usize, u64, Strand, Hits<'a>),
    ) {
        self.lookup_record(sequence.into(), &mut visit);
    }

    // Keep the scanner loops out of the caller, also for many different visitors.
    fn lookup_record(
        &mut self,
        record: Record<'_>,
        visit: &mut dyn FnMut(usize, u64, Strand, Hits<'a>),
    ) {
        let batch = &mut self.batch;
        let mut lookup = |batch: &Batch, len| {
            self.index
                .postings
                .lookup_all(&batch.keys[..len], |i, hits| {
                    visit(batch.starts[i], batch.keys[i], batch.strands[i], hits);
                });
        };
        let mut len = 0;
        self.scanner
            .scan(record, self.index.spec.sampling(), |start, key, strand| {
                batch.keys[len] = key;
                batch.starts[len] = start;
                batch.strands[len] = strand;
                len += 1;
                if len == MANY {
                    lookup(batch, len);
                    len = 0;
                }
            });
        if len > 0 {
            lookup(batch, len);
        }
    }
}
