//! Syncmers: k-mers that are kept for the place of their smallest s-mer.
//!
//! The s-mers of a k-mer are the `k - s + 1` words of `s` bases in it. A scanner
//! hashes them and keeps the k-mer if one in a certain place has the smallest hash:
//!
//! - **Closed:** the first or the last. On random DNA about 2 in `k - s + 1` k-mers
//!   are kept.
//! - **Open:** the middle one. That is about 1 in `k - s + 1`.
//!
//! Only the bases of a k-mer decide whether it is kept. A change next to it does not
//! matter, as it can for [minimizers](crate::minimizer). So two similar records have more
//! syncmers in common, if equally many are kept. Use [`SyncmerScanner`] for records
//! in a known orientation and [`CanonicalSyncmerScanner`] if they can come from either
//! strand.
//!
//! ```
//! use bitloom::syncmer::SyncmerScanner;
//! let mut hits = Vec::new();
//! SyncmerScanner::open(9, 5)?.scan(b"ACGTGCTCAGAGACTCAGAGGA", |start, word| {
//!     hits.push((start, word.to_string()));
//! });
//! let words = [(0, "ACGTGCTCA"), (7, "CAGAGACTC")];
//! assert_eq!(hits, words.map(|(start, word)| (start, word.into())));
//! # Ok::<(), bitloom::syncmer::Error>(())
//! ```
//!
//! # Closed or open
//!
//! Closed syncmers leave no large gaps: of any `k - s` k-mers in a row at least one is
//! kept, if they have no break. Two records that share `2 * k - s - 1` bases therefore
//! share a syncmer. Open syncmers promise nothing of use here. But they overlap less, so
//! that equally many of them cover more of a record.
//!
//! # Hits
//!
//! Every k-mer is a hit at most once, and starts always increase. A k-mer with a break
//! is not kept. A record with fewer than `k` bases has no hits.
//!
//! # Order
//!
//! The hash of an s-mer is the one that the scanner for
//! [minimizers](crate::minimizer#order) of the same strands computes for a k-mer. Again
//! only its upper 16 bits count. If several s-mers of a k-mer have the smallest hash,
//! it is enough that one of them is in the right place. So there are no ties to settle.
//! Programs that choose one of them first keep fewer k-mers.
//!
//! This matters in tandem repeats with a short unit. In a run of one base every k-mer is
//! kept. Short s-mers are equal more often as well: with `s` below 8 clearly more k-mers
//! are kept than the shares above.
//!
//! All of this is part of the interface, since another order keeps other k-mers. The
//! two scanners do not keep the same k-mers. Use one of them, with the same rule, `k`
//! and `s`, for everything that is compared.

use crate::dna::Record;
use crate::kmer::{DnaKmer, Strand};
pub use crate::select::RecordTooLong;
use crate::select::{Scan, Select, Selector, Shape};
use core::fmt;

#[cfg(test)]
pub(crate) mod tests;

/// Lengths that a scanner does not support.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The length of the k-mers is outside `1..=32`.
    InvalidLength { k: usize },
    /// The length of the s-mers is not at least one and less than `k`.
    InvalidPart { k: usize, s: usize },
    /// Only for open syncmers: a k-mer has an even number of s-mers, so that none is in
    /// the middle. This is so if `k - s` is odd.
    NoMiddle { k: usize, s: usize },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength { k } => write!(f, "DNA k-mer length {k} is outside 1..=32"),
            Self::InvalidPart { k, s } => write!(
                f,
                "s-mer length {s} is not at least 1 and less than the k-mer length {k}"
            ),
            Self::NoMiddle { k, s } => write!(
                f,
                "a {k}-mer has {} {s}-mers, an even number without a middle one",
                k - s + 1
            ),
        }
    }
}

impl core::error::Error for Error {}

#[derive(Clone)]
struct Syncmers {
    scan: Scan,
    open: bool,
}

/// Check the lengths without allocating a scanner.
pub(crate) fn validate(k: usize, s: usize, open: bool) -> Result<(), Error> {
    if !(1..=DnaKmer::MAX_K).contains(&k) {
        return Err(Error::InvalidLength { k });
    }
    if !(1..k).contains(&s) {
        return Err(Error::InvalidPart { k, s });
    }
    if open && (k - s) % 2 == 1 {
        return Err(Error::NoMiddle { k, s });
    }
    Ok(())
}

impl Syncmers {
    fn new(k: usize, s: usize, open: bool) -> Result<Self, Error> {
        validate(k, s, open)?;
        // A window of s-mers is a k-mer.
        let shape = Shape {
            t: s,
            k: s,
            w: k - s + 1,
        };
        let scan = Scan::new(shape, k);
        Ok(Self { scan, open })
    }

    fn select<const STRANDS: usize>(&self) -> Select {
        if self.open {
            Selector::open::<STRANDS>
        } else {
            Selector::closed::<STRANDS>
        }
    }
}

macro_rules! common {
    ($name:ident, $strands:literal) => {
        impl fmt::Debug for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.debug_struct(stringify!($name))
                    .field("k", &self.k())
                    .field("s", &self.s())
                    .field("open", &self.0.open)
                    .finish_non_exhaustive()
            }
        }

        impl $name {
            /// Prepare to keep k-mers whose first or last s-mer has the smallest hash.
            ///
            /// # Errors
            /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32` and
            /// [`Error::InvalidPart`] if `s` is not at least one and less than `k`.
            pub fn closed(k: usize, s: usize) -> Result<Self, Error> {
                Syncmers::new(k, s, false).map(Self)
            }

            /// Prepare to keep k-mers whose middle s-mer has the smallest hash.
            ///
            /// # Errors
            /// Returns the errors of [`closed`](Self::closed), and
            /// [`Error::NoMiddle`] if `k - s` is odd.
            pub fn open(k: usize, s: usize) -> Result<Self, Error> {
                Syncmers::new(k, s, true).map(Self)
            }

            /// Number of bases in each k-mer.
            pub fn k(&self) -> usize {
                self.0.scan.shape.span()
            }

            /// Number of bases in each s-mer.
            pub fn s(&self) -> usize {
                self.0.scan.shape.t
            }

            /// Append the starts in scan order and return just the newly written slice.
            /// This is faster than [`scan`](Self::scan) if only the starts are needed.
            ///
            /// # Errors
            /// Returns [`RecordTooLong`] without changing `out` if the record exceeds
            /// [`u32::MAX`] bases. [`scan`](Self::scan) uses `usize` and has no such limit.
            pub fn append_positions<'a, 'out>(
                &mut self,
                record: impl Into<Record<'a>>,
                out: &'out mut Vec<u32>,
            ) -> Result<&'out [u32], RecordTooLong> {
                let select = self.0.select::<$strands>();
                self.0.scan.append_positions(record.into(), select, out)
            }
        }
    };
}

/// Keeps syncmers of one strand.
///
/// See the [module](self) for the two rules, the order and what is a hit.
///
/// The scanner reuses about 100 kB of buffers from record to record. Give each
/// thread a clone, which has buffers of its own. The `simd` feature makes scans faster
/// and does not change the hits.
#[derive(Clone)]
pub struct SyncmerScanner(Syncmers);

common!(SyncmerScanner, 1);

impl SyncmerScanner {
    /// Visit `(start, word)` of every hit.
    #[inline]
    pub fn scan<'a>(&mut self, record: impl Into<Record<'a>>, visit: impl FnMut(usize, DnaKmer)) {
        let select = self.0.select::<1>();
        self.0.scan.words(record.into(), select, visit);
    }
}

/// Keeps syncmers that do not depend on the strand.
///
/// A k-mer is kept exactly if its reverse complement is. So a record and its reverse
/// complement give the same keys, at mirrored starts and in the opposite order. This
/// has no exceptions.
///
/// An index finds a sequence on either strand:
///
/// ```
/// use bitloom::{hash::Mix, syncmer::CanonicalSyncmerScanner};
/// use std::collections::HashMap;
/// let mut scanner = CanonicalSyncmerScanner::closed(9, 5)?;
/// let mut index: HashMap<_, Vec<_>, _> = HashMap::with_hasher(Mix);
/// // The second record is the reverse complement of the first.
/// let records = ["ACGTGCTCAGAGACTCAGAGGA", "TCCTCTGAGTCTCTGAGCACGT"];
/// for (id, record) in records.into_iter().enumerate() {
///     scanner.scan(record, |start, key, strand| {
///         index.entry(key).or_default().push((id, start, strand));
///     });
/// }
/// assert_eq!(index.len(), 7);
/// assert!(index.values().all(|hits| hits[0].1 + 9 + hits[1].1 == 22));
/// # Ok::<(), bitloom::syncmer::Error>(())
/// ```
///
/// With many seeds, [`postings`](crate::postings) take less memory than such a map.
///
/// Buffers and threads are the same as for [`SyncmerScanner`].
#[derive(Clone)]
pub struct CanonicalSyncmerScanner(Syncmers);

common!(CanonicalSyncmerScanner, 2);

impl CanonicalSyncmerScanner {
    /// Visit `(start, key, strand)` of every hit, where key and strand are those of
    /// [`DnaKmer::canonical`].
    #[inline]
    pub fn scan<'a>(
        &mut self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, DnaKmer, Strand),
    ) {
        let select = self.0.select::<2>();
        self.0.scan.words(
            record.into(),
            select,
            #[inline(always)]
            |start, word| {
                let (key, strand) = word.canonical();
                visit(start, key, strand);
            },
        );
    }
}
