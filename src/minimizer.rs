//! Minimizers: from each window of consecutive k-mers, the one that comes first
//! in a random order.
//!
//! Every window of `w` consecutive k-mers selects its k-mer with the smallest
//! hash. Two records that share `k + w - 1` bases therefore select a common k-mer,
//! while only about 2 in every `w + 1` k-mers are selected at all. Use
//! [`MinimizerScanner`] for records in a known orientation and
//! [`CanonicalMinimizerScanner`] if they can come from either strand.
//!
//! ```
//! use bitloom::minimizer::MinimizerScanner;
//! let mut hits = Vec::new();
//! MinimizerScanner::new(5, 7)?.scan(b"ACGTGCTCAGAGACTCAGAGGA", |start, word| {
//!     hits.push((start, word.to_string()));
//! });
//! let words = [(2, "GTGCT"), (9, "GAGAC"), (15, "CAGAG"), (17, "GAGGA")];
//! assert_eq!(hits, words.map(|(start, word)| (start, word.into())));
//! # Ok::<(), bitloom::minimizer::Error>(())
//! ```
//!
//! # Hits
//!
//! Hits come in the order of their windows. A k-mer that several windows in a row
//! select is one hit. A window with a break selects nothing. Neither does a record
//! with fewer than `k + w - 1` bases, or a part of one between breaks.
//!
//! Every window decides by itself, also between equal k-mers. So in a tandem repeat
//! that is longer than a window, with a unit of up to `w` bases, at least one k-mer
//! per unit is selected. In a run of one base every window selects another k-mer.
//!
//! # Fewer k-mers
//!
//! With `modulo` instead of `new`, scanners select fewer k-mers from the same windows,
//! if `k` is at least `w + 5`. All else on this page stays the same, so two records that
//! share `k + w - 1` bases still select a common k-mer.
//!
//! ```
//! use bitloom::minimizer::MinimizerScanner;
//! let read = b"GATTACACATTAGCCGTATCGGATCCTTGACAGTACGGTTAACCGATCGTAGCTAGGCTTAACGGCAT";
//! let mut out = Vec::new();
//! let starts = MinimizerScanner::new(31, 11)?.append_positions(read, &mut out)?;
//! assert_eq!(starts, [0, 3, 12, 13, 17, 19, 21, 24, 29]);
//! let starts = MinimizerScanner::modulo(31, 11)?.append_positions(read, &mut out)?;
//! assert_eq!(starts, [6, 17, 23, 31, 32]);
//! assert_eq!(out.len(), 14);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! These are the mod-minimizers of [Groot Koerkamp and Pibiri][paper]. A k-mer is not
//! ranked by its own hash but by the smallest one of its parts. The parts have `t` bases
//! and start at 0, `w`, `2 * w` and so on up to `k - t`, with
//!
//! ```text
//! t = 5 + (k - 5) modulo w    or t = k if k is below 5
//! ```
//!
//! On random DNA about `m + 2` in every `(m + 1) * w + 1` k-mers are selected if there are
//! `m + 1` parts. With `k` below `w + 5` there is one, the whole k-mer, and the hits are
//! those of `new`. The smaller `w` is, the more parts there are and the longer a scan
//! takes.
//!
//! A larger `w` selects fewer k-mers too, with any `k`, but promises less.
//!
//! [paper]: https://doi.org/10.4230/LIPIcs.WABI.2024.11
//!
//! # Order
//!
//! The hash takes the code of a k-mer, or of one of its parts, in the native format,
//! [`AcgtMsb`](crate::format::AcgtMsb), in two halves of 32 bits. For canonical
//! k-mers each half is the smaller one of these bases and their reverse complement.
//!
//! ```text
//! hash = (((low ^ 0x5bd1e995) * 0x9e3779b1) ^ high) * 0x85ebca77    modulo 2^32
//! ```
//!
//! Only its upper 16 bits count, so different k-mers can have equal ranks. The
//! scanners document how they settle ties. All of this is part of the interface,
//! since another order selects other k-mers. The two scanners do not select the same
//! k-mers, and neither do `new` and `modulo`. Use one of them, with the same `k` and `w`,
//! for everything that is compared.
//!
//! The halves of a canonical k-mer can come from different strands. To compute its
//! hash from a key takes the reverse complement of the key as well.

use crate::dna::Record;
use crate::kmer::{DnaKmer, Strand};
pub use crate::select::RecordTooLong;
use crate::select::{MAX_W, Scan, Selector, Shape};
use core::fmt;

#[cfg(test)]
pub(crate) mod tests;

/// A length or window that a scanner does not support.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The length of the k-mers is outside `1..=32`.
    InvalidLength { k: usize },
    /// The number of k-mers per window is outside `1..=256`.
    InvalidWindow { w: usize },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength { k } => write!(f, "DNA k-mer length {k} is outside 1..=32"),
            Self::InvalidWindow { w } => {
                write!(f, "window of {w} k-mers is outside 1..={MAX_W}")
            }
        }
    }
}

impl core::error::Error for Error {}

/// Check the lengths without allocating a scanner.
pub(crate) fn validate(k: usize, w: usize) -> Result<(), Error> {
    if !(1..=DnaKmer::MAX_K).contains(&k) {
        return Err(Error::InvalidLength { k });
    }
    if !(1..=MAX_W).contains(&w) {
        return Err(Error::InvalidWindow { w });
    }
    Ok(())
}

fn checked(k: usize, w: usize, part: fn(usize, usize) -> usize) -> Result<Scan, Error> {
    validate(k, w)?;
    let t = part(k, w);
    Ok(Scan::new(Shape { t, k, w }, k))
}

/// All of them.
fn whole(k: usize, _: usize) -> usize {
    k
}

/// The fewest from [`LEAST`] on that make up `k` with a multiple of `w`.
fn modulo(k: usize, w: usize) -> usize {
    // A window of one k-mer selects it whatever its rank, and this one is faster.
    if k < LEAST || w == 1 {
        k
    } else {
        LEAST + (k - LEAST) % w
    }
}

/// Fewest bases to hash. Fewer are often equal within a window, above all in real DNA.
const LEAST: usize = 5;

macro_rules! common {
    ($name:ident, $select:expr) => {
        /// A scanner with the same `k` and `w` and buffers of its own.
        impl Clone for $name {
            fn clone(&self) -> Self {
                Self(self.0.clone())
            }
        }

        impl fmt::Debug for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.debug_struct(stringify!($name))
                    .field("k", &self.k())
                    .field("w", &self.w())
                    .field("t", &self.0.shape.t)
                    .finish_non_exhaustive()
            }
        }

        impl $name {
            /// Number of bases in each k-mer.
            pub fn k(&self) -> usize {
                self.0.shape.k
            }

            /// Number of k-mers in each window.
            pub fn w(&self) -> usize {
                self.0.shape.w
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
                self.0.append_positions(record.into(), $select, out)
            }
        }
    };
}

/// Selects minimizers of one strand.
///
/// Among k-mers of equal rank the leftmost counts, so the starts of hits always
/// increase. See the [module](self) for the order and for what is a hit.
///
/// The scanner reuses about 100 kB of buffers from record to record. Give each
/// thread a clone. The `simd` feature makes scans faster and does not change the
/// hits.
pub struct MinimizerScanner(Scan);

common!(MinimizerScanner, Selector::forward);

impl MinimizerScanner {
    /// Prepare to select from windows of `w` consecutive k-mers.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32` and
    /// [`Error::InvalidWindow`] if `w` is outside `1..=256`.
    pub fn new(k: usize, w: usize) -> Result<Self, Error> {
        checked(k, w, whole).map(Self)
    }

    /// Prepare to select from the same windows as [`new`](Self::new), but fewer k-mers if
    /// `k` is at least `w + 5`. See [the module](self#fewer-k-mers).
    ///
    /// # Errors
    /// Returns the errors of [`new`](Self::new).
    pub fn modulo(k: usize, w: usize) -> Result<Self, Error> {
        checked(k, w, modulo).map(Self)
    }

    /// Visit `(start, word)` of every hit.
    #[inline]
    pub fn scan<'a>(&mut self, record: impl Into<Record<'a>>, visit: impl FnMut(usize, DnaKmer)) {
        self.0.words(record.into(), Selector::forward, visit);
    }
}

/// Selects minimizers that do not depend on the strand.
///
/// A record and its reverse complement give the same keys, at mirrored starts and in
/// the opposite order. Among k-mers of equal rank the leftmost counts if more than
/// half of the bases of the window are G or T, and the rightmost if fewer are. If it
/// is exactly half, the leftmost counts unless the window comes after its reverse
/// complement in alphabetical order. Only an even `k + w - 1` allows that. An odd one
/// is slightly faster.
///
/// A window that is its own reverse complement, such as `ATATAT`, looks the same from
/// both strands. The key it selects is the same too, but its start need not be
/// mirrored, and the key can come a different number of times in a row.
///
/// **Starts can go back, and a start can come again.** Both need k-mers of equal
/// rank and are rare outside of repeats. Sort the starts and remove duplicates if
/// they have to be distinct.
///
/// ```
/// use bitloom::minimizer::CanonicalMinimizerScanner;
/// let mut out = Vec::new();
/// let starts = CanonicalMinimizerScanner::new(3, 3)?.append_positions(b"AGCGCGG", &mut out)?;
/// assert_eq!(starts, [2, 1, 2]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// An index finds a sequence on either strand:
///
/// ```
/// use bitloom::{hash::Mix, minimizer::CanonicalMinimizerScanner};
/// use std::collections::HashMap;
/// let mut scanner = CanonicalMinimizerScanner::new(5, 7)?;
/// let mut index: HashMap<_, Vec<_>, _> = HashMap::with_hasher(Mix);
/// // The second record is the reverse complement of the first.
/// let records = ["ACGTGCTCAGAGACTCAGAGGA", "TCCTCTGAGTCTCTGAGCACGT"];
/// for (id, record) in records.into_iter().enumerate() {
///     scanner.scan(record, |start, key, strand| {
///         index.entry(key).or_default().push((id, start, strand));
///     });
/// }
/// assert_eq!(index.len(), 4);
/// assert!(index.values().all(|hits| hits.len() == 2 && hits[0].0 != hits[1].0));
/// # Ok::<(), bitloom::minimizer::Error>(())
/// ```
///
/// With many seeds, [`postings`](crate::postings) take less memory than such a map.
///
/// Buffers and threads are the same as for [`MinimizerScanner`].
pub struct CanonicalMinimizerScanner(Scan);

common!(CanonicalMinimizerScanner, Selector::canonical);

impl CanonicalMinimizerScanner {
    /// Prepare to select from windows of `w` consecutive k-mers.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32` and
    /// [`Error::InvalidWindow`] if `w` is outside `1..=256`.
    pub fn new(k: usize, w: usize) -> Result<Self, Error> {
        checked(k, w, whole).map(Self)
    }

    /// Prepare to select from the same windows as [`new`](Self::new), but fewer k-mers if
    /// `k` is at least `w + 5`. See [the module](self#fewer-k-mers).
    ///
    /// # Errors
    /// Returns the errors of [`new`](Self::new).
    pub fn modulo(k: usize, w: usize) -> Result<Self, Error> {
        checked(k, w, modulo).map(Self)
    }

    /// Visit `(start, key, strand)` of every hit, where key and strand are those of
    /// [`DnaKmer::canonical`].
    #[inline]
    pub fn scan<'a>(
        &mut self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, DnaKmer, Strand),
    ) {
        self.0.words(
            record.into(),
            Selector::canonical,
            #[inline(always)]
            |start, word| {
                let (key, strand) = word.canonical();
                visit(start, key, strand);
            },
        );
    }
}
