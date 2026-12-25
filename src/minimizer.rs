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
//! # Order
//!
//! The hash takes the code of a k-mer in the native format,
//! [`AcgtMsb`](crate::format::AcgtMsb), in two halves of 32 bits. For canonical
//! k-mers each half is the smaller one of the k-mer and its reverse complement.
//!
//! ```text
//! hash = (((low ^ 0x5bd1e995) * 0x9e3779b1) ^ high) * 0x85ebca77    modulo 2^32
//! ```
//!
//! Only its upper 16 bits count, so different k-mers can have equal ranks. The
//! scanners document how they settle ties. All of this is part of the interface,
//! since another order selects other k-mers. The two scanners do not select the same
//! k-mers. Use one of them, with the same `k` and `w`, for everything that is
//! compared.
//!
//! The halves of a canonical k-mer can come from different strands. To compute its
//! hash from a key takes the reverse complement of the key as well.

use crate::dna::{PackedDna, PackedDnaView, Record};
use crate::kmer::{DnaKmer, Strand};
use core::fmt;

mod lanes;
#[cfg(not(feature = "simd"))]
mod portable;
#[cfg(feature = "simd")]
mod simd;
mod single;
#[cfg(test)]
mod tests;

use lanes::{CHUNK, MAX_W, Selector};

/// A length or window that a scanner does not support.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The length of the k-mers is outside `1..=32`.
    InvalidLength { k: usize },
    /// The number of k-mers per window is outside `1..=256`.
    InvalidWindow { w: usize },
    /// The `k + w - 1` bases of a window are an even number, which canonical
    /// k-mers do not allow.
    EvenWindow { k: usize, w: usize },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength { k } => write!(f, "DNA k-mer length {k} is outside 1..=32"),
            Self::InvalidWindow { w } => {
                write!(f, "window of {w} k-mers is outside 1..={MAX_W}")
            }
            Self::EvenWindow { k, w } => write!(
                f,
                "windows of {w} k-mers of length {k} have an even number of bases, \
                 canonical minimizers need an odd one"
            ),
        }
    }
}

impl core::error::Error for Error {}

type Select = fn(&mut Selector, PackedDnaView<'_>, usize, usize, usize);

/// What both scanners share.
struct Scan {
    k: usize,
    w: usize,
    selector: Selector,
    /// A chunk of an ASCII record.
    packed: PackedDna,
}

impl Scan {
    fn new(k: usize, w: usize) -> Result<Self, Error> {
        if !(1..=DnaKmer::MAX_K).contains(&k) {
            return Err(Error::InvalidLength { k });
        }
        if !(1..=MAX_W).contains(&w) {
            return Err(Error::InvalidWindow { w });
        }
        Ok(Self {
            k,
            w,
            selector: Selector::new(),
            packed: PackedDna::default(),
        })
    }

    /// Visit `(bases, first, starts)` for every part of the record. The starts are
    /// relative to `bases`, which begin at `first`. Add `base` to each.
    #[inline(always)]
    fn chunks(
        &mut self,
        record: Record<'_>,
        select: Select,
        mut visit: impl FnMut(PackedDnaView<'_>, usize, usize, &[u16]),
    ) {
        let span = self.k + self.w - 1;
        let windows = (record.len() + 1).saturating_sub(span);
        // One past the last start.
        let mut next = 0usize;
        let mut first = 0;
        while first < windows {
            let count = (windows - first).min(CHUNK);
            let range = first..first + count + span - 1;
            let bases = match record {
                Record::Ascii(text) => {
                    self.packed.repack(&text[range]);
                    self.packed.view()
                }
                Record::Trusted(text) => {
                    self.packed.repack_trusted(&text[range]);
                    self.packed.view()
                }
                Record::Packed(view) => view.slice(range).expect("the range is in the record"),
            };
            select(
                &mut self.selector,
                bases,
                self.k,
                self.w,
                next.saturating_sub(first),
            );
            for (base, starts) in self.selector.starts() {
                visit(bases, first, base, starts);
                if let Some(x) = starts.last() {
                    next = (first + 1).wrapping_add(base).wrapping_add(usize::from(*x));
                }
            }
            first += count;
        }
    }

    /// Visit every selected k-mer.
    #[inline(always)]
    fn words(&mut self, record: Record<'_>, select: Select, mut visit: impl FnMut(usize, DnaKmer)) {
        let k = self.k;
        self.chunks(
            record,
            select,
            #[inline(always)]
            |bases, first, base, starts| {
                for x in starts {
                    let at = base.wrapping_add(usize::from(*x));
                    visit(first + at, bases.word(at, k));
                }
            },
        );
    }

    #[inline(never)]
    fn positions(&mut self, record: Record<'_>, select: Select, out: &mut Vec<u32>) {
        u32::try_from(record.len())
            .expect("a record with u32 positions has at most u32::MAX bases");
        self.chunks(record, select, |_, first, base, starts| {
            let base = first.wrapping_add(base) as u32;
            out.extend(starts.iter().map(|x| base.wrapping_add(u32::from(*x))));
        });
    }
}

macro_rules! common {
    ($name:ident, $select:expr) => {
        /// A scanner with the same `k` and `w` and buffers of its own.
        impl Clone for $name {
            fn clone(&self) -> Self {
                Self(Scan::new(self.0.k, self.0.w).expect("both were checked"))
            }
        }

        impl fmt::Debug for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.debug_struct(stringify!($name))
                    .field("k", &self.0.k)
                    .field("w", &self.0.w)
                    .finish_non_exhaustive()
            }
        }

        impl $name {
            /// Number of bases in each k-mer.
            pub fn k(&self) -> usize {
                self.0.k
            }

            /// Number of k-mers in each window.
            pub fn w(&self) -> usize {
                self.0.w
            }

            /// Append the start of every hit to `out`. This is faster than
            /// [`scan`](Self::scan) if the starts are all that is needed.
            ///
            /// # Panics
            /// Panics before the first hit if the record has more than
            /// [`u32::MAX`] bases.
            pub fn positions<'a>(&mut self, record: impl Into<Record<'a>>, out: &mut Vec<u32>) {
                self.0.positions(record.into(), $select, out);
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
        Scan::new(k, w).map(Self)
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
/// half of the bases of the window are G or T, otherwise the rightmost. An odd number
/// of bases rules out a draw, so `k + w` has to be even.
///
/// **Starts can go back, and a start can come again.** Both need k-mers of equal
/// rank and are rare outside of repeats. Sort the starts and remove duplicates if
/// they have to be distinct.
///
/// ```
/// use bitloom::minimizer::CanonicalMinimizerScanner;
/// let mut starts = Vec::new();
/// CanonicalMinimizerScanner::new(3, 3)?.positions(b"AGCGCGG", &mut starts);
/// assert_eq!(starts, [2, 1, 2]);
/// # Ok::<(), bitloom::minimizer::Error>(())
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
/// Buffers and threads are the same as for [`MinimizerScanner`].
pub struct CanonicalMinimizerScanner(Scan);

common!(CanonicalMinimizerScanner, Selector::canonical);

impl CanonicalMinimizerScanner {
    /// Prepare to select from windows of `w` consecutive k-mers.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32`,
    /// [`Error::InvalidWindow`] if `w` is outside `1..=256` and otherwise
    /// [`Error::EvenWindow`] if `k + w` is odd.
    ///
    /// ```
    /// use bitloom::minimizer::{CanonicalMinimizerScanner, Error};
    /// assert!(CanonicalMinimizerScanner::new(15, 11).is_ok());
    /// let error = CanonicalMinimizerScanner::new(15, 10).unwrap_err();
    /// assert_eq!(error, Error::EvenWindow { k: 15, w: 10 });
    /// ```
    pub fn new(k: usize, w: usize) -> Result<Self, Error> {
        let scan = Scan::new(k, w)?;
        if !(k + w).is_multiple_of(2) {
            return Err(Error::EvenWindow { k, w });
        }
        Ok(Self(scan))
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
