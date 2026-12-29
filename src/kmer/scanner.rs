use super::{CodeScanner, DnaKmer, Error, Strand};
use crate::dna::Record;

/// Whole-record k-mer scans at a fixed k, over ASCII or packed DNA.
///
/// Call [`scan`](Self::scan) for forward words, [`scan_both`](Self::scan_both)
/// for both orientations or [`scan_canonical`](Self::scan_canonical) for
/// strand-aware keys. Each call is a new record. Positions are zero-based
/// offsets into that record. As with [`DnaKmers`](super::DnaKmers), only
/// A, C, G and T in either case are valid. A break skips exactly the
/// windows containing it. Short records produce no callbacks.
///
/// The scanner holds only k, allocates nothing and can be shared between
/// threads. The optional `simd` feature speeds up packing and extraction on
/// supported builds. Use [`DnaKmers`](super::DnaKmers) for a resumable
/// iterator and [`CodeScanner`] for bare `u64` codes, other formats or
/// blocks of words.
///
/// ```
/// use bitloom::kmer::DnaKmerScanner;
/// let scanner = DnaKmerScanner::new(3)?;
/// let mut hits = Vec::new();
/// for record in [b"AACN".as_slice(), b"ttta"] {
///     scanner.scan(record, |pos, word| hits.push((pos, word.bits())));
/// }
/// assert_eq!(hits, [(0, 1), (0, 63), (1, 60)]);
/// # Ok::<(), bitloom::kmer::Error>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct DnaKmerScanner {
    codes: CodeScanner,
}

impl DnaKmerScanner {
    /// Prepare a scanner for records of any length.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32`.
    #[inline]
    pub fn new(k: usize) -> Result<Self, Error> {
        Ok(Self {
            codes: CodeScanner::new(k)?,
        })
    }

    /// Length of every word passed to the callback.
    #[inline]
    pub fn k(&self) -> usize {
        self.codes.k()
    }

    #[inline(always)]
    fn word(&self, bits: u64) -> DnaKmer {
        DnaKmer {
            bits,
            k: self.k() as u8,
        }
    }

    /// Visit every valid `(start, word)` in increasing order, including
    /// overlapping and repeated words. Does not compute reverse complements.
    /// For a packed slice, starts are relative to the slice.
    ///
    /// ```
    /// use bitloom::{dna::PackedDna, kmer::DnaKmerScanner};
    /// let dna = PackedDna::encode(b"TACNGT");
    /// let view = dna.view().slice(1..6).unwrap();
    /// let mut hits = Vec::new();
    /// DnaKmerScanner::new(2)?.scan(view, |i, w| hits.push((i, w.bits())));
    /// assert_eq!(hits, [(0, 1), (3, 11)]);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline(always)]
    pub fn scan<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, DnaKmer)) {
        self.codes.scan(
            record,
            #[inline(always)]
            |pos, bits| visit(pos, self.word(bits)),
        );
    }

    /// Visit `(start, key, strand)` in the same order as [`scan`](Self::scan).
    /// The key and strand equal [`DnaKmer::canonical`] on the forward word.
    ///
    /// ```
    /// use bitloom::kmer::{DnaKmerScanner, Strand};
    /// let scanner = DnaKmerScanner::new(2)?;
    /// let mut hits = Vec::new();
    /// scanner.scan_canonical(b"acNgtAT", |i, key, strand| {
    ///     hits.push((i, key.bits(), strand));
    /// });
    /// assert_eq!(hits, [(0, 1, Strand::Forward), (3, 1, Strand::Reverse),
    ///                   (4, 12, Strand::Tie), (5, 3, Strand::Tie)]);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline(always)]
    pub fn scan_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, DnaKmer, Strand),
    ) {
        self.codes.scan_canonical(
            record,
            #[inline(always)]
            |pos, bits, strand| {
                visit(pos, self.word(bits), strand);
            },
        );
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows as
    /// [`scan`](Self::scan). Both orientations have the same start in the
    /// input. A palindrome produces one call with equal words.
    #[inline(always)]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, DnaKmer, DnaKmer),
    ) {
        self.codes.scan_both(
            record,
            #[inline(always)]
            |pos, forward, reverse| {
                visit(pos, self.word(forward), self.word(reverse));
            },
        );
    }
}
