use super::{DnaKmer, DnaKmers, Error, Strand, checked_k};
use core::fmt;

#[cfg(feature = "simd")]
mod simd;

/// Reusable, allocation-free scanner for whole DNA records at a fixed k.
///
/// Call [`scan`](Self::scan) for forward words, [`scan_both`](Self::scan_both)
/// for both orientations or [`scan_canonical`](Self::scan_canonical) for
/// strand-aware keys. Each call starts a new record. Positions are
/// zero-based byte offsets into that record. As with [`DnaKmers`], only
/// ASCII A, C, G and T (either case) are valid. A break skips exactly the
/// windows containing it. Short records produce no callbacks.
///
/// The optional `simd` feature enables block processing on supported builds
/// and adds about 2.5 KiB of inline scratch. Reuse one scanner per worker.
/// The default build and short inputs use the scalar fold. Use [`DnaKmers`]
/// instead for a small, resumable iterator.
///
/// ```
/// use bitloom::kmer::DnaKmerScanner;
/// let mut scanner = DnaKmerScanner::new(3)?;
/// let mut hits = Vec::new();
/// for record in [b"AACN".as_slice(), b"ttta"] {
///     scanner.scan(record, |pos, word| hits.push((pos, word.bits())));
/// }
/// assert_eq!(hits, [(0, 1), (0, 63), (1, 60)]);
/// # Ok::<(), bitloom::kmer::Error>(())
/// ```
pub struct DnaKmerScanner {
    k: u8,
    #[cfg(feature = "simd")]
    scratch: simd::Scratch,
}

impl fmt::Debug for DnaKmerScanner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("DnaKmerScanner")
            .field("k", &self.k)
            .finish_non_exhaustive()
    }
}

impl DnaKmerScanner {
    /// Prepare a scanner for records of any length.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32`.
    pub fn new(k: usize) -> Result<Self, Error> {
        Ok(Self {
            k: checked_k(k)?,
            #[cfg(feature = "simd")]
            scratch: simd::Scratch::EMPTY,
        })
    }

    /// Length of every word passed to the callback.
    pub fn k(&self) -> usize {
        self.k as usize
    }

    /// Visit every valid `(start, word)` in increasing order, including
    /// overlapping and repeated words. Does not compute reverse complements.
    #[inline]
    pub fn scan(&mut self, record: &[u8], mut visit: impl FnMut(usize, DnaKmer)) {
        let k = self.k;
        #[cfg(feature = "simd")]
        if simd::use_blocks(record.len()) {
            self.scratch.scan::<false>(record, k, |pos, bits, _| {
                visit(pos, DnaKmer { bits, k });
            });
            return;
        }
        DnaKmers::with_k(record, k).for_each(|(pos, word)| visit(pos, word));
    }

    /// Visit `(start, key, strand)` in the same order as [`scan`](Self::scan).
    /// The key and strand equal [`DnaKmer::canonical`] on the forward word.
    ///
    /// ```
    /// use bitloom::kmer::{DnaKmerScanner, Strand};
    /// let mut scanner = DnaKmerScanner::new(2)?;
    /// let mut hits = Vec::new();
    /// scanner.scan_canonical(b"acNgtAT", |i, key, strand| {
    ///     hits.push((i, key.bits(), strand));
    /// });
    /// assert_eq!(hits, [(0, 1, Strand::Forward), (3, 1, Strand::Reverse),
    ///                   (4, 12, Strand::Palindrome), (5, 3, Strand::Palindrome)]);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline]
    pub fn scan_canonical(&mut self, record: &[u8], mut visit: impl FnMut(usize, DnaKmer, Strand)) {
        self.scan_both(record, |pos, word, reverse| {
            let (key, strand) = word.canonical_with(reverse.bits);
            visit(pos, key, strand);
        });
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows as
    /// [`scan`](Self::scan). Both orientations have the same start in the
    /// input. A palindrome produces one call with equal words.
    #[inline]
    pub fn scan_both(&mut self, record: &[u8], mut visit: impl FnMut(usize, DnaKmer, DnaKmer)) {
        let k = self.k;
        #[cfg(feature = "simd")]
        if simd::use_blocks(record.len()) {
            self.scratch.scan::<true>(record, k, |pos, bits, reverse| {
                visit(pos, DnaKmer { bits, k }, DnaKmer { bits: reverse, k });
            });
            return;
        }
        DnaKmers::with_k(record, k).for_each(|(pos, word)| {
            visit(pos, word, word.reverse_complement());
        });
    }
}
