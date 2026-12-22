use super::{DnaKmer, DnaKmerScanner, Error, Strand};
use crate::dna::PackedDnaView;

/// Visit every valid overlapping `(start, word)` in a packed view, in
/// increasing order. Starts are zero-based **within the view**. No decoding,
/// allocation or reverse-complement work is needed. A view shorter than `k`
/// produces no calls. This is [`DnaKmerScanner::scan`] for a single record.
///
/// # Errors
/// Returns [`Error::InvalidLength`] before scanning if `k` is outside `1..=32`.
///
/// ```
/// use bitloom::{dna::PackedDna, kmer::scan_packed};
/// let dna = PackedDna::encode(b"TACNGT");
/// let mut hits = Vec::new();
/// scan_packed(dna.view().slice(1..6).unwrap(), 2, |i, w| hits.push((i, w.bits())))?;
/// assert_eq!(hits, [(0, 1), (3, 11)]);
/// # Ok::<(), bitloom::kmer::Error>(())
/// ```
#[inline(always)]
pub fn scan_packed(
    view: PackedDnaView<'_>,
    k: usize,
    visit: impl FnMut(usize, DnaKmer),
) -> Result<(), Error> {
    DnaKmerScanner::new(k)?.scan(view, visit);
    Ok(())
}

/// Visit `(start, forward, reverse_complement)` at each start of [`scan_packed`].
/// A palindrome produces one call with equal words. Both words refer to the
/// same window; positions are never reflected. No opposite plane is stored.
///
/// # Errors
/// Returns [`Error::InvalidLength`] before scanning if `k` is outside `1..=32`.
#[inline(always)]
pub fn scan_packed_both(
    view: PackedDnaView<'_>,
    k: usize,
    visit: impl FnMut(usize, DnaKmer, DnaKmer),
) -> Result<(), Error> {
    DnaKmerScanner::new(k)?.scan_both(view, visit);
    Ok(())
}

/// Visit `(start, key, strand)` at each start of [`scan_packed`]. The key and
/// strand equal [`DnaKmer::canonical`] on the forward word, including ties.
///
/// # Errors
/// Returns [`Error::InvalidLength`] before scanning if `k` is outside `1..=32`.
#[inline(always)]
pub fn scan_packed_canonical(
    view: PackedDnaView<'_>,
    k: usize,
    visit: impl FnMut(usize, DnaKmer, Strand),
) -> Result<(), Error> {
    DnaKmerScanner::new(k)?.scan_canonical(view, visit);
    Ok(())
}
