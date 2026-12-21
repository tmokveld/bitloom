use super::tile::{Tile, Word};
use super::{DnaKmer, Error, Strand, checked_k, reverse_pairs};
use crate::dna::PackedDnaView;

/// Visit every valid overlapping `(start, word)` in a packed view, in
/// increasing order. Starts are zero-based **within the view**. No decoding,
/// allocation, scratch buffer or reverse-complement work is needed.
/// A view shorter than `k` produces no calls.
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
#[inline]
pub fn scan_packed(
    view: PackedDnaView<'_>,
    k: usize,
    mut visit: impl FnMut(usize, DnaKmer),
) -> Result<(), Error> {
    let k = checked_k(k)?;
    scan::<false>(view, k, |i, bits, _| visit(i, DnaKmer { bits, k }));
    Ok(())
}

/// Visit `(start, forward, reverse_complement)` at each start of [`scan_packed`].
/// A palindrome produces one call with equal words. Both words refer to the
/// same window; positions are never reflected. No opposite plane is stored.
///
/// # Errors
/// Returns [`Error::InvalidLength`] before scanning if `k` is outside `1..=32`.
#[inline]
pub fn scan_packed_both(
    view: PackedDnaView<'_>,
    k: usize,
    mut visit: impl FnMut(usize, DnaKmer, DnaKmer),
) -> Result<(), Error> {
    let k = checked_k(k)?;
    scan::<true>(view, k, |i, bits, reverse| {
        visit(i, DnaKmer { bits, k }, DnaKmer { bits: reverse, k });
    });
    Ok(())
}

/// Visit `(start, key, strand)` at each start of [`scan_packed`]. The key and
/// strand equal [`DnaKmer::canonical`] on the forward word, including ties.
///
/// # Errors
/// Returns [`Error::InvalidLength`] before scanning if `k` is outside `1..=32`.
#[inline]
pub fn scan_packed_canonical(
    view: PackedDnaView<'_>,
    k: usize,
    mut visit: impl FnMut(usize, DnaKmer, Strand),
) -> Result<(), Error> {
    scan_packed_both(view, k, |i, word, reverse| {
        let (key, strand) = word.canonical_with(reverse.bits);
        visit(i, key, strand);
    })
}

#[inline(always)]
fn scan<const BOTH: bool>(view: PackedDnaView<'_>, k: u8, mut visit: impl FnMut(usize, u64, u64)) {
    let Some(last) = view.len().checked_sub(usize::from(k)) else {
        return;
    };
    let tile = Tile::new(k);
    let mut words = view.words().map(|(forward, valid)| Word {
        forward,
        reverse: if BOTH { reverse_pairs(forward) } else { 0 },
        valid,
    });
    let mut left = words.next().unwrap();
    for pos in (0..=last).step_by(32) {
        let right = words.next().unwrap_or_default();
        tile.visit::<BOTH>(pos, left, right, &mut visit);
        left = right;
    }
}
