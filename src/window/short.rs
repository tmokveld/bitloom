//! Short records, tile by tile.
//!
//! A buffer for many tiles would cost more to set up than these scans take.
//! Here the 64 bases of a tile are one integer. Shifted once for k, so that
//! windows end where a byte does, they need shifts that do not depend on k.
//! One loop then serves all k.

use super::{STARTS, ascending, low, runs};
use crate::dna::{PackedDnaView, Record, pack, pack_tail};
use crate::format::{Encoding, Format};

/// Most starts of a short record. Above about this many, the loops over
/// whole chunks make up for their buffer.
pub(crate) const SHORT: usize = 5 * STARTS;

/// The windows of k bases at 32 starts on each strand. As for a
/// [`super::Tile`], each of `COPIES` serves as many starts of every four as
/// the windows leave room for.
#[derive(Clone, Copy)]
pub(crate) struct Aligned<const COPIES: usize, const STRANDS: usize> {
    /// Digits as little-endian bytes, to load a word from any of them.
    strands: [[[u8; 16]; COPIES]; STRANDS],
    mask: u64,
}

impl<const COPIES: usize, const STRANDS: usize> Aligned<COPIES, STRANDS> {
    /// Starts per copy and load.
    const GROUP: usize = 4 / COPIES;

    #[inline(always)]
    fn new<F: Format>(digits: u128, k: usize) -> Self {
        let mut strands = [[[0; 16]; COPIES]; STRANDS];
        for (copies, reverse) in strands.iter_mut().zip([false, true]) {
            // Complement while the digits are native, where it is a NOT.
            let digits = if reverse { !digits } else { digits };
            let digits = match F::ENCODING {
                Encoding::Acgt => digits,
                Encoding::Actg => digits ^ (digits >> 1 & (u128::MAX / 3)),
            };
            if ascending::<F>(reverse) {
                // The first base low, and the first window of a group.
                let bits = digits.reverse_bits();
                let digits = (bits & (u128::MAX / 3)) << 1 | (bits >> 1 & (u128::MAX / 3));
                for (p, out) in copies.iter_mut().enumerate() {
                    *out = (digits >> (2 * Self::GROUP * p)).to_le_bytes();
                }
            } else {
                // The last base low of the last window of a group.
                for (p, out) in copies.iter_mut().enumerate() {
                    let end = k + Self::GROUP * p + Self::GROUP - 1;
                    let digits = if end <= 32 {
                        digits >> (64 - 2 * end)
                    } else {
                        digits << (2 * end - 64)
                    };
                    *out = digits.to_le_bytes();
                }
            }
        }
        let mask = u64::MAX >> (64 - 2 * k);
        Self { strands, mask }
    }

    /// The codes at the starts `4 * row..`, for `row < 8`.
    #[inline(always)]
    pub(crate) fn row<F: Format>(&self, row: usize) -> [[u64; STRANDS]; 4] {
        let mut codes = [[0; STRANDS]; 4];
        #[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
        if STRANDS == 1 && COPIES == 2 {
            // Two codes at a time from the same load.
            let up = ascending::<F>(false);
            for i in 0..2 {
                let bytes = &self.strands[0][2 * i / Self::GROUP][if up { row } else { 8 - row }..];
                let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
                let first = 2 * i % Self::GROUP;
                let shifts = if up {
                    [first, first + 1]
                } else {
                    [Self::GROUP - 1 - first, Self::GROUP - 2 - first]
                };
                let pair = |x: [u64; 2]| wide::u64x2::from_array(x);
                let shifts = pair(shifts.map(|x| 2 * x as u64));
                let both = (pair([word, word]) >> shifts & pair([self.mask, self.mask])).to_array();
                codes[2 * i][0] = both[0];
                codes[2 * i + 1][0] = both[1];
            }
            return codes;
        }
        let mut strand = 0;
        while strand < STRANDS {
            let up = ascending::<F>(strand == 1);
            let mut j = 0;
            while j < 4 {
                let (p, i) = (j / Self::GROUP, j % Self::GROUP);
                let bytes = &self.strands[strand][p][if up { row } else { 8 - row }..];
                let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
                let above = if up { i } else { Self::GROUP - 1 - i };
                codes[j][strand] = word >> (2 * above) & self.mask;
                j += 1;
            }
            strand += 1;
        }
        codes
    }
}

/// The same as [`super::tiles`] from tile `from` on. For few tiles, such as
/// those of a record with at most [`SHORT`] starts.
#[inline(always)]
pub(crate) fn short<F: Format, const COPIES: usize, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    from: usize,
    mut visit: impl FnMut(usize, u32, Aligned<COPIES, STRANDS>),
) {
    let starts = (record.len() + 1).saturating_sub(k);
    let clean = record.is_clean();
    let mut here = word(record, from);
    for i in from..starts.div_ceil(STARTS) {
        let next = word(record, i + 1);
        let mut live = low(starts - STARTS * i) as u32;
        if !clean {
            live &= runs(u64::from(here.1) | u64::from(next.1) << 32, k);
        }
        if live != 0 {
            let digits = u128::from(here.0) << 64 | u128::from(next.0);
            visit(STARTS * i, live, Aligned::new::<F>(digits, k));
        }
        here = next;
    }
}

/// Bases `32 * i..` in the native form with one flag each. Those past the
/// end have a clear flag, unless the record is clean, and any digit.
#[inline(always)]
fn word(record: Record<'_>, i: usize) -> (u64, u32) {
    match record {
        Record::Ascii(text) | Record::Trusted(text) => {
            let (blocks, tail) = text.as_chunks();
            match blocks.get(i) {
                Some(block) => pack(block),
                None if i == blocks.len() && !tail.is_empty() => pack_tail(tail, text.last_chunk()),
                None => (0, 0),
            }
        }
        Record::Packed(view) => packed(view, i),
    }
}

#[inline(always)]
fn packed(view: PackedDnaView<'_>, i: usize) -> (u64, u32) {
    let (payload, validity, dp, dv) = view.planes();
    let at = dp / 8 + 8 * i;
    let mut digits = eight(payload, at);
    if !dp.is_multiple_of(8) {
        let next = payload.get(at + 8).copied().unwrap_or(0);
        digits = digits << (dp % 8) | u64::from(next) >> (8 - dp % 8);
    }
    if validity.is_empty() {
        return (digits, 0);
    }
    let at = dv + 32 * i;
    let flags = eight(validity, at / 8).swap_bytes() >> (at % 8);
    let left = view.len().saturating_sub(32 * i);
    (digits, (flags & low(left)) as u32)
}

/// Eight bytes, big-endian, with zeros past the end.
#[inline(always)]
pub(super) fn eight(bytes: &[u8], at: usize) -> u64 {
    let Some(rest) = bytes.get(at..) else {
        return 0;
    };
    if let Some(full) = rest.first_chunk() {
        return u64::from_be_bytes(*full);
    }
    if rest.is_empty() {
        return 0;
    }
    let missing = 8 * (8 - rest.len());
    if let Some(last) = bytes.last_chunk() {
        // This overlaps bytes before `at`, which the shift drops.
        return u64::from_be_bytes(*last) << missing;
    }
    let mut word = 0;
    for &byte in rest {
        word = word << 8 | u64::from(byte);
    }
    word << missing
}
