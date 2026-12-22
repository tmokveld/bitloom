//! Short records, tile by tile from registers.
//!
//! A buffer would cost more to set up than these scans take. Here 64 bases
//! are one integer, aligned once per tile for k. The code at each start is
//! then at a position that does not depend on k, so one loop serves all.

use super::{STARTS, ascending, low, runs};
use crate::dna::{PackedDnaView, Record, pack, pack_tail};
use crate::format::{Encoding, Format};

/// Most starts of a short record. Above about this many, the loops for each
/// k make up for their buffer.
pub(crate) const SHORT: usize = 5 * STARTS;

/// The windows of k bases at 32 starts on each strand.
#[derive(Clone, Copy)]
pub(crate) struct Aligned<const STRANDS: usize> {
    strands: [u128; STRANDS],
    mask: u64,
}

impl<const STRANDS: usize> Aligned<STRANDS> {
    #[inline(always)]
    fn new<F: Format>(digits: u128, k: usize) -> Self {
        let mut strands = [0; STRANDS];
        for (out, reverse) in strands.iter_mut().zip([false, true]) {
            // Complement while the digits are native, where it is a NOT.
            let digits = if reverse { !digits } else { digits };
            let digits = match F::ENCODING {
                Encoding::Acgt => digits,
                Encoding::Actg => digits ^ (digits >> 1 & (u128::MAX / 3)),
            };
            *out = if ascending::<F>(reverse) {
                // The first base low.
                let bits = digits.reverse_bits();
                (bits & (u128::MAX / 3)) << 1 | (bits >> 1 & (u128::MAX / 3))
            } else {
                // The last base of the window at start 32 low.
                digits >> (64 - 2 * k)
            };
        }
        let mask = u64::MAX >> (64 - 2 * k);
        Self { strands, mask }
    }

    /// The codes at the starts `4 * row..`. As for a [`super::Tile`], each
    /// of `WORDS` words serves as many of them as the windows leave room for.
    #[inline(always)]
    pub(crate) fn row<F: Format, const WORDS: usize>(&self, row: usize) -> [[u64; STRANDS]; 4] {
        let group = 4 / WORDS;
        let mut codes = [[0; STRANDS]; 4];
        let mut strand = 0;
        while strand < STRANDS {
            let digits = self.strands[strand];
            let mut j = 0;
            while j < 4 {
                // The window in the low digits, and the distance to this one.
                let (first, last) = (j / group * group, j / group * group + group - 1);
                let (low, above) = if ascending::<F>(strand == 1) {
                    (digits >> (2 * (4 * row + first)), j - first)
                } else {
                    (digits >> (64 - 2 * (4 * row + last)), last - j)
                };
                codes[j][strand] = low as u64 >> (2 * above) & self.mask;
                j += 1;
            }
            strand += 1;
        }
        codes
    }
}

/// The same as [`super::tiles`], for a record with at most [`SHORT`] starts.
#[inline(always)]
pub(crate) fn short<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    mut visit: impl FnMut(usize, u32, Aligned<STRANDS>),
) {
    let starts = (record.len() + 1).saturating_sub(k);
    let clean = record.is_clean();
    let mut here = word(record, 0);
    for i in 0..starts.div_ceil(STARTS) {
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
fn eight(bytes: &[u8], at: usize) -> u64 {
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
