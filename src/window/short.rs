//! Records with few starts, where filling a chunk would cost more than the
//! scan.
use super::{Tile, low};
use crate::dna::{Record, pack_short};
use crate::format::{Format, lsb, recode, reverse_pairs};

/// Up to 64 bases in two words, first base high, with one flag per base.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Short {
    digits: u128,
    flags: u64,
}

// The first sixteen bytes, high byte first, with zeros past the end. Reads
// a short slice as two overlapping parts.
#[inline(always)]
fn head(bytes: &[u8]) -> u128 {
    if let Some(all) = bytes.first_chunk() {
        return u128::from_be_bytes(*all);
    }
    let gap = 128 - 8 * bytes.len() as u32;
    if let (Some(first), Some(last)) = (bytes.first_chunk(), bytes.last_chunk()) {
        let (first, last) = (u64::from_be_bytes(*first), u64::from_be_bytes(*last));
        return u128::from(first) << 64 | u128::from(last) << gap;
    }
    bytes.iter().fold(0, |word, b| word << 8 | u128::from(*b)) << (gap % 128)
}

impl Short {
    /// Load a record of 1 to 64 bases.
    #[inline(always)]
    pub(crate) fn new(record: Record<'_>) -> Self {
        let live = low(record.len());
        match record {
            Record::Ascii(text) => {
                let (digits, flags) = pack_short(text);
                Self { digits, flags }
            }
            Record::Trusted(text) => Self {
                digits: pack_short(text).0,
                flags: live,
            },
            Record::Packed(view) => {
                let (payload, validity, dp, dv) = view.planes();
                let mut digits = head(payload);
                if dp != 0 {
                    let spill = payload.get(16).copied().unwrap_or(0);
                    digits = digits << dp | u128::from(spill >> (8 - dp));
                }
                let flags = if validity.is_empty() {
                    live
                } else {
                    let bytes = head(validity).swap_bytes();
                    (bytes >> dv) as u64 & live
                };
                Self { digits, flags }
            }
        }
    }

    /// Both words of a strand, first base high, or with `low` first base
    /// low.
    #[inline(always)]
    fn turn<F: Format>(&self, reverse: bool) -> (u128, bool) {
        let low = lsb::<F>() != reverse;
        let words = [(self.digits >> 64) as u64, self.digits as u64];
        let [first, second] = words.map(|x| {
            let x = recode::<F>(if reverse { !x } else { x });
            if low { reverse_pairs(x) } else { x }
        });
        let (high, bottom) = if low {
            (second, first)
        } else {
            (first, second)
        };
        (u128::from(high) << 64 | u128::from(bottom), low)
    }

    /// The planes of a tile for windows of `span` bases.
    #[inline(always)]
    pub(crate) fn planes<F: Format, const STRANDS: usize>(&self, span: usize) -> Planes<STRANDS> {
        let strands = core::array::from_fn(|strand| {
            let (word, low) = self.turn::<F>(strand == 1);
            [0, 1, 2, 3].map(|phase| {
                let moved = if low {
                    let last = 2 * (phase + span);
                    if last <= 64 {
                        word << (64 - last)
                    } else {
                        word >> (last - 64)
                    }
                } else {
                    word << (2 * phase)
                };
                moved.to_le_bytes()
            })
        });
        Planes {
            strands,
            flags: self.flags,
        }
    }
}

/// One tile that is not part of a chunk.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Planes<const STRANDS: usize> {
    strands: [[[u8; 16]; 4]; STRANDS],
    pub(crate) flags: u64,
}

impl<const STRANDS: usize> Planes<STRANDS> {
    /// The windows of one strand. With one strand, both are the forward one.
    #[inline(always)]
    pub(crate) fn tile<F: Format>(&self, reverse: bool) -> Tile<'_> {
        let reverse = reverse && STRANDS == 2;
        Tile {
            planes: self.strands[usize::from(reverse)].each_ref(),
            low: lsb::<F>() != reverse,
        }
    }
}
