//! Whole words of 32 bases from every start, for windows with gaps.

use super::{BYTES, Bases, STARTS, TILES, ascending, low, turn};
use crate::dna::Record;
use crate::format::Format;

/// Words per copy of the bases, of which the last two are not in use. Compilers
/// multiply by nine words with additions and shifts. The distance of `BYTES`
/// would take a multiplication, which has to wait for the unit that has PEXT.
const WORDS: usize = BYTES / 8 + 2;

/// The bases of `STRANDS` strands from 1024 starts on, in four copies. Copy p
/// is moved ahead by p bases, so that the window at every start is one load.
///
/// All loads are little-endian. A strand whose first base has the highest digit
/// is stored from its last byte to its first for that. A byte swap would run on
/// the only port that has PEXT on Intel CPUs, and so would shifts of a window.
struct Copies<const STRANDS: usize> {
    strands: [[[[u8; 8]; WORDS]; 4]; STRANDS],
    bases: Bases,
}

impl<const STRANDS: usize> Copies<STRANDS> {
    const EMPTY: Self = Self {
        strands: [[[[0; 8]; WORDS]; 4]; STRANDS],
        bases: Bases::EMPTY,
    };

    /// Read the bases from `pos` on for the windows in up to `tiles` tiles.
    #[inline(never)]
    fn fill<F: Format>(&mut self, record: &Record<'_>, pos: usize, tiles: usize) {
        let tiles = tiles.min(TILES);
        let shared = self.bases.load(*record, pos, tiles);
        let bytes = shared.unwrap_or(&self.bases.bytes).as_chunks::<8>().0;
        // Words that the windows of these tiles reach.
        let used = tiles + 1;
        for (copies, reverse) in self.strands.iter_mut().zip([false, true]) {
            let [first, rest @ ..] = copies;
            if ascending::<F>(reverse) {
                let first = &mut first[..used];
                for (out, here) in first.iter_mut().zip(bytes) {
                    *out = here.map(|byte| turn::<F>(byte, reverse));
                }
                // Shifts of two different words would be as slow as they are for a
                // window. A word from the next byte on has what moves in.
                let near = first.as_flattened()[1..].as_chunks::<8>().0;
                for (p, copy) in rest.iter_mut().enumerate() {
                    let bits = 2 * (p as u32 + 1);
                    let copy = &mut copy[..used];
                    for (out, (here, near)) in copy.iter_mut().zip(first.iter().zip(near)) {
                        let (here, near) = (u64::from_le_bytes(*here), u64::from_le_bytes(*near));
                        *out = (here >> bits | near << (8 - bits)).to_le_bytes();
                    }
                    copy[used - 1] = (u64::from_le_bytes(first[used - 1]) >> bits).to_le_bytes();
                }
            } else {
                let first = &mut first[WORDS - used..];
                for (out, here) in first.iter_mut().rev().zip(bytes) {
                    let word = here.map(|byte| turn::<F>(byte, reverse));
                    *out = u64::from_be_bytes(word).to_le_bytes();
                }
                let near = first.as_flattened()[7..].as_chunks::<8>().0;
                for (p, copy) in rest.iter_mut().enumerate() {
                    let bits = 2 * (p as u32 + 1);
                    let copy = &mut copy[WORDS - used..];
                    copy[0] = (u64::from_le_bytes(first[0]) << bits).to_le_bytes();
                    for (out, (here, near)) in copy[1..].iter_mut().zip(first[1..].iter().zip(near))
                    {
                        let (here, near) = (u64::from_le_bytes(*here), u64::from_le_bytes(*near));
                        *out = (here << bits | near >> (8 - bits)).to_le_bytes();
                    }
                }
            }
        }
    }
}

/// The windows at 32 starts.
#[derive(Clone, Copy)]
pub(crate) struct Windows<'a, const STRANDS: usize> {
    strands: &'a [[[[u8; 8]; WORDS]; 4]; STRANDS],
    /// The byte of the first start, a multiple of eight.
    at: usize,
}

impl<const STRANDS: usize> Windows<'_, STRANDS> {
    /// The 32 bases from start `4 * row + p` on, for `p < 4`. The first is in the
    /// low digit if the format has it there on this strand, or else in the high one.
    #[inline(always)]
    pub(crate) fn window<F: Format>(&self, strand: usize, row: usize, p: usize) -> u64 {
        let at = if ascending::<F>(strand == 1) {
            self.at + row
        } else {
            8 * WORDS - 8 - self.at - row
        };
        let bytes = self.strands[strand][p].as_flattened();
        u64::from_le_bytes(*bytes[at..].first_chunk().unwrap())
    }
}

/// Visit `N` tiles at a time until those of the first `starts` starts are done:
/// the first start, one flag for each of the 64 bases from the first start of
/// each tile on, and the windows. `N` divides [`TILES`].
#[inline(always)]
pub(crate) fn bases<F: Format, const STRANDS: usize, const N: usize>(
    record: Record<'_>,
    starts: usize,
    mut visit: impl FnMut(usize, [u64; N], Windows<'_, STRANDS>),
) {
    let clean = record.is_clean();
    let count = starts.div_ceil(STARTS).next_multiple_of(N);
    let own = record; // See `tiles`.
    let mut copies = Copies::<STRANDS>::EMPTY;
    for i in (0..count).step_by(N) {
        if i.is_multiple_of(TILES) {
            copies.fill::<F>(&own, STARTS * i, count - i);
        }
        let mut flags = [0; N];
        for (t, flags) in flags.iter_mut().enumerate() {
            *flags = if clean {
                low(own.len().saturating_sub(STARTS * (i + t)))
            } else {
                copies.bases.flags((i + t) % TILES)
            };
        }
        let windows = Windows {
            strands: &copies.strands,
            at: 8 * (i % TILES),
        };
        visit(STARTS * i, flags, windows);
    }
}
