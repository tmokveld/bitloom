//! Whole words of 32 bases from every start, for windows with gaps.

use super::{Chunk, STARTS, TILES, Tile, Width, ascending, low};
use crate::dna::Record;
use crate::format::Format;

/// The 36 bases from a start that is a multiple of four on one strand.
#[derive(Clone, Copy)]
pub(crate) struct Ahead {
    word: u64,
    next: u64,
    ascending: bool,
}

impl Ahead {
    /// The 32 bases from start `i` on, one of four. The first is in the low
    /// digit if the format has it there on this strand, or else in the high one.
    #[inline(always)]
    pub(crate) fn window(self, i: usize) -> u64 {
        let bits = 2 * i as u32;
        if self.ascending {
            self.word >> bits | self.next << 1 << (63 - bits)
        } else {
            self.word << bits | self.next >> (8 - bits)
        }
    }
}

impl<const STRANDS: usize> Tile<'_, 1, STRANDS> {
    /// The bases from start `4 * row` on.
    #[inline(always)]
    pub(crate) fn ahead<F: Format>(&self, strand: usize, row: usize) -> Ahead {
        let bytes = self.load::<F, 9>(strand, 0, row);
        let word = *bytes.first_chunk().unwrap();
        let ascending = ascending::<F>(strand == 1);
        Ahead {
            word: if ascending {
                u64::from_le_bytes(word)
            } else {
                u64::from_be_bytes(word)
            },
            next: bytes[8].into(),
            ascending,
        }
    }
}

/// Visit the tiles of the first `starts` starts: the first start of each, one
/// flag for each of the 64 bases from there on, and the bases.
#[inline(always)]
pub(crate) fn bases<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    starts: usize,
    mut visit: impl FnMut(usize, u64, Tile<'_, 1, STRANDS>),
) {
    let clean = record.is_clean();
    let width = Width::new(32, 1, false);
    let count = starts.div_ceil(STARTS);
    let own = record; // See `tiles`.
    let mut chunk = Chunk::<1, STRANDS>::EMPTY;
    let mut shared = None;
    for i in 0..count {
        if i.is_multiple_of(TILES) {
            shared = chunk.fill::<F>(&own, STARTS * i, 1, count - i);
        }
        let flags = if clean {
            low(own.len() - STARTS * i)
        } else {
            chunk.bases.flags(i % TILES)
        };
        visit(STARTS * i, flags, chunk.tile(shared, width, i));
    }
}
