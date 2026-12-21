//! A chunk owns starts, not input bytes. Its last tile has a physical
//! lookahead slot even when no bases remain. Only validity enables output.
use super::super::reverse_pairs;
use super::super::tile::{Tile, Word};
use crate::dna::{SIMD, pack};

const STARTS: usize = 4096;
const SLOTS: usize = STARTS / 32 + 1;

// No runtime CPU probe or target-specific unsafe entry points. Avoid
// setting up the packed path for records shorter than two input words.
#[inline]
pub(super) fn use_blocks(len: usize) -> bool {
    SIMD && len >= 64
}

pub(super) struct Scratch {
    forward: [u64; SLOTS],
    reverse: [u64; SLOTS],
    valid: [u32; SLOTS],
}

impl Scratch {
    pub(super) const EMPTY: Self = Self {
        forward: [0; SLOTS],
        reverse: [0; SLOTS],
        valid: [0; SLOTS],
    };

    #[inline]
    fn fill<const BOTH: bool>(&mut self, input: &[u8], tiles: usize) {
        let (full, tail) = input.as_chunks::<32>();
        let last = (!tail.is_empty()).then(|| {
            let mut padded = [0; 32];
            padded[..tail.len()].copy_from_slice(tail);
            pack(&padded)
        });
        // Overwrite all slots the visitor will see, including a guard
        // when the final k-1 bases fit in the last tile itself.
        let words = full.iter().map(pack).chain(last).chain([(0, 0)]);
        for (i, (forward, valid)) in (0..=tiles).zip(words) {
            self.forward[i] = forward;
            self.valid[i] = valid;
            if BOTH {
                self.reverse[i] = reverse_pairs(forward);
            }
        }
    }

    // Keep captured offsets and accumulators visible to the optimizer.
    // An opaque call here can force reloads through nested callbacks per hit.
    #[inline(always)]
    pub(super) fn scan<const BOTH: bool>(
        &mut self,
        record: &[u8],
        k: u8,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        let tile = Tile::new(k);
        let k = usize::from(k);
        let count = record.len().saturating_sub(k - 1);
        for base in (0..count).step_by(STARTS) {
            let owned = STARTS.min(count - base);
            let tiles = owned.div_ceil(32);
            self.fill::<BOTH>(&record[base..base + owned + (k - 1)], tiles);
            let word = |i: usize| Word {
                forward: self.forward[i],
                reverse: if BOTH { self.reverse[i] } else { 0 },
                valid: self.valid[i],
            };
            for i in 0..tiles {
                tile.visit::<BOTH>(base + 32 * i, word(i), word(i + 1), &mut visit);
            }
        }
    }
}
