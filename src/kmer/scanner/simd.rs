//! A chunk owns starts, not input bytes. Its last tile has a physical
//! lookahead slot even when no bases remain. Only validity enables output.
use super::super::{padding, reverse_pairs};
use crate::dna::{SIMD, pack};
use wide::u64x2;

const STARTS: usize = 4096;
const SLOTS: usize = STARTS / 32 + 1;

// No runtime CPU probe or target-specific unsafe entry points. Avoid
// setting up the packed path for records shorter than two input words.
#[inline]
pub(super) fn use_blocks(len: usize) -> bool {
    SIMD && len >= 64
}

#[inline]
fn starts(mut valid: u64, k: usize) -> u32 {
    // Intersect two length-r runs, overlapping when k is not a power of
    // two. For k >= 16, the last shift lies in 0..=16, including k=32.
    let mut r = 1;
    if k >= 16 {
        valid &= valid >> 1;
        valid &= valid >> 2;
        valid &= valid >> 4;
        valid &= valid >> 8;
        r = 16;
    } else {
        while 2 * r <= k {
            valid &= valid >> r;
            r *= 2;
        }
    }
    (valid & (valid >> (k - r))) as u32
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
    fn fill<const CANONICAL: bool>(&mut self, input: &[u8], tiles: usize) {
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
            if CANONICAL {
                self.reverse[i] = reverse_pairs(forward);
            }
        }
    }

    // Keep captured offsets and accumulators visible to the optimizer.
    // An opaque call here can force reloads through nested callbacks per hit.
    #[inline(always)]
    pub(super) fn scan<const CANONICAL: bool>(
        &mut self,
        record: &[u8],
        k: u8,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        let pad = padding(k);
        let mask = u64::MAX >> pad;
        let k = usize::from(k);
        let needed = (1u64 << (31 + k)) - 1;
        let count = record.len().saturating_sub(k - 1);
        for base in (0..count).step_by(STARTS) {
            let owned = STARTS.min(count - base);
            let tiles = owned.div_ceil(32);
            self.fill::<CANONICAL>(&record[base..base + owned + (k - 1)], tiles);
            for i in 0..tiles {
                let pos = base + 32 * i;
                let valid = u64::from(self.valid[i]) | (u64::from(self.valid[i + 1]) << 32);
                let clean = valid & needed == needed;
                let mut live = if clean { u32::MAX } else { starts(valid, k) };
                if live == 0 {
                    continue;
                }
                // Lane j uses bits starting at 64-2j in f and 2j in r.
                // Keep the two-word source even at j=31, k=32.
                let f =
                    ((u128::from(self.forward[i]) << 64) | u128::from(self.forward[i + 1])) >> pad;
                let r = if CANONICAL {
                    (u128::from(self.reverse[i + 1]) << 64) | u128::from(self.reverse[i])
                } else {
                    0
                };
                if clean {
                    if CANONICAL {
                        eight(pos, f, r, mask, &mut visit);
                        eight(pos + 8, f << 16, r >> 16, mask, &mut visit);
                        eight(pos + 16, f << 32, r >> 32, mask, &mut visit);
                        eight(pos + 24, f << 48, r >> 48, mask, &mut visit);
                    } else {
                        pairs(pos, f, mask, &mut visit);
                    }
                    continue;
                }
                while live != 0 {
                    let j = live.trailing_zeros();
                    let start = pos + j as usize;
                    if (live >> j) & 255 == 255 {
                        eight(start, f << (2 * j), r >> (2 * j), mask, &mut visit);
                        live &= !(255 << j);
                    } else {
                        visit(
                            start,
                            (f >> (64 - 2 * j)) as u64 & mask,
                            (r >> (2 * j)) as u64 & mask,
                        );
                        live &= live - 1;
                    }
                }
            }
        }
    }
}

#[inline(always)]
fn eight(pos: usize, f: u128, r: u128, mask: u64, visit: &mut impl FnMut(usize, u64, u64)) {
    for j in 0..8 {
        visit(
            pos + j,
            (f >> (64 - 2 * j)) as u64 & mask,
            (r >> (2 * j)) as u64 & mask,
        );
    }
}

// Pair consecutive starts. Advance both by four bits, emitting the even
// lane first. Literal offsets keep every cross-word shift constant.
#[inline(always)]
fn pairs(pos: usize, f: u128, mask: u64, visit: &mut impl FnMut(usize, u64, u64)) {
    let (hi, lo) = ((f >> 64) as u64, f as u64);
    let head = u64x2::from_array([hi, (hi << 2) | (lo >> 62)]);
    let tail = u64x2::from_array([lo, lo << 2]);
    let mask = u64x2::splat(mask);
    let mut pair = |i: usize| {
        let shift = 4 * i;
        let words = if i == 0 {
            head
        } else {
            (head << shift) | (tail >> (64 - shift))
        };
        let [a, b] = (words & mask).to_array();
        visit(pos + 2 * i, a, 0);
        visit(pos + 2 * i + 1, b, 0);
    };
    macro_rules! lanes {
        ($($i:literal),+) => { $(pair($i);)+ };
    }
    lanes!(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
}
