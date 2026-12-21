//! Shared 32-start visitor for ASCII scratch and direct packed input.
use super::padding;

#[derive(Clone, Copy, Default)]
pub(super) struct Word {
    pub forward: u64,
    pub reverse: u64,
    pub valid: u32,
}

pub(super) struct Tile {
    k: usize,
    pad: u32,
    mask: u64,
    needed: u64,
}

impl Tile {
    #[inline]
    pub(super) fn new(k: u8) -> Self {
        let pad = padding(k);
        let k = usize::from(k);
        Self {
            k,
            pad,
            mask: u64::MAX >> pad,
            needed: (1u64 << (31 + k)) - 1,
        }
    }

    // The caller supplies a zero-validity lookahead at a physical end.
    // Only 31+k <= 63 flags can affect this group of 32 candidate starts.
    #[inline(always)]
    pub(super) fn visit<const BOTH: bool>(
        &self,
        pos: usize,
        left: Word,
        right: Word,
        visit: &mut impl FnMut(usize, u64, u64),
    ) {
        let valid = u64::from(left.valid) | (u64::from(right.valid) << 32);
        let clean = valid & self.needed == self.needed;
        let mut live = if clean {
            u32::MAX
        } else {
            starts(valid, self.k)
        };
        if live == 0 {
            return;
        }
        // Lane j starts at 64-2j in f and 2j in r. Cast after shifting:
        // the last lane at k=32 still needs bits from both source words.
        let mask = self.mask;
        let f = ((u128::from(left.forward) << 64) | u128::from(right.forward)) >> self.pad;
        let r = if BOTH {
            (u128::from(right.reverse) << 64) | u128::from(left.reverse)
        } else {
            0
        };
        if clean {
            #[cfg(feature = "simd")]
            if crate::dna::SIMD {
                pairs::<BOTH>(pos, f, r, mask, visit);
                return;
            }
            eight(pos, f, r, mask, visit);
            eight(pos + 8, f << 16, r >> 16, mask, visit);
            eight(pos + 16, f << 32, r >> 32, mask, visit);
            eight(pos + 24, f << 48, r >> 48, mask, visit);
            return;
        }
        // Consume the lowest live lane, or a consecutive group of eight.
        while live != 0 {
            let j = live.trailing_zeros();
            let start = pos + j as usize;
            if (live >> j) & 255 == 255 {
                eight(start, f << (2 * j), r >> (2 * j), mask, visit);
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

#[cfg(feature = "simd")]
use wide::u64x2;

// With both strands, use the scalar shifts for the first half. Pairing
// the whole tile helps sums but penalizes ordered folds and stores.
// Forward-only scans pair all starts and the zero reverse source folds away.
#[cfg(feature = "simd")]
#[inline(always)]
fn pairs<const BOTH: bool>(
    pos: usize,
    f: u128,
    r: u128,
    mask: u64,
    visit: &mut impl FnMut(usize, u64, u64),
) {
    if BOTH {
        eight(pos, f, r, mask, visit);
        eight(pos + 8, f << 16, r >> 16, mask, visit);
    }
    // Lane one starts a base later. Each pair advances both lanes
    // by four bits, in opposite directions for the two strands.
    let (fh, fl) = ((f >> 64) as u64, f as u64);
    let (rl, rh) = (r as u64, (r >> 64) as u64);
    let head = u64x2::from_array([fh, (fh << 2) | (fl >> 62)]);
    let tail = u64x2::from_array([fl, fl << 2]);
    let rev = u64x2::from_array([rl, (rl >> 2) | (rh << 62)]);
    let next = u64x2::from_array([rh, rh >> 2]);
    let mask = u64x2::splat(mask);
    let mut pair = |i: usize| {
        let shift = 4 * i;
        let (forward, reverse) = if i == 0 {
            (head, rev)
        } else {
            (
                (head << shift) | (tail >> (64 - shift)),
                (rev >> shift) | (next << (64 - shift)),
            )
        };
        let [f0, f1] = (forward & mask).to_array();
        let [r0, r1] = (reverse & mask).to_array();
        visit(pos + 2 * i, f0, r0);
        visit(pos + 2 * i + 1, f1, r1);
    };
    macro_rules! lanes {
        ($($i:literal),+) => { $(pair($i);)+ };
    }
    if !BOTH {
        lanes!(0, 1, 2, 3, 4, 5, 6, 7);
    }
    lanes!(8, 9, 10, 11, 12, 13, 14, 15);
}
