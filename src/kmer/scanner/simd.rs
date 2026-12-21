//! A chunk owns starts, not input bytes. Its last tile has a physical
//! lookahead slot even when no bases remain. Only validity enables output.
use super::super::{padding, reverse_pairs};
use wide::{u8x16, u64x2};

const STARTS: usize = 4096;
const SLOTS: usize = STARTS / 32 + 1;

// No runtime CPU probe or target-specific unsafe entry points. Avoid
// setting up the packed path for records shorter than two input words.
#[inline]
pub(super) fn use_blocks(len: usize) -> bool {
    cfg!(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "sse2",
        target_feature = "simd128"
    )) && len >= 64
}

// Each group of four bases contributes one high-pair-first payload byte;
// each group of eight contributes one low-bit-first validity byte.
#[inline]
fn weighted(input: [u8; 16]) -> (u8x16, u8x16) {
    let x = u8x16::from_array(input) | u8x16::splat(32);
    let (digits, live) = if cfg!(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "ssse3",
        target_feature = "simd128"
    )) {
        let index = x & u8x16::splat(15);
        let bases = u8x16::from_array(*b"\0a\0ct\0\0g\0\0\0\0\0\0\0\0");
        let codes = u8x16::from_array([0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0]);
        // Check the whole byte, not just the low nibble. Unused table
        // entries are zero and can never equal x after setting bit five.
        let live = x.simd_eq(bases.shuffle(index));
        (live & codes.shuffle(index), live)
    } else {
        // Baseline x86-64 has vector compares but no byte shuffle.
        let a = x.simd_eq(u8x16::splat(b'a'));
        let c = x.simd_eq(u8x16::splat(b'c'));
        let g = x.simd_eq(u8x16::splat(b'g'));
        let t = x.simd_eq(u8x16::splat(b't'));
        let low = (c | t) & u8x16::splat(1);
        let high = (g | t) & u8x16::splat(2);
        (low | high, a | c | g | t)
    };
    let pairs = u8x16::from_array([64, 16, 4, 1, 64, 16, 4, 1, 64, 16, 4, 1, 64, 16, 4, 1]);
    let flags = u8x16::from_array([1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128]);
    (digits * pairs, live & flags)
}

#[inline]
fn adjacent(a: u8x16, b: u8x16) -> u8x16 {
    let (a, b) = (a.to_array(), b.to_array());
    let even = u8x16::from_array([
        a[0], a[2], a[4], a[6], a[8], a[10], a[12], a[14], b[0], b[2], b[4], b[6], b[8], b[10],
        b[12], b[14],
    ]);
    let odd = u8x16::from_array([
        a[1], a[3], a[5], a[7], a[9], a[11], a[13], a[15], b[1], b[3], b[5], b[7], b[9], b[11],
        b[13], b[15],
    ]);
    even + odd
}

#[inline]
fn pack(bytes: &[u8; 32]) -> (u64, u32) {
    let [left, right]: [[u8; 16]; 2] = bytes.as_chunks::<16>().0.try_into().unwrap();
    let (a, va) = weighted(left);
    let (b, vb) = weighted(right);
    let quads = adjacent(adjacent(a, b), adjacent(va, vb));
    // Only lanes 4..8 of the last reduction are live. Carries in the
    // discarded sums of adjacent payload bytes cannot enter these lanes.
    let flags = adjacent(quads, quads);
    (
        u64::from_be_bytes(quads.to_array()[..8].try_into().unwrap()),
        u32::from_le_bytes(flags.to_array()[4..8].try_into().unwrap()),
    )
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
