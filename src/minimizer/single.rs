//! The loop for short records: one window at a time, without lanes.
//!
//! It takes one step per base. The other loop takes fewer but dearer ones, since
//! each of its eight stretches reads `k + w - 1` bases before its first window.

use super::lanes::{FLIP, HIGH, LOW, MAX_W, PER, ROOM, is_left};
use crate::dna::PackedDnaView;
use crate::window::load;

/// Minima from an element to the end of its group of `w`. The first prefers the
/// leftmost position, the second the rightmost.
pub(super) type Ring = [[u32; 2]; MAX_W];

/// Write the positions that the windows of `bases` select, without consecutive
/// repetitions, and return how many. They count from one, as in the other loop.
#[inline(never)]
pub(super) fn select<const STRANDS: usize, const BREAKS: bool, const EVEN: bool>(
    bases: PackedDnaView<'_>,
    k: usize,
    w: usize,
    ring: &mut Ring,
    out: &mut [u16; ROOM],
) -> usize {
    let span = k + w - 1;
    assert!(bases.len() < PER + span);
    let ring = &mut ring[..w];
    let (payload, validity, dp, dv) = bases.planes();
    // Sixteen bases, the first in the high bits, and their flags from the low bit on.
    let digits = |start: usize| {
        let bit = dp + 2 * start;
        (u64::from_be_bytes(load(payload, bit / 8)) << (bit % 8) >> 32) as u32
    };
    let flags = |start: usize| {
        let bit = dv + start;
        u32::from_le_bytes(load(validity, bit / 8)) >> (bit % 8)
    };

    let mask = u64::MAX >> (64 - 2 * k);
    let (mut word, mut reverse) = (0u64, 0u64);
    // Valid bases in a row, and those of the window that are G or T.
    let (mut run, mut high) = (0, 0);
    let (mut at, mut least) = (0, [u32::MAX; 2]);
    let (mut last, mut n) = (0, 0);
    let (mut next, mut valid, mut leaves) = (0, 0, 0);
    for i in 0..bases.len() {
        if i % 16 == 0 {
            next = digits(i);
            if BREAKS {
                valid = flags(i);
            }
        }
        let base = next >> 30;
        next <<= 2;
        if BREAKS {
            run = if valid & 1 == 0 { 0 } else { run + 1 };
            valid >>= 1;
        }
        word = (word << 2 | u64::from(base)) & mask;
        let mut halves = [word as u32, (word >> 32) as u32];
        if STRANDS == 2 {
            reverse = reverse >> 2 | u64::from(3 - base) << (2 * k - 2);
            halves[0] = halves[0].min(reverse as u32);
            halves[1] = halves[1].min((reverse >> 32) as u32);
            // The upper bit of a digit is set in G and T.
            high += base >> 1;
        }
        if i + 1 < k {
            continue;
        }

        // As in the other loop, a hash above a position. Breaks do not matter here,
        // since no window with one is asked for its minimum.
        let hash = (((halves[0] ^ FLIP).wrapping_mul(LOW)) ^ halves[1]).wrapping_mul(HIGH);
        let leftmost = hash & !0xffff | (i + 2 - k) as u32;
        let element = [leftmost, leftmost ^ 0xffff];
        ring[at] = element;
        least = min::<STRANDS>(least, element);
        at += 1;
        if at == w {
            let mut group = [u32::MAX; 2];
            for x in ring.iter_mut().rev() {
                group = min::<STRANDS>(group, *x);
                *x = group;
            }
            (at, least) = (0, [u32::MAX; 2]);
        }
        let Some(first) = (i + 1).checked_sub(span) else {
            continue;
        };

        let [mut position, rightmost] = min::<STRANDS>(least, ring[at]);
        if STRANDS == 2 {
            // A draw only matters if the two differ.
            let draw = EVEN && (2 * high == span as u32) & (position as u16 != !rightmost as u16);
            if 2 * high < span as u32 || draw && !is_left(bases, first, span) {
                position = !rightmost;
            }
            if first % 16 == 0 {
                leaves = digits(first);
            }
            high -= leaves >> 31;
            leaves <<= 2;
        }
        // Zero for a window with a break, whose minimum means nothing.
        let position = if BREAKS && run < span {
            0
        } else {
            position as u16
        };
        out[n] = position;
        n += usize::from(position != last && position != 0);
        last = position;
    }
    n
}

#[inline(always)]
fn min<const STRANDS: usize>(a: [u32; 2], b: [u32; 2]) -> [u32; 2] {
    let rightmost = if STRANDS == 2 { a[1].min(b[1]) } else { 0 };
    [a[0].min(b[0]), rightmost]
}
