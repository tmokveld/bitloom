//! The loops for short records: one window at a time, without lanes.
//!
//! They take one step per base. The others take fewer but dearer ones, since each of
//! their eight stretches reads `k + w - 1` bases before its first window.

use super::Shape;
use super::lanes::{DRAW, FLIP, HIGH, LOW, MAX_W, OPEN, PAST, PER, ROOM, is_left};
use crate::dna::PackedDnaView;
use crate::window::load;

/// Minima from an element to the end of its group of `w`. The first prefers the
/// leftmost position, the second the rightmost.
pub(super) type Ring = [[u32; 2]; MAX_W];

/// Sixteen bases from `start` on, the first in the high bits.
#[inline(always)]
fn digits(payload: &[u8], dp: usize, start: usize) -> u32 {
    let bit = dp + 2 * start;
    (u64::from_be_bytes(load(payload, bit / 8)) << (bit % 8) >> 32) as u32
}

/// The bases one by one and the words that they end.
struct Steps<'a, const STRANDS: usize, const BREAKS: bool> {
    payload: &'a [u8],
    validity: &'a [u8],
    dp: usize,
    dv: usize,
    /// Bases of a word.
    t: usize,
    word: u64,
    reverse: u64,
    /// The next bases, and their flags from the low bit on.
    next: u32,
    valid: u32,
    /// Valid bases in a row.
    run: usize,
}

impl<'a, const STRANDS: usize, const BREAKS: bool> Steps<'a, STRANDS, BREAKS> {
    #[inline(always)]
    fn new(bases: PackedDnaView<'a>, t: usize) -> Self {
        let (payload, validity, dp, dv) = bases.planes();
        Self {
            payload,
            validity,
            dp,
            dv,
            t,
            word: 0,
            reverse: 0,
            next: 0,
            valid: 0,
            run: 0,
        }
    }

    /// Take base `i`. Returns its digit and the word in halves, for two strands each
    /// the smaller one.
    #[inline(always)]
    fn base(&mut self, i: usize) -> (u32, [u32; 2]) {
        if i.is_multiple_of(16) {
            self.next = digits(self.payload, self.dp, i);
            if BREAKS {
                let bit = self.dv + i;
                self.valid = u32::from_le_bytes(load(self.validity, bit / 8)) >> (bit % 8);
            }
        }
        let base = self.next >> 30;
        self.next <<= 2;
        if BREAKS {
            self.run = if self.valid & 1 == 0 { 0 } else { self.run + 1 };
            self.valid >>= 1;
        }
        self.word = (self.word << 2 | u64::from(base)) & (u64::MAX >> (64 - 2 * self.t));
        let mut halves = [self.word as u32, (self.word >> 32) as u32];
        if STRANDS == 2 {
            self.reverse = self.reverse >> 2 | u64::from(3 - base) << (2 * self.t - 2);
            halves[0] = halves[0].min(self.reverse as u32);
            halves[1] = halves[1].min((self.reverse >> 32) as u32);
        }
        (base, halves)
    }
}

#[inline(always)]
fn hash(halves: [u32; 2]) -> u32 {
    (((halves[0] ^ FLIP).wrapping_mul(LOW)) ^ halves[1]).wrapping_mul(HIGH)
}

/// As with lanes, a hash above a position. Breaks do not matter here, since no window
/// with one is asked for its minimum.
#[inline(always)]
fn element(hash: u32, position: usize) -> u32 {
    hash & !0xffff | position as u32
}

/// The minimum of the last elements, as many as `ring` is long. If `N` is two, of two
/// kinds of elements.
struct Window<'a, const N: usize> {
    ring: &'a mut [[u32; 2]],
    at: usize,
    least: [u32; 2],
}

impl<'a, const N: usize> Window<'a, N> {
    #[inline(always)]
    fn new(ring: &'a mut [[u32; 2]]) -> Self {
        Self {
            ring,
            at: 0,
            least: [u32::MAX; 2],
        }
    }

    #[inline(always)]
    fn min(a: [u32; 2], b: [u32; 2]) -> [u32; 2] {
        [a[0].min(b[0]), if N == 2 { a[1].min(b[1]) } else { 0 }]
    }

    #[inline(always)]
    fn push(&mut self, x: [u32; 2]) {
        self.ring[self.at] = x;
        self.least = Self::min(self.least, x);
        self.at += 1;
        if self.at == self.ring.len() {
            let mut group = [u32::MAX; 2];
            for x in self.ring.iter_mut().rev() {
                group = Self::min(group, *x);
                *x = group;
            }
            (self.at, self.least) = (0, [u32::MAX; 2]);
        }
    }

    #[inline(always)]
    fn least(&self) -> [u32; 2] {
        Self::min(self.least, self.ring[self.at])
    }
}

/// Write the positions that the windows of `bases` select, without consecutive
/// repetitions, and return how many. They count from one, as in the other loop.
#[inline(never)]
pub(super) fn kmers<const STRANDS: usize, const BREAKS: bool, const RULE: u8, const PARTS: bool>(
    bases: PackedDnaView<'_>,
    shape: Shape,
    ring: &mut Ring,
    out: &mut [u16; ROOM],
) -> usize {
    let (Shape { t, k, w }, span) = (shape, shape.span());
    assert!(bases.len() < PER + span);
    let mut steps = Steps::<STRANDS, BREAKS>::new(bases, t);
    let mut window = Window::<STRANDS>::new(&mut ring[..w]);
    // The last hashes, for `PARTS`.
    let mut recent = [0; PAST];
    // Bases of the window that are G or T, and those that leave it.
    let (mut high, mut leaves) = (0, 0);
    let (mut last, mut n) = (0, 0);
    for i in 0..bases.len() {
        let (base, halves) = steps.base(i);
        if STRANDS == 2 {
            // The upper bit of a digit is set in G and T.
            high += base >> 1;
        }
        let mut rank = hash(halves);
        if PARTS {
            recent[i % PAST] = rank;
        }
        if i + 1 < k {
            continue;
        }
        if PARTS {
            for back in (w..=k - t).step_by(w) {
                rank = rank.min(recent[(i - back) % PAST]);
            }
        }
        let leftmost = element(rank, i + 2 - k);
        window.push([leftmost, leftmost ^ 0xffff]);
        let Some(first) = (i + 1).checked_sub(span) else {
            continue;
        };

        let [mut position, rightmost] = window.least();
        if STRANDS == 2 {
            // A draw only matters if the two differ.
            let draw =
                RULE == DRAW && (2 * high == span as u32) & (position as u16 != !rightmost as u16);
            if 2 * high < span as u32 || draw && !is_left(bases, first, span) {
                position = !rightmost;
            }
            if first % 16 == 0 {
                leaves = digits(steps.payload, steps.dp, first);
            }
            high -= leaves >> 31;
            leaves <<= 2;
        }
        // Zero for a window with a break, whose minimum means nothing.
        let position = if BREAKS && steps.run < span {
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

/// Write the positions of the windows with the smallest hash in a certain place, and
/// return how many.
#[inline(never)]
pub(super) fn windows<const STRANDS: usize, const BREAKS: bool, const RULE: u8>(
    bases: PackedDnaView<'_>,
    shape: Shape,
    ring: &mut Ring,
    out: &mut [u16; ROOM],
) -> usize {
    let (Shape { k, w, .. }, span) = (shape, shape.span());
    assert!(bases.len() < PER + span);
    let mut steps = Steps::<STRANDS, BREAKS>::new(bases, k);
    // See the loop with lanes for why open takes half.
    let half = if RULE == OPEN { w.div_ceil(2) } else { w };
    let mut window = Window::<1>::new(&mut ring[..half]);
    let mut ends = 0u32;
    let mut n = 0;
    for i in 0..bases.len() {
        let (_, halves) = steps.base(i);
        if i + 1 < k {
            continue;
        }
        let x = element(hash(halves), i + 2 - k);
        window.push([x, 0]);
        let [least, _] = window.least();
        let last = (x ^ least) >> 16 == 0;
        ends = ends << 1 | u32::from(last);
        let Some(first) = (i + 1).checked_sub(span) else {
            continue;
        };

        let position = first + 1;
        let hit = if RULE == OPEN {
            (least as u16 == (position + half - 1) as u16) & (ends >> (half - 1) & 1 == 1)
        } else {
            (least as u16 == position as u16) | last
        };
        out[n] = position as u16;
        n += usize::from(hit & (!BREAKS || steps.run >= span));
    }
    n
}
