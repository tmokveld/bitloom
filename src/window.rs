//! Windows of up to 32 bases at 32 consecutive starts, for contiguous and
//! spaced words alike.
//!
//! A [`Tile`] holds the 64 native bases from its first start. Orientation
//! and format are applied to these two words, never to the extracted
//! windows. For a window of s bases at start j, one plane keeps the first
//! base high and shifts left by 2j; the opposite plane keeps it low and
//! shifts right by 2j. Forward MSB and reverse LSB codes come from the
//! first, their counterparts from the second.

use crate::dna::{PackedDnaView, Record, pack};
use crate::format::{Format, lsb, recode, reverse_pairs};

mod lanes;
mod reader;
pub(crate) use lanes::Pair;
pub(crate) use reader::Reader;

/// Starts per tile. A window of 32 bases at the last one needs 63.
pub(crate) const STARTS: usize = 32;

/// Codes that one callback of the block scans can receive.
pub(crate) const LANES: usize = 8;

/// 64 bases from one position. Bases past the end have a clear flag.
#[derive(Clone, Copy, Default)]
pub(crate) struct Tile {
    pub head: u64,
    pub tail: u64,
    pub flags: u64,
}

/// One orientation of a tile. `HIGH` keeps the first base in the top pair
/// of `near`, otherwise it is in the bottom pair.
#[derive(Clone, Copy)]
pub(crate) struct Plane {
    near: u64,
    far: u64,
    high: bool,
}

impl Tile {
    /// Digits of the forward strand in the layout and encoding of `F`.
    #[inline(always)]
    pub(crate) fn forward<F: Format>(&self) -> Plane {
        self.plane::<F>(!lsb::<F>(), false)
    }

    /// Digits of the reverse complement. The window at start j covers the
    /// same input bases as the forward window at start j.
    #[inline(always)]
    pub(crate) fn reverse<F: Format>(&self) -> Plane {
        self.plane::<F>(lsb::<F>(), true)
    }

    #[inline(always)]
    fn plane<F: Format>(&self, high: bool, complement: bool) -> Plane {
        // Complement while the digits are native, where it is a NOT.
        let turn = |bits: u64| {
            let bits = if complement { !bits } else { bits };
            let bits = if high { bits } else { reverse_pairs(bits) };
            recode::<F>(bits)
        };
        Plane {
            near: turn(self.head),
            far: turn(self.tail),
            high,
        }
    }
}

/// Shifts shared by all windows of `span` bases.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Span {
    pad: u32,
    mask: u64,
}

impl Span {
    #[inline(always)]
    pub(crate) fn new(span: usize) -> Self {
        debug_assert!((1..=32).contains(&span));
        let pad = 64 - 2 * span as u32;
        Self {
            pad,
            mask: u64::MAX >> pad,
        }
    }
}

impl Plane {
    /// The window at start `j < 32`, in the low bits.
    #[inline(always)]
    pub(crate) fn window(&self, span: Span, j: usize) -> u64 {
        let shift = 2 * j as u32;
        let (near, far) = (u128::from(self.near), u128::from(self.far));
        if self.high {
            (((near << 64 | far) << shift >> 64) as u64) >> span.pad
        } else {
            ((far << 64 | near) >> shift) as u64 & span.mask
        }
    }

    /// The windows at starts `2i` and `2i + 1`, for `i < 16`. Bits above
    /// the span are clear.
    #[inline(always)]
    pub(crate) fn pair(&self, span: Span, i: usize) -> Pair {
        let shift = 4 * i as u32;
        let (near, far) = (self.near, self.far);
        if self.high {
            // Remove the padding before pairing, so that one constant
            // shift per start remains.
            let whole = (u128::from(near) << 64 | u128::from(far)) >> span.pad;
            let (near, far) = ((whole >> 64) as u64, whole as u64);
            let head = Pair::new([near, near << 2 | far >> 62]);
            let tail = Pair::new([far, far << 2]);
            let joined = if i == 0 {
                head
            } else {
                head.shl(shift).or(tail.shr(64 - shift))
            };
            joined.and(Pair::splat(span.mask))
        } else {
            let head = Pair::new([near, near >> 2 | far << 62]);
            let tail = Pair::new([far, far >> 2]);
            let joined = if i == 0 {
                head
            } else {
                head.shr(shift).or(tail.shl(64 - shift))
            };
            joined.and(Pair::splat(span.mask))
        }
    }
}

/// Starts whose next `span` flags are all set.
#[inline]
pub(crate) fn runs(mut flags: u64, span: usize) -> u32 {
    // Intersect two shorter runs, which overlap unless the span is a
    // power of two.
    let mut have = 1;
    if span >= 16 {
        flags &= flags >> 1;
        flags &= flags >> 2;
        flags &= flags >> 4;
        flags &= flags >> 8;
        have = 16;
    } else {
        while 2 * have <= span {
            flags &= flags >> have;
            have *= 2;
        }
    }
    (flags & (flags >> (span - have))) as u32
}

/// The low `n` flags, for any `n`.
#[inline(always)]
pub(crate) fn low(n: usize) -> u64 {
    if n >= 64 { u64::MAX } else { (1 << n) - 1 }
}

/// Visit one tile per 32 starts, covering all windows of at most 32 bases.
#[inline(always)]
pub(crate) fn tiles(record: Record<'_>, span: usize, mut visit: impl FnMut(usize, Tile)) {
    match record {
        Record::Packed(view) => packed_tiles(view, span, visit),
        Record::Ascii(text) => ascii_tiles::<true>(text, span, &mut visit),
        Record::Trusted(text) => ascii_tiles::<false>(text, span, &mut visit),
    }
}

#[inline(always)]
fn packed_tiles(view: PackedDnaView<'_>, span: usize, mut visit: impl FnMut(usize, Tile)) {
    let Some(last) = view.len().checked_sub(span) else {
        return;
    };
    let mut words = view.words();
    let (mut head, mut valid) = words.next().unwrap_or_default();
    for pos in (0..=last).step_by(STARTS) {
        let (tail, more) = words.next().unwrap_or_default();
        let flags = u64::from(valid) | u64::from(more) << 32;
        visit(pos, Tile { head, tail, flags });
        (head, valid) = (tail, more);
    }
}

// Each block of 32 bytes is classified once and carried to the next tile.
#[inline(always)]
fn ascii_tiles<const CHECK: bool>(text: &[u8], span: usize, visit: &mut impl FnMut(usize, Tile)) {
    let Some(last) = text.len().checked_sub(span) else {
        return;
    };
    let mut words = blocks::<CHECK>(text);
    let (mut head, mut valid) = words.next().unwrap_or_default();
    for pos in (0..=last).step_by(STARTS) {
        let (tail, more) = words.next().unwrap_or_default();
        let flags = u64::from(valid) | u64::from(more) << 32;
        visit(pos, Tile { head, tail, flags });
        (head, valid) = (tail, more);
    }
}

#[inline(always)]
fn blocks<const CHECK: bool>(text: &[u8]) -> impl Iterator<Item = (u64, u32)> {
    let (full, rest) = text.as_chunks::<32>();
    let last = (!rest.is_empty()).then(|| {
        let mut padded = [0; 32];
        padded[..rest.len()].copy_from_slice(rest);
        let (digits, flags) = pack(&padded);
        let live = low(rest.len()) as u32;
        (digits, if CHECK { flags } else { live })
    });
    full.iter()
        .map(|block| {
            let (digits, flags) = pack(block);
            (digits, if CHECK { flags } else { u32::MAX })
        })
        .chain(last)
}
