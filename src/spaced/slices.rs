//! Kept bases of 128 consecutive windows, one byte of every code at a time.
//!
//! A [`Grams`] buffer holds the four bases from every start as one byte.
//! Byte m of a code consists of four kept bases. Bases that are adjacent in
//! the window are adjacent in one of those bytes too, so each run of kept
//! bases takes one masked load at a fixed distance from the start, for as
//! many starts as fit a vector. A transpose then turns the separate bytes
//! into codes. Span and position of the kept bases do not affect the work.

use super::Mask;
use crate::dna::Record;
use crate::format::{Encoding, Format, lsb};
use crate::window::block;

/// Starts per batch, and bases per block of the buffer.
pub(super) const STARTS: usize = 128;

/// Bytes before the word at the first start. A run can begin up to three
/// digits into its byte, whose word then starts before the window.
const LEAD: usize = 4;

/// One masked load.
#[derive(Clone, Copy, Debug, Default)]
struct Term {
    /// Distance from the start, including the lead.
    at: usize,
    keep: u8,
}

/// The one to four loads that make up a byte of the code.
#[derive(Clone, Copy, Debug, Default)]
struct Slice {
    terms: [Term; 4],
    len: usize,
}

/// One strand of a mask.
#[derive(Clone, Debug)]
pub(super) struct Slices {
    /// Kept input positions, relative to the start.
    kept: Box<[usize]>,
    /// From the low byte of the code upwards.
    bytes: Box<[Slice]>,
}

/// A batch of codes, separated into bytes.
pub(super) type Planes = [[u8; STARTS]; 8];

impl Slices {
    pub(super) fn new<F: Format>(mask: &Mask, reverse: bool) -> Self {
        // Input positions from the lowest digit of the code upwards. The
        // reverse complement mirrors the window under the same mask.
        let mut kept = mask.offsets().to_vec();
        if !lsb::<F>() {
            kept.reverse();
        }
        if reverse {
            for offset in &mut kept {
                *offset = mask.span() - 1 - *offset;
            }
        }
        let low = low_first::<F>(reverse);
        let bytes = kept.chunks(4).map(|digits| {
            let mut slice = Slice::default();
            for (digit, offset) in digits.iter().enumerate() {
                // The word of four that has this base at this digit.
                let before = if low { digit } else { 3 - digit };
                let (at, keep) = (offset + LEAD - before, 3 << (2 * digit));
                let known = slice.terms[..slice.len].iter().position(|t| t.at == at);
                let i = known.unwrap_or(slice.len);
                slice.len = slice.len.max(i + 1);
                slice.terms[i].at = at;
                slice.terms[i].keep |= keep;
            }
            slice
        });
        Self {
            bytes: bytes.collect(),
            kept: kept.into(),
        }
    }

    /// Of 128 starts, those whose kept positions are all valid.
    #[inline]
    pub(super) fn live(&self, flags: &[u128]) -> u128 {
        self.kept.iter().fold(u128::MAX, |live, offset| {
            let (block, bit) = (offset / STARTS, (offset % STARTS) as u32);
            live & (flags[block] >> bit | flags[block + 1] << 1 << (127 - bit))
        })
    }

    /// The codes at 128 starts. `grams` begins with the lead of the first.
    #[inline(never)]
    pub(super) fn codes(&self, grams: &[u8], planes: &mut Planes, out: &mut [u64; STARTS]) {
        for (slice, plane) in self.bytes.iter().zip(planes.iter_mut()) {
            match slice.len {
                1 => gather::<1>(slice, grams, plane),
                2 => gather::<2>(slice, grams, plane),
                3 => gather::<3>(slice, grams, plane),
                _ => gather::<4>(slice, grams, plane),
            }
        }
        // Planes are joined in pairs. An odd one is joined with zeros, not
        // with what another mask has left.
        if let Some(plane) = planes.get_mut(self.bytes.len()) {
            plane.fill(0);
        }
        match self.bytes.len() {
            0..=2 => transpose::<2>(planes, out),
            3..=4 => transpose::<4>(planes, out),
            5..=6 => transpose::<6>(planes, out),
            _ => transpose::<8>(planes, out),
        }
    }
}

/// Whether the first input base has the lowest digit.
fn low_first<F: Format>(reverse: bool) -> bool {
    lsb::<F>() != reverse
}

#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "avx2"))]
mod avx2 {
    //! The same as below for 32 starts at a time.

    use super::{Planes, STARTS, Slice};
    use core::hint::black_box;
    use wide::{bytemuck::cast, u8x32, u32x8};

    #[inline(always)]
    pub(super) fn gather<const N: usize>(slice: &Slice, grams: &[u8], out: &mut [u8; STARTS]) {
        let loads: [&[[u8; 32]; STARTS / 32]; N] = core::array::from_fn(|i| {
            let load = &grams[slice.terms[i].at..][..STARTS];
            load.as_chunks().0.try_into().unwrap()
        });
        let keep: [u8x32; N] = core::array::from_fn(|i| u8x32::splat(slice.terms[i].keep));
        for (j, out) in out.as_chunks_mut::<32>().0.iter_mut().enumerate() {
            let load = |i: usize| u8x32::from_array(loads[i][j]) & keep[i];
            *out = (1..N).fold(load(0), |all, i| all | load(i)).to_array();
        }
    }

    // Interleave the low or the high elements of both halves of two vectors,
    // for each of the given positions. Compilers make one instruction of it.
    macro_rules! zip {
        ($name:ident, $t:ty, $half:literal, $($i:literal)*) => {
            #[inline(always)]
            fn $name(a: u8x32, b: u8x32, high: bool) -> u8x32 {
                let (a, b): ([$t; 2 * $half], [$t; 2 * $half]) = (cast(a), cast(b));
                let low = if high { $half / 2 } else { 0 };
                let up = low + $half;
                let out: [$t; 2 * $half] =
                    [$(a[low + $i], b[low + $i],)* $(a[up + $i], b[up + $i],)*];
                cast(out)
            }
        };
    }
    zip!(zip8, u8, 16, 0 1 2 3 4 5 6 7);
    zip!(zip16, u16, 8, 0 1 2 3);
    zip!(zip32, u32, 4, 0 1);

    #[inline(always)]
    pub(super) fn transpose<const N: usize>(planes: &Planes, out: &mut [u64; STARTS]) {
        // The order of pairs of starts after which the steps within halves end
        // with consecutive codes. Hidden like the zeros, since compilers would
        // otherwise turn the steps into more and smaller ones.
        let order = black_box(u32x8::from_array([0, 2, 4, 6, 1, 3, 5, 7]));
        let zero = black_box(u8x32::splat(0));
        for (j, out) in out.as_chunks_mut::<32>().0.iter_mut().enumerate() {
            let plane = |m: usize| u8x32::from_array(planes[m].as_chunks().0[j]);
            let bytes = |m: usize, high| match m < N {
                true => cast(cast::<_, u32x8>(zip8(plane(m), plane(m + 1), high)).shuffle(order)),
                false => zero,
            };
            let out = out.as_chunks_mut::<4>().0;
            let mut join = |i: usize, pairs: [u8x32; 4], high| {
                let low = zip16(pairs[0], pairs[1], high);
                let up = zip16(pairs[2], pairs[3], high);
                out[2 * i] = cast(zip32(low, up, false));
                out[2 * i + 1] = cast(zip32(low, up, true));
            };
            let pairs = [
                bytes(0, false),
                bytes(2, false),
                bytes(4, false),
                bytes(6, false),
            ];
            join(0, pairs, false);
            join(2, pairs, true);
            let pairs = [
                bytes(0, true),
                bytes(2, true),
                bytes(4, true),
                bytes(6, true),
            ];
            join(1, pairs, false);
            join(3, pairs, true);
        }
    }
}

#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "avx2"))]
use avx2::{gather, transpose};

#[cfg(all(
    feature = "simd",
    not(all(target_arch = "x86_64", target_feature = "avx2"))
))]
#[inline(always)]
fn gather<const N: usize>(slice: &Slice, grams: &[u8], out: &mut [u8; STARTS]) {
    use wide::u8x16;
    let loads: [&[[u8; 16]; STARTS / 16]; N] = core::array::from_fn(|i| {
        let load = &grams[slice.terms[i].at..][..STARTS];
        load.as_chunks().0.try_into().unwrap()
    });
    let keep: [u8x16; N] = core::array::from_fn(|i| u8x16::splat(slice.terms[i].keep));
    for (j, out) in out.as_chunks_mut::<16>().0.iter_mut().enumerate() {
        let load = |i: usize| u8x16::from_array(loads[i][j]);
        let first = load(0) & keep[0];
        let all = (1..N).fold(first, |all, i| keep[i].bitselect(load(i), all));
        *out = all.to_array();
    }
}

#[cfg(not(feature = "simd"))]
#[inline(always)]
fn gather<const N: usize>(slice: &Slice, grams: &[u8], out: &mut [u8; STARTS]) {
    let loads: [&[u8; STARTS]; N] =
        core::array::from_fn(|i| grams[slice.terms[i].at..].first_chunk().unwrap());
    let keep: [u8; N] = core::array::from_fn(|i| slice.terms[i].keep);
    for (j, out) in out.iter_mut().enumerate() {
        *out = (0..N).fold(0, |all, i| all | loads[i][j] & keep[i]);
    }
}

/// Join the first `N` planes to codes. The others count as zero.
#[cfg(all(
    feature = "simd",
    not(all(target_arch = "x86_64", target_feature = "avx2"))
))]
#[inline(always)]
fn transpose<const N: usize>(planes: &Planes, out: &mut [u64; STARTS]) {
    use wide::{bytemuck::cast, u8x16, u16x8, u32x4};
    let bytes = |a: u8x16, b| [a.interleave_low(b), a.interleave_high(b)].map(cast);
    let pairs = |a: u16x8, b| [a.interleave_low(b), a.interleave_high(b)].map(cast);
    let words = |a: u32x4, b| [a.interleave_low(b), a.interleave_high(b)].map(cast);
    for (j, out) in out.as_chunks_mut::<16>().0.iter_mut().enumerate() {
        let load = |m: usize| match m < N {
            true => u8x16::from_array(planes[m].as_chunks().0[j]),
            false => u8x16::splat(0),
        };
        let joined = [0, 2, 4, 6].map(|m| bytes(load(m), load(m + 1)));
        for (half, out) in out.as_chunks_mut::<8>().0.iter_mut().enumerate() {
            let low = pairs(joined[0][half], joined[1][half]);
            let high = pairs(joined[2][half], joined[3][half]);
            for (quarter, out) in out.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                let codes: [[u64; 2]; 2] = words(low[quarter], high[quarter]);
                *out = [codes[0][0], codes[0][1], codes[1][0], codes[1][1]];
            }
        }
    }
}

#[cfg(not(feature = "simd"))]
#[inline(always)]
fn transpose<const N: usize>(planes: &Planes, out: &mut [u64; STARTS]) {
    for (j, out) in out.iter_mut().enumerate() {
        *out = (0..N).fold(0, |code, m| code | u64::from(planes[m][j]) << (8 * m));
    }
}

/// The four bases from every start as one byte, for each strand, with one
/// flag per base.
#[derive(Debug)]
pub(super) struct Grams<'a, const STRANDS: usize> {
    pub(super) strands: [&'a mut [[u8; STARTS]]; STRANDS],
    pub(super) flags: &'a mut [u128],
    /// The last byte of the previous block.
    last: u8,
}

impl<'a, const STRANDS: usize> Grams<'a, STRANDS> {
    /// Blocks that hold the windows of `span` bases at `step` batches.
    pub(super) fn blocks(span: usize, step: usize) -> usize {
        step + (span + LEAD).div_ceil(STARTS)
    }

    pub(super) fn new(strands: [&'a mut [[u8; STARTS]]; STRANDS], flags: &'a mut [u128]) -> Self {
        Self {
            strands,
            flags,
            last: 0,
        }
    }

    /// Move on by `step` batches to `pos`, keeping what is known about the
    /// rest, or begin a record if `pos` is zero.
    pub(super) fn fill<F: Format>(&mut self, record: &Record<'_>, pos: usize, step: usize) {
        let mut from = 0;
        if pos != 0 {
            for strand in &mut self.strands {
                strand.copy_within(step.., 0);
            }
            self.flags.copy_within(step.., 0);
            from = self.flags.len() - step;
        }
        for i in from..self.flags.len() {
            let at = pos + STARTS * i;
            if at >= record.len() + LEAD {
                self.flags[i..].fill(0);
                return;
            }
            // One more byte in front, for the words across the seam.
            let mut bytes = [self.last; STARTS / 4 + 1];
            let (digits, flags) = block(*record, at);
            bytes[1..].copy_from_slice(&digits);
            self.last = digits[STARTS / 4 - 1];
            self.flags[i] = flags;
            for (reverse, strand) in self.strands.iter_mut().enumerate() {
                let reverse = reverse == 1;
                let turned = bytes.map(|byte| turn::<F>(byte, reverse));
                if low_first::<F>(reverse) {
                    spread::<true>(&turned, &mut strand[i]);
                } else {
                    spread::<false>(&turned, &mut strand[i]);
                }
            }
        }
    }
}

/// Four native digits as those of `F` on one strand, first base in the low
/// bits if that strand needs it.
#[inline(always)]
fn turn<F: Format>(byte: u8, reverse: bool) -> u8 {
    let native = if reverse { !byte } else { byte };
    let digits = match F::ENCODING {
        Encoding::Acgt => native,
        Encoding::Actg => native ^ (native >> 1 & 0x55),
    };
    if low_first::<F>(reverse) {
        let nibbles = digits.rotate_left(4);
        (nibbles & 0x33) << 2 | nibbles >> 2 & 0x33
    } else {
        digits
    }
}

/// All words of four from packed bases, starting with the first byte.
#[inline(always)]
fn spread<const LOW: bool>(bytes: &[u8; STARTS / 4 + 1], out: &mut [u8; STARTS]) {
    for (i, out) in out.as_chunks_mut::<4>().0.iter_mut().enumerate() {
        let (a, b) = (bytes[i], bytes[i + 1]);
        *out = if LOW {
            [a, a >> 2 | b << 6, a >> 4 | b << 4, a >> 6 | b << 2]
        } else {
            [a, a << 2 | b >> 6, a << 4 | b >> 4, a << 6 | b >> 2]
        };
    }
}
