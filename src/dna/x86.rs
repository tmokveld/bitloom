//! Packing with one multiplication per vector.
//!
//! The digits of four bases are the bytes of a 32-bit lane. `dot` multiplies
//! both halves of it and adds the products, which puts copies of the four
//! digits side by side in its second byte. No two copies overlap, so nothing
//! carries into that byte. The other copies fall outside of it.
use crate::format::{Encoding, Format, lsb};

#[cfg(target_feature = "avx2")]
pub(super) use avx2::{pack, pack128};
#[cfg(not(target_feature = "avx2"))]
pub(super) use sse2::{pack, pack128};

/// The digit of each letter, by its low four bits.
const fn digits<F: Format>() -> [u8; 16] {
    match F::ENCODING {
        Encoding::Acgt => [0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
        Encoding::Actg => [0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0],
    }
}

/// The letter with the same low four bits. A byte with bit five set never
/// equals the zero of the other entries.
const LETTERS: [u8; 16] = *b"\0a\0ct\0\0g\0\0\0\0\0\0\0\0";

/// Factors for the first and the last two digits of four.
const fn factors<F: Format>() -> [i16; 2] {
    if lsb::<F>() {
        [1 << 8 | 1 << 2, 1 << 12 | 1 << 6]
    } else {
        [1 << 14 | 1 << 4, 1 << 10 | 1]
    }
}

/// 16 bases at a time. The flags cost too little to branch on them.
#[cfg(not(target_feature = "avx2"))]
mod sse2 {
    use super::{LETTERS, digits, factors};
    use crate::format::{AcgtMsb, Encoding, Format};
    use wide::bytemuck::cast;
    use wide::{i16x8, i32x4, i32x8, u8x16, u16x8};

    /// The digits of 16 bases, zero for a break, and one flag for each.
    /// Without `CHECK` all count as valid, and other bytes have any digit.
    #[inline(always)]
    fn classify<F: Format, const CHECK: bool>(bytes: &[u8; 16]) -> (u8x16, u32) {
        let x = u8x16::from_array(*bytes) | const { u8x16::splat(32) };
        if cfg!(target_feature = "ssse3") {
            let index = x & const { u8x16::splat(15) };
            let digits = const { u8x16::from_array(digits::<F>()) }.shuffle(index);
            if !CHECK {
                return (digits, 0xffff);
            }
            let live = x.simd_eq(const { u8x16::from_array(LETTERS) }.shuffle(index));
            return (digits & live, live.to_bitmask());
        }
        // Baseline x86-64 has compares but no byte shuffle.
        let [a, c, g, t] = [b'a', b'c', b'g', b't'].map(|letter| x.simd_eq(u8x16::splat(letter)));
        let (low, high) = match F::ENCODING {
            Encoding::Acgt => (c | t, g | t),
            Encoding::Actg => (c | g, g | t),
        };
        let digits = low & const { u8x16::splat(1) } | high & const { u8x16::splat(2) };
        let live = if CHECK {
            (a | c | g | t).to_bitmask()
        } else {
            0xffff
        };
        (digits, live)
    }

    /// Four digits at a time, as 32-bit integers.
    #[inline(always)]
    fn fours<F: Format>(digits: u8x16) -> i32x4 {
        let factors = const {
            let [a, b] = factors::<F>();
            i16x8::from_array([a, b, a, b, a, b, a, b])
        };
        let sums: u16x8 = cast(cast::<_, i16x8>(digits).dot(factors));
        cast(sums >> 8u32)
    }

    /// The bytes of 64 bases, and one flag for each.
    #[inline(always)]
    fn pack64<F: Format, const CHECK: bool>(bytes: &[u8; 64]) -> ([u8; 16], u64) {
        let parts = [0, 1, 2, 3].map(|i| classify::<F, CHECK>(&bytes.as_chunks().0[i]));
        // No value is above 255, so neither step saturates.
        let words = |i: usize| {
            let pair = [parts[i].0, parts[i + 1].0].map(fours::<F>);
            i16x8::from_i32x8_saturate(cast::<_, i32x8>(pair))
        };
        let flags = |i: usize| u64::from(parts[i].1) << (16 * i);
        (
            u8x16::narrow_i16x8(words(0), words(2)).to_array(),
            flags(0) | flags(1) | flags(2) | flags(3),
        )
    }

    #[inline]
    pub(in crate::dna) fn pack(bytes: &[u8; 32]) -> (u64, u32) {
        let halves = bytes.as_chunks().0;
        let (a, live) = classify::<AcgtMsb, true>(&halves[0]);
        let (b, more) = classify::<AcgtMsb, true>(&halves[1]);
        let pair = [a, b].map(fours::<AcgtMsb>);
        let words = i16x8::from_i32x8_saturate(cast::<_, i32x8>(pair));
        let bytes = u8x16::narrow_i16x8(words, words).to_array();
        (
            u64::from_be_bytes(bytes.as_chunks().0[0]),
            live | more << 16,
        )
    }

    #[inline(always)]
    pub(in crate::dna) fn pack128<F: Format, const CHECK: bool>(
        bytes: &[u8; 128],
        _branch: bool,
    ) -> ([u8; 32], [u64; 2]) {
        let halves = bytes.as_chunks().0;
        let (a, live) = pack64::<F, CHECK>(&halves[0]);
        let (b, more) = pack64::<F, CHECK>(&halves[1]);
        (cast([a, b]), [live, more])
    }
}

/// 32 bases at a time. Bytes cannot move between the halves of a vector in one
/// step, so four vectors are interleaved and then transposed.
#[cfg(target_feature = "avx2")]
mod avx2 {
    use super::{LETTERS, digits, factors};
    use crate::format::{AcgtMsb, Format};
    use wide::bytemuck::cast;
    use wide::{i16x16, u8x32, u16x16, u32x8};

    const fn twice(half: [u8; 16]) -> u8x32 {
        let mut out = [0; 32];
        let mut i = 0;
        while i < 32 {
            out[i] = half[i % 16];
            i += 1;
        }
        u8x32::from_array(out)
    }

    #[inline(always)]
    fn classify<F: Format, const CHECK: bool>(bytes: &[u8; 32]) -> (u8x32, u32) {
        let x = u8x32::from_array(*bytes) | const { u8x32::splat(32) };
        let index = x & const { u8x32::splat(15) };
        let digits = const { twice(digits::<F>()) }.swizzle_half_relaxed(index);
        if !CHECK {
            return (digits, u32::MAX);
        }
        let live = x.simd_eq(const { twice(LETTERS) }.swizzle_half_relaxed(index));
        (digits & live, live.to_bitmask())
    }

    /// Four digits at a time, in the second byte of each 32-bit integer.
    #[inline(always)]
    fn sums<F: Format>(digits: u8x32) -> u32x8 {
        let factors = const {
            let [a, b] = factors::<F>();
            i16x16::from_array([a, b, a, b, a, b, a, b, a, b, a, b, a, b, a, b])
        };
        cast(cast::<_, i16x16>(digits).dot(factors))
    }

    #[inline(always)]
    fn second_byte(sums: u32x8) -> u32x8 {
        cast(cast::<_, u16x16>(sums) >> 8u32)
    }

    #[inline]
    pub(in crate::dna) fn pack(bytes: &[u8; 32]) -> (u64, u32) {
        let (digits, live) = classify::<AcgtMsb, true>(bytes);
        // The last byte first, for a big-endian integer.
        const LAST: u8x32 = twice([13, 9, 5, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        const JOIN: u32x8 = u32x8::from_array([4, 0, 0, 0, 0, 0, 0, 0]);
        let bytes: u8x32 = cast(sums::<AcgtMsb>(digits));
        let bytes: u32x8 = cast(bytes.swizzle_half_relaxed(LAST));
        let [word, ..]: [u64; 4] = cast(bytes.shuffle(JOIN));
        (word, live)
    }

    #[inline(always)]
    pub(in crate::dna) fn pack128<F: Format, const CHECK: bool>(
        bytes: &[u8; 128],
        _branch: bool,
    ) -> ([u8; 32], [u64; 2]) {
        let parts = [0, 1, 2, 3].map(|i| classify::<F, CHECK>(&bytes.as_chunks().0[i]));
        let [a, b, c, d] = parts.map(|(digits, _)| sums::<F>(digits));
        const SECOND: u32x8 = u32x8::splat(0xff00);
        let first = second_byte(a) | b & SECOND;
        let last = second_byte(c) | d & SECOND;
        let mixed: u8x32 = cast(first | last << 16u32);
        // Byte i of each 32-bit integer is from vector i.
        const ROWS: u8x32 = twice([0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15]);
        const JOIN: u32x8 = u32x8::from_array([0, 4, 1, 5, 2, 6, 3, 7]);
        let rows: u32x8 = cast(mixed.swizzle_half_relaxed(ROWS));
        let flags = |i: usize| u64::from(parts[i].1) | u64::from(parts[i + 1].1) << 32;
        (cast(rows.shuffle(JOIN)), [flags(0), flags(2)])
    }
}
