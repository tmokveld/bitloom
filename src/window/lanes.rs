//! Two 64-bit lanes. A vector where the `simd` feature supports the target,
//! otherwise two scalars. Also scalars on x86-64: SSE2 cannot compare 64-bit
//! lanes, and with AVX2 compilers combine four scalars into one vector.

#[cfg(all(feature = "simd", not(target_arch = "x86_64")))]
type Repr = wide::u64x2;
#[cfg(any(not(feature = "simd"), target_arch = "x86_64"))]
type Repr = [u64; 2];

#[derive(Clone, Copy)]
pub(crate) struct Pair(Repr);

#[cfg(all(feature = "simd", not(target_arch = "x86_64")))]
impl Pair {
    #[inline(always)]
    pub(crate) fn new(lanes: [u64; 2]) -> Self {
        Self(Repr::from_array(lanes))
    }

    #[inline(always)]
    pub(crate) fn get(self) -> [u64; 2] {
        self.0.to_array()
    }

    /// The smaller of each lane, unsigned.
    #[inline(always)]
    pub(crate) fn min(self, other: Self) -> Self {
        Self(self.0.simd_gt(other.0).bitselect(other.0, self.0))
    }
}

#[cfg(any(not(feature = "simd"), target_arch = "x86_64"))]
impl Pair {
    #[inline(always)]
    pub(crate) fn new(lanes: [u64; 2]) -> Self {
        Self(lanes)
    }

    #[inline(always)]
    pub(crate) fn get(self) -> [u64; 2] {
        self.0
    }

    /// The smaller of each lane, unsigned.
    #[inline(always)]
    pub(crate) fn min(self, other: Self) -> Self {
        Self([self.0[0].min(other.0[0]), self.0[1].min(other.0[1])])
    }
}

impl Pair {
    #[inline(always)]
    pub(crate) fn read(words: &[u64], at: usize) -> Self {
        Self::new(*words[at..].first_chunk().unwrap())
    }
}

/// The word at `byte` of each plane, for `byte <= 8`, little-endian or with
/// `BIG` big-endian. One table lookup reads both from registers.
#[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
#[inline(always)]
pub(crate) fn columns<const BIG: bool>(planes: [&[u8; 16]; 2], byte: usize) -> wide::u64x2 {
    use wide::{ShuffleExt, u8x16};
    const fn indices(big: bool) -> [[u8; 16]; 9] {
        let mut table = [[0; 16]; 9];
        let mut i = 0;
        while i < 9 * 16 {
            let (byte, lane, j) = (i / 16, i % 16 / 8, i % 8);
            let j = if big { 7 - j } else { j };
            table[byte][i % 16] = (16 * lane + byte + j) as u8;
            i += 1;
        }
        table
    }
    const LITTLE: [[u8; 16]; 9] = indices(false);
    const BIG_ENDIAN: [[u8; 16]; 9] = indices(true);
    let table = if BIG { &BIG_ENDIAN } else { &LITTLE };
    let planes = [u8x16::from_array(*planes[0]), u8x16::from_array(*planes[1])];
    let bytes = planes.shuffle(u8x16::from_array(table[byte])).to_array();
    let words = bytes.as_chunks::<8>().0;
    wide::u64x2::from_array([u64::from_le_bytes(words[0]), u64::from_le_bytes(words[1])])
}
