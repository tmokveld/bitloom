//! Two 64-bit lanes. A vector where the `simd` feature supports the target,
//! otherwise two scalars.

#[cfg(feature = "simd")]
type Repr = wide::u64x2;
#[cfg(not(feature = "simd"))]
type Repr = [u64; 2];

#[derive(Clone, Copy)]
pub(crate) struct Pair(Repr);

#[cfg(feature = "simd")]
impl Pair {
    #[inline(always)]
    pub(crate) fn new(lanes: [u64; 2]) -> Self {
        Self(Repr::from_array(lanes))
    }

    #[inline(always)]
    pub(crate) fn get(self) -> [u64; 2] {
        self.0.to_array()
    }

    #[inline(always)]
    pub(crate) fn shl(self, bits: u32) -> Self {
        Self(self.0 << bits)
    }

    #[inline(always)]
    pub(crate) fn shr(self, bits: u32) -> Self {
        Self(self.0 >> bits)
    }

    #[inline(always)]
    pub(crate) fn and(self, other: Self) -> Self {
        Self(self.0 & other.0)
    }

    #[inline(always)]
    pub(crate) fn or(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    /// Bits of `yes` where `self` is set and of `no` elsewhere.
    #[inline(always)]
    pub(crate) fn choose(self, yes: Self, no: Self) -> Self {
        Self(self.0.bitselect(yes.0, no.0))
    }

    /// The smaller of each lane, unsigned.
    #[inline(always)]
    pub(crate) fn min(self, other: Self) -> Self {
        Self(self.0.simd_gt(other.0)).choose(other, self)
    }
}

#[cfg(not(feature = "simd"))]
impl Pair {
    #[inline(always)]
    pub(crate) fn new(lanes: [u64; 2]) -> Self {
        Self(lanes)
    }

    #[inline(always)]
    pub(crate) fn get(self) -> [u64; 2] {
        self.0
    }

    #[inline(always)]
    pub(crate) fn shl(self, bits: u32) -> Self {
        Self(self.0.map(|x| x << bits))
    }

    #[inline(always)]
    pub(crate) fn shr(self, bits: u32) -> Self {
        Self(self.0.map(|x| x >> bits))
    }

    #[inline(always)]
    pub(crate) fn and(self, other: Self) -> Self {
        Self([self.0[0] & other.0[0], self.0[1] & other.0[1]])
    }

    #[inline(always)]
    pub(crate) fn or(self, other: Self) -> Self {
        Self([self.0[0] | other.0[0], self.0[1] | other.0[1]])
    }

    /// Bits of `yes` where `self` is set and of `no` elsewhere.
    #[inline(always)]
    pub(crate) fn choose(self, yes: Self, no: Self) -> Self {
        let pick = |i: usize| no.0[i] ^ ((no.0[i] ^ yes.0[i]) & self.0[i]);
        Self([pick(0), pick(1)])
    }

    /// The smaller of each lane, unsigned.
    #[inline(always)]
    pub(crate) fn min(self, other: Self) -> Self {
        Self([self.0[0].min(other.0[0]), self.0[1].min(other.0[1])])
    }
}

impl Pair {
    #[inline(always)]
    pub(crate) fn splat(word: u64) -> Self {
        Self::new([word; 2])
    }
}

#[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
impl Pair {
    /// The little-endian word at `byte` of each plane, for `byte <= 8`.
    #[inline(always)]
    pub(crate) fn columns(planes: [&[u8; 16]; 2], byte: usize) -> Self {
        use wide::{ShuffleExt, u8x16};
        const INDICES: [[u8; 16]; 9] = {
            let mut table = [[0; 16]; 9];
            let mut i = 0;
            while i < 9 * 16 {
                let (byte, lane) = (i / 16, i % 16 / 8);
                table[byte][i % 16] = (16 * lane + byte + i % 8) as u8;
                i += 1;
            }
            table
        };
        let planes = planes.map(|plane| u8x16::from_array(*plane));
        let bytes = planes.shuffle(u8x16::from_array(INDICES[byte])).to_array();
        let half = |i: usize| u64::from_le_bytes(bytes.as_chunks::<8>().0[i]);
        Self::new([half(0), half(1)])
    }
}
