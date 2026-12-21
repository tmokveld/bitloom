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
}

impl Pair {
    #[inline(always)]
    pub(crate) fn splat(word: u64) -> Self {
        Self::new([word; 2])
    }
}
