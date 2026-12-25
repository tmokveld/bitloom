//! Eight lanes at once for builds without the `simd` feature. Compilers turn
//! most of this into vectors.

use super::lanes::{ROOM, append_each};
use core::ops::{Add, AddAssign, BitAnd, BitOr, BitXor, Mul, Not, Shl, Shr, Sub};
use core::ops::{BitAndAssign, BitOrAssign, ShlAssign, ShrAssign, SubAssign};

#[derive(Clone, Copy, Debug)]
#[repr(align(32))]
pub(super) struct V([u32; 8]);

/// Positions of eight elements.
#[derive(Clone, Copy)]
pub(super) struct P([u16; 8]);

#[inline(always)]
pub(super) const fn splat(x: u32) -> V {
    V([x; 8])
}

impl V {
    pub(super) const ZERO: Self = splat(0);

    #[inline(always)]
    pub(super) const fn from_array(x: [u32; 8]) -> Self {
        Self(x)
    }

    #[inline(always)]
    fn zip(mut self, other: Self, f: impl Fn(u32, u32) -> u32) -> Self {
        for i in 0..8 {
            self.0[i] = f(self.0[i], other.0[i]);
        }
        self
    }

    #[inline(always)]
    pub(super) fn min(self, other: Self) -> Self {
        self.zip(other, u32::min)
    }

    #[inline(always)]
    pub(super) fn max(self, other: Self) -> Self {
        self.zip(other, u32::max)
    }

    /// All ones in equal lanes.
    #[inline(always)]
    pub(super) fn simd_eq(self, other: Self) -> Self {
        self.zip(other, |a, b| u32::from(a == b).wrapping_neg())
    }

    /// Bits of `ones` where this has ones, otherwise those of `zeros`.
    #[inline(always)]
    pub(super) fn bitselect(self, ones: Self, zeros: Self) -> Self {
        (self & ones) | (!self & zeros)
    }
}

macro_rules! operators {
    ($type:ty: $($trait:ident $method:ident $f:expr;)+) => {$(
        impl $trait for $type {
            type Output = Self;
            #[inline(always)]
            fn $method(self, other: Self) -> Self {
                self.zip(other, $f)
            }
        }
    )+};
}

operators! {
    V:
    Add add u32::wrapping_add;
    Sub sub u32::wrapping_sub;
    Mul mul u32::wrapping_mul;
    BitAnd bitand |a, b| a & b;
    BitOr bitor |a, b| a | b;
    BitXor bitxor |a, b| a ^ b;
}

impl Not for V {
    type Output = Self;
    #[inline(always)]
    fn not(self) -> Self {
        self ^ const { splat(u32::MAX) }
    }
}

impl Shl<u32> for V {
    type Output = Self;
    #[inline(always)]
    fn shl(self, by: u32) -> Self {
        self.zip(self, |x, _| x << by)
    }
}

impl Shr<u32> for V {
    type Output = Self;
    #[inline(always)]
    fn shr(self, by: u32) -> Self {
        self.zip(self, |x, _| x >> by)
    }
}

impl AddAssign for V {
    #[inline(always)]
    fn add_assign(&mut self, other: Self) {
        *self = *self + other;
    }
}

impl SubAssign for V {
    #[inline(always)]
    fn sub_assign(&mut self, other: Self) {
        *self = *self - other;
    }
}

impl BitAndAssign for V {
    #[inline(always)]
    fn bitand_assign(&mut self, other: Self) {
        *self = *self & other;
    }
}

impl ShlAssign<u32> for V {
    #[inline(always)]
    fn shl_assign(&mut self, by: u32) {
        *self = *self << by;
    }
}

impl ShrAssign<u32> for V {
    #[inline(always)]
    fn shr_assign(&mut self, by: u32) {
        *self = *self >> by;
    }
}

impl P {
    pub(super) const ZERO: Self = Self([0; 8]);

    #[inline(always)]
    pub(super) const fn splat(x: u16) -> Self {
        Self([x; 8])
    }

    #[inline(always)]
    pub(super) const fn from_array(x: [u16; 8]) -> Self {
        Self(x)
    }

    #[inline(always)]
    pub(super) const fn to_array(self) -> [u16; 8] {
        self.0
    }

    #[inline(always)]
    fn zip(mut self, other: Self, f: impl Fn(u16, u16) -> u16) -> Self {
        for i in 0..8 {
            self.0[i] = f(self.0[i], other.0[i]);
        }
        self
    }

    /// All ones in equal lanes.
    #[inline(always)]
    pub(super) fn simd_eq(self, other: Self) -> Self {
        self.zip(other, |a, b| u16::from(a == b).wrapping_neg())
    }

    /// Whether a lane has its highest bit.
    #[inline(always)]
    pub(super) fn any(self) -> bool {
        self.0.iter().fold(0, |any, x| any | x) >> 15 != 0
    }
}

operators! {
    P:
    Add add u16::wrapping_add;
    Sub sub u16::wrapping_sub;
    BitAnd bitand |a, b| a & b;
    BitOr bitor |a, b| a | b;
}

impl Not for P {
    type Output = Self;
    #[inline(always)]
    fn not(self) -> Self {
        self.zip(self, |a, _| !a)
    }
}

impl BitAndAssign for P {
    #[inline(always)]
    fn bitand_assign(&mut self, other: Self) {
        *self = *self & other;
    }
}

impl BitOrAssign for P {
    #[inline(always)]
    fn bitor_assign(&mut self, other: Self) {
        *self = *self | other;
    }
}

/// The low halves of all lanes.
#[inline(always)]
pub(super) fn positions(x: V) -> P {
    P(x.0.map(|x| x as u16))
}

/// See [`append_each`].
#[inline(always)]
pub(super) fn append_columns<const BREAKS: bool>(
    last: P,
    rows: [P; 8],
    out: &mut [[u16; ROOM]; 8],
    n: &mut [usize; 8],
) {
    append_each::<BREAKS>(last.0, rows.map(|x| x.0), out, n);
}
