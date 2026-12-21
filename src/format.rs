//! How a word of bases maps to bits.
//!
//! Bitloom stores and compares DNA as [`AcgtMsb`]. Other tools use other
//! conventions. Name one of the four formats to read or write their codes
//! directly, without converting each word afterwards.
//!
//! ```
//! use bitloom::format::{ActgMsb, AcgtLsb};
//! use bitloom::kmer::DnaKmer;
//! let word = DnaKmer::encode(b"ACG")?;
//! assert_eq!(word.bits(), 0b00_01_10);
//! assert_eq!(word.code::<AcgtLsb>(), 0b10_01_00);
//! assert_eq!(word.code::<ActgMsb>(), 0b00_01_11);
//! # Ok::<(), bitloom::kmer::Error>(())
//! ```

use core::fmt::Debug;
use core::hash::Hash;

/// The two-bit digit of each base.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Encoding {
    /// A=0, C=1, G=2, T=3. Complementary bases have complementary bits.
    Acgt,
    /// A=0, C=1, T=2, G=3, bits one and two of the ASCII letters.
    Actg,
}

/// Which end of the used bits holds the first base.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Layout {
    /// First base in the most significant used pair.
    Msb,
    /// First base in bits zero and one.
    Lsb,
}

mod sealed {
    pub trait Sealed {}
}

/// One of the four combinations of [`Encoding`] and [`Layout`]. Sealed.
pub trait Format:
    sealed::Sealed + Copy + Debug + Default + Eq + Hash + Send + Sync + 'static
{
    /// Digit of each base.
    const ENCODING: Encoding;
    /// Position of the first base.
    const LAYOUT: Layout;
}

macro_rules! formats {
    ($($(#[$doc:meta])* $name:ident: $encoding:ident, $layout:ident;)+) => {$(
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, Default, Eq, Hash, PartialEq)]
        pub struct $name;
        impl sealed::Sealed for $name {}
        impl Format for $name {
            const ENCODING: Encoding = Encoding::$encoding;
            const LAYOUT: Layout = Layout::$layout;
        }
    )+};
}

formats! {
    /// The native format. Codes of equal length sort like their spellings.
    AcgtMsb: Acgt, Msb;
    /// Alphabetical digits, first base in the low bits.
    AcgtLsb: Acgt, Lsb;
    /// ASCII-order digits, first base in the high bits.
    ActgMsb: Actg, Msb;
    /// ASCII-order digits, first base in the low bits.
    ActgLsb: Actg, Lsb;
}

const EVEN: u64 = 0x5555_5555_5555_5555;

/// Reverse the order of the 32 pairs, keeping the two bits of each.
#[inline(always)]
pub(crate) const fn reverse_pairs(bits: u64) -> u64 {
    let rev = bits.reverse_bits();
    ((rev & EVEN) << 1) | ((rev >> 1) & EVEN)
}

/// Exchange digits two and three where `F` does. An involution, so it
/// also recovers the native digits. Zero pairs stay zero.
#[inline(always)]
pub(crate) const fn recode<F: Format>(bits: u64) -> u64 {
    match F::ENCODING {
        Encoding::Acgt => bits,
        Encoding::Actg => bits ^ ((bits >> 1) & EVEN),
    }
}

/// Whether the first base of `F` is in the low bits.
#[inline(always)]
pub(crate) const fn lsb<F: Format>() -> bool {
    matches!(F::LAYOUT, Layout::Lsb)
}

/// Convert a word of `k` native pairs to `F` or back.
#[inline(always)]
pub(crate) const fn convert<F: Format>(bits: u64, k: u8) -> u64 {
    let bits = recode::<F>(bits);
    if lsb::<F>() {
        reverse_pairs(bits) >> (u64::BITS - 2 * k as u32)
    } else {
        bits
    }
}
