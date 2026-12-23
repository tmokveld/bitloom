//! Spaced words: k-mers that skip fixed positions of each window.
//!
//! A [`Mask`] names the kept positions. A [`SpacedScanner`] applies one or
//! more masks to every window of a record. Only kept positions matter: an
//! invalid base at a skipped one does not remove the hit.
//!
//! The reverse strand applies the **same mask** to the reverse complement
//! of the window. A record and its reverse complement therefore give the
//! same pairs, exchanged, at mirrored positions. For an asymmetric mask the
//! two strands keep different input bases. The reverse word is then not the
//! reverse complement of the forward word, and one can exist without the
//! other.
//!
//! ```
//! use bitloom::spaced::{SpacedScanner, StrandPolicy};
//! let scanner = SpacedScanner::new(["1101", "111"])?;
//! let mut hits = Vec::new();
//! scanner.scan(b"ACNTG", |pos, mask, code| hits.push((pos, mask, code)));
//! assert_eq!(hits, [(0, 0, 0b00_01_11)]);
//!
//! // Reversed, the window reads CANGT. Its first word under 1101 is CAG.
//! let mut both = 0;
//! scanner.scan_both(b"ACNTG", |_, _, forward, reverse| {
//!     both += usize::from(forward.is_some() && reverse.is_some());
//! });
//! assert_eq!(both, 0);
//! # Ok::<(), bitloom::spaced::Error>(())
//! ```

use core::fmt;

#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
mod extract;
mod mask;
mod scan;
mod slices;
#[cfg(test)]
mod tests;
pub use mask::Mask;
pub use scan::SpacedScanner;

/// An invalid mask, mask set or window.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The mask has no positions.
    EmptyMask,
    /// A character other than `0`, `1` and `*`, with its position.
    InvalidMask { position: usize, byte: u8 },
    /// The mask keeps no position.
    NoBases,
    /// The mask keeps more than 32 positions.
    TooManyBases { weight: usize },
    /// The scanner needs at least one mask.
    NoMasks,
    /// The window and the mask differ in length.
    WindowLength { len: usize, span: usize },
    /// A kept position of the window is not A, C, G or T.
    InvalidBase { position: usize, byte: u8 },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyMask => write!(f, "the mask is empty"),
            Self::InvalidMask { position, byte } => {
                write!(f, "invalid mask byte {byte:#04x} at position {position}")
            }
            Self::NoBases => write!(f, "the mask keeps no position"),
            Self::TooManyBases { weight } => {
                write!(f, "the mask keeps {weight} positions, more than 32")
            }
            Self::NoMasks => write!(f, "no masks given"),
            Self::WindowLength { len, span } => {
                write!(f, "window of {len} bases for a mask of span {span}")
            }
            Self::InvalidBase { position, byte } => {
                write!(f, "invalid DNA byte {byte:#04x} at position {position}")
            }
        }
    }
}

impl core::error::Error for Error {}

/// Which windows of an asymmetric mask have a canonical word. The policies
/// agree on records without breaks and for symmetric masks.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum StrandPolicy {
    /// Only windows where both strands are valid.
    Both,
    /// Also windows with one valid strand, whose word is then the result.
    Either,
}
