//! Samples: about one in `n` different keys, chosen by a hash of the key alone.
//!
//! A [`Sample`] keeps a key if its hash is small enough. The rest of the record has no
//! part in that. So two records keep the same ones of the keys that they share, and what
//! part of their keys they share can be estimated from the samples. This is also known as
//! FracMinHash. It works with the keys of every scan in this crate.
//!
//! ```
//! use bitloom::{hash::Mix, kmer::DnaKmerScanner, sample::Sample};
//! use std::collections::HashSet;
//! let scanner = DnaKmerScanner::new(5)?;
//! let sample = Sample::one_in(3)?;
//! let keys = |record: &str| {
//!     let mut keys = HashSet::with_hasher(Mix);
//!     scanner.scan_canonical(record, |_, key, _| {
//!         if sample.keeps(key.bits()) {
//!             keys.insert(key);
//!         }
//!     });
//!     keys
//! };
//! // The second record is the reverse complement of the first, with another base.
//! let a = keys("ACGTGCTCAGAGACTCAGAGGA");
//! let b = keys("TCCTCTGAGTCTCTGAGCTCGT");
//! // They share 11 of the 15 keys of the first, and 3 of its 4 in the sample.
//! assert_eq!((a.len(), b.len(), a.intersection(&b).count()), (4, 3, 3));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Choice
//!
//! A sample of one in `n` keeps exactly the keys with
//!
//! ```text
//! mix64(key + 0x9e3779b97f4a7c15 modulo 2^64) <= floor((2^64 - 1) / n)
//! ```
//!
//! where [`mix64`] is the function in [`hash`](crate::hash). This is part of the
//! interface, so samples can be stored. It follows that
//!
//! - every place of a key is kept or none is. Repeats stay as frequent as they are.
//! - there is no limit on the gap between two keys that are kept. Use
//!   [minimizers](crate::minimizer) if every stretch of some length needs one.
//! - one in 1000 is a part of one in 100. To compare two samples, reduce the larger one
//!   with the [`Sample`] of the smaller.
//! - a key and its reverse complement are different keys. Canonical keys give the same
//!   sample for both strands.
//!
//! Compare only samples of keys from the same method, with the same length or mask and
//! the same [`format`](mod@crate::format). Other programs use other hashes, and their
//! samples cannot be compared with these.
//!
//! # Speed
//!
//! If few keys are kept, a condition in the callback is best. With one in ten or more,
//! processors often guess wrong whether the next key is kept. The more are kept, the
//! faster it then is to write every key to a buffer and to advance by
//! `usize::from(sample.keeps(key))`.

use crate::hash::mix64;
use core::fmt;

/// A share that a sample cannot have.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// One in zero.
    Zero,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Zero => write!(f, "a sample cannot keep one in 0 keys"),
        }
    }
}

impl core::error::Error for Error {}

/// Which keys to keep. See the [module](self) for the choice and what follows from it.
///
/// A sample thins spaced seeds too. These find more distant sequences than contiguous
/// words:
///
/// ```
/// use bitloom::sample::Sample;
/// use bitloom::spaced::{SpacedScanner, StrandPolicy};
/// let scanner = SpacedScanner::new(["110101"])?;
/// let sample = Sample::one_in(4)?;
/// let mut hits = Vec::new();
/// scanner.scan_canonical("ACGTGCTCAGAGACTCAGAGGA", StrandPolicy::Both, |start, _, key, _| {
///     if sample.keeps(key) {
///         hits.push((start, key));
///     }
/// });
/// assert_eq!(hits, [(2, 133), (8, 41), (15, 66), (16, 40)]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Sample {
    /// Largest hash of a key that is kept.
    limit: u64,
}

impl Sample {
    /// Keep about one in `n` different keys, and with `n` of one every key.
    ///
    /// # Errors
    /// Returns [`Error::Zero`] if `n` is zero.
    pub const fn one_in(n: u64) -> Result<Self, Error> {
        match u64::MAX.checked_div(n) {
            Some(limit) => Ok(Self { limit }),
            None => Err(Error::Zero),
        }
    }

    /// The inclusive upper bound stored in a seed index.
    pub(crate) fn limit(self) -> u64 {
        self.limit
    }

    /// Some bounds cannot come from any denominator. The largest candidate
    /// for a positive bound L is floor(MAX/L). Check it in the forward direction.
    pub(crate) fn from_limit(limit: u64) -> Option<Self> {
        let sample = Self::one_in(u64::MAX.checked_div(limit)?).ok()?;
        (sample.limit == limit).then_some(sample)
    }

    /// Whether the sample has this key, such as the bits of a k-mer or a spaced word.
    #[inline]
    pub const fn keeps(self, key: u64) -> bool {
        // `mix64` keeps zero, the key of a run of A, which every sample would then have. It
        // also is the hash of `Mix`, so in such a map all keys of a sample would be close.
        mix64(key.wrapping_add(0x9e37_79b9_7f4a_7c15)) <= self.limit
    }
}

#[cfg(test)]
mod tests;
