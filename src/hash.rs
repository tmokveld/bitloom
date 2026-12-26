//! Hashers for tables keyed by k-mers or their codes.
//!
//! Neighboring k-mers differ by a shift, so their raw bits cluster. [`Mix`]
//! spreads them with a few multiplications. It is not resistant to chosen
//! keys. Keep the standard hasher for untrusted input.
//!
//! ```
//! use bitloom::{hash::Mix, kmer::DnaKmers};
//! use std::collections::HashMap;
//! let mut counts = HashMap::with_hasher(Mix);
//! for (_, word) in DnaKmers::new(b"ACACA", 2)? {
//!     *counts.entry(word).or_insert(0) += 1;
//! }
//! assert_eq!(counts.len(), 2);
//! # Ok::<(), bitloom::kmer::Error>(())
//! ```

use core::hash::{BuildHasher, Hasher};

/// The SplitMix64 finalizer, a bijection on 64-bit words.
// The checksums of `postings` in files use it, so it must stay as it is.
#[inline]
pub const fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Builds hashers that pass every word through [`mix64`].
#[derive(Clone, Copy, Debug, Default)]
pub struct Mix;

/// Builds hashers that keep the bits of the key. Use only for codes that
/// are already evenly distributed, such as the output of [`mix64`].
#[derive(Clone, Copy, Debug, Default)]
pub struct Identity;

/// State of one hash. Created by [`Mix`] or [`Identity`].
#[derive(Clone, Copy, Debug)]
pub struct WordHasher<const MIX: bool>(u64);

impl BuildHasher for Mix {
    type Hasher = WordHasher<true>;
    #[inline]
    fn build_hasher(&self) -> Self::Hasher {
        WordHasher(0)
    }
}

impl BuildHasher for Identity {
    type Hasher = WordHasher<false>;
    #[inline]
    fn build_hasher(&self) -> Self::Hasher {
        WordHasher(0)
    }
}

impl<const MIX: bool> Hasher for WordHasher<MIX> {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }

    #[inline]
    fn write_u64(&mut self, word: u64) {
        // Rotate first so that a second field cannot cancel the first.
        let state = self.0.rotate_left(29) ^ word;
        self.0 = if MIX { mix64(state) } else { state };
    }

    #[inline]
    fn write_u8(&mut self, byte: u8) {
        self.write_u64(byte.into());
    }

    #[inline]
    fn write_usize(&mut self, word: usize) {
        self.write_u64(word as u64);
    }

    fn write(&mut self, bytes: &[u8]) {
        let (words, tail) = bytes.as_chunks::<8>();
        for &word in words {
            self.write_u64(u64::from_le_bytes(word));
        }
        if !tail.is_empty() {
            let mut last = [0; 8];
            last[..tail.len()].copy_from_slice(tail);
            self.write_u64(u64::from_le_bytes(last));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BuildHasher, Identity, Mix, mix64};
    use crate::kmer::DnaKmer;

    #[test]
    fn hashes_depend_on_code_and_length() {
        // Reference output of SplitMix64 from seed zero.
        assert_eq!(mix64(0x9e37_79b9_7f4a_7c15), 0xe220_a839_7b1d_cdaf);
        assert_eq!(Mix.hash_one(5u64), mix64(5));
        assert_eq!(Identity.hash_one(5u64), 5);
        let word = |bases: &[u8]| DnaKmer::encode(bases).unwrap();
        assert_ne!(Mix.hash_one(word(b"A")), Mix.hash_one(word(b"AA")));
        assert_ne!(
            Mix.hash_one(b"12345678".as_slice()),
            Mix.hash_one(b"12345679".as_slice())
        );
        assert_ne!(Mix.hash_one("abc"), Mix.hash_one("abd"));
        // Low and high bits of neighboring words both spread.
        let mut low = [0; 64];
        let mut high = [0; 64];
        for bits in 0..4096u64 {
            let hash = Mix.hash_one(DnaKmer::from_bits(bits, 6).unwrap());
            low[hash as usize % 64] += 1;
            high[(hash >> 58) as usize] += 1;
        }
        assert!(low.iter().chain(&high).all(|n| (30..=110).contains(n)));
    }
}
