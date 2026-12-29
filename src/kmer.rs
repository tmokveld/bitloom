//! Contiguous DNA words of 1 through 32 bases.
//!
//! Only ASCII A, C, G and T in either case are bases. [`DnaKmer::encode`]
//! rejects any other byte. [`DnaKmers`] instead skips precisely the windows
//! containing it. Scan records separately; no headers or separators are parsed.
//! Use [`DnaKmerScanner`] to scan a whole ASCII record or a
//! [`PackedDnaView`](crate::dna::PackedDnaView).

use crate::format::{Format, convert, reverse_pairs};
use core::cmp::Ordering;
use core::fmt;
use core::iter::FusedIterator;

mod codes;
mod scanner;
pub use crate::block::Block;
pub use codes::CodeScanner;
pub use scanner::DnaKmerScanner;

const BASES: &[u8; 4] = b"ACGT";
const INVALID: u8 = 4;
const DIGITS: [u8; 256] = {
    let mut digits = [INVALID; 256];
    let mut i = 0;
    while i < BASES.len() {
        digits[BASES[i] as usize] = i as u8;
        digits[BASES[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    digits
};

/// An invalid DNA word, packed representation or scan width.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The requested length is outside `1..=32`.
    InvalidLength { k: usize },
    /// The first non-ACGT byte and its zero-based offset in the word.
    InvalidBase { position: usize, byte: u8 },
    /// A bit above the low `2*k` bits was set.
    ExcessBits { bits: u64, k: usize },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength { k } => write!(f, "DNA k-mer length {k} is outside 1..=32"),
            Self::InvalidBase { position, byte } => {
                write!(f, "invalid DNA byte {byte:#04x} at position {position}")
            }
            Self::ExcessBits { bits, k } => write!(f, "{bits:#x} does not fit in {k} DNA bases"),
        }
    }
}

impl core::error::Error for Error {}

/// Which orientation supplied a seed. Canonical scans choose the smaller
/// valid code in the format of the scan. Forward scans always report
/// [`Forward`](Self::Forward).
// The numbers are stored in postings files.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Strand {
    /// The forward orientation supplied the key.
    Forward = 0,
    /// The reverse complement supplied the key.
    Reverse = 1,
    /// Both orientations gave the same code. For a contiguous word this
    /// means a palindrome. For an asymmetric mask the window and the
    /// selected word can both differ from their reverse complements.
    Tie = 2,
}

#[inline]
fn checked_k(k: usize) -> Result<u8, Error> {
    if (1..=DnaKmer::MAX_K).contains(&k) {
        Ok(k as u8)
    } else {
        Err(Error::InvalidLength { k })
    }
}

fn padding(k: u8) -> u32 {
    u64::BITS - 2 * u32::from(k)
}

/// The smaller code and the strand it comes from. Set `tie` unless the codes are
/// known to differ.
#[inline(always)]
pub(crate) fn choose(forward: u64, reverse: u64, tie: bool) -> (u64, Strand) {
    if !cfg!(target_arch = "aarch64") {
        // Compilers for x86-64 make better vectors of this.
        let strand = if forward == reverse {
            Strand::Tie
        } else if forward > reverse {
            Strand::Reverse
        } else {
            Strand::Forward
        };
        return (forward.min(reverse), strand);
    }
    choose_once(forward, reverse, tie)
}

/// [`choose`] for codes that come one at a time.
#[inline(always)]
pub(crate) fn choose_once(forward: u64, reverse: u64, tie: bool) -> (u64, Strand) {
    // Both results from one comparison. Compilers do not see that a minimum and
    // `forward > reverse` need the same one, and the loops of a scan are
    // limited by instructions that use its flags.
    let less = forward < reverse;
    let strand = if tie && forward == reverse {
        Strand::Tie
    } else if less {
        Strand::Forward
    } else {
        Strand::Reverse
    };
    (if less { forward } else { reverse }, strand)
}

/// A packed DNA word. Equality and hashing include the length: `A` and `AA`
/// are distinct even though their packed bits are both zero.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct DnaKmer {
    bits: u64,
    k: u8,
}

impl DnaKmer {
    /// Maximum number of two-bit bases in one word.
    pub const MAX_K: usize = 32;

    /// Encode the entire slice, accepting either ASCII case.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] before inspecting bases if the length
    /// is outside `1..=32`, otherwise [`Error::InvalidBase`] at the first bad byte.
    ///
    /// ```
    /// use bitloom::kmer::DnaKmer;
    /// let word = DnaKmer::encode(b"aCgT")?;
    /// assert_eq!((word.k(), word.bits()), (4, 0b00_01_10_11));
    /// assert_eq!(DnaKmer::from_bits(word.bits(), word.k())?, word);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline]
    pub fn encode(bases: &[u8]) -> Result<Self, Error> {
        let k = checked_k(bases.len())?;
        let mut bits = 0;
        for (position, &byte) in bases.iter().enumerate() {
            let digit = DIGITS[byte as usize];
            if digit == INVALID {
                return Err(Error::InvalidBase { position, byte });
            }
            bits = (bits << 2) | u64::from(digit);
        }
        Ok(Self { bits, k })
    }

    /// Restore a word from [`bits`](Self::bits) and its original length.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] for a length outside `1..=32` or
    /// [`Error::ExcessBits`] for nonzero padding. No bits are silently dropped.
    pub fn from_bits(bits: u64, k: usize) -> Result<Self, Error> {
        let length = checked_k(k)?;
        if bits > u64::MAX >> padding(length) {
            return Err(Error::ExcessBits { bits, k });
        }
        Ok(Self { bits, k: length })
    }

    /// A word whose length and padding are known to be right.
    #[inline(always)]
    pub(crate) fn of(bits: u64, k: usize) -> Self {
        debug_assert!(Self::from_bits(bits, k).is_ok());
        Self { bits, k: k as u8 }
    }

    /// Number of bases, including leading A bases.
    pub fn k(self) -> usize {
        self.k as usize
    }

    /// Low `2*k` bits, with A=00, C=01, G=10, T=11 and the first base in
    /// the most significant used pair. For equal lengths, numeric ordering
    /// is lexicographic. Store the length separately if retaining only bits.
    pub fn bits(self) -> u64 {
        self.bits
    }

    /// Write uppercase ASCII into the first `k` bytes of `buffer` and return
    /// that slice. The rest of the buffer is unchanged.
    ///
    /// ```
    /// use bitloom::kmer::DnaKmer;
    /// let mut buffer = [0; DnaKmer::MAX_K];
    /// assert_eq!(DnaKmer::from_bits(1, 3)?.decode(&mut buffer), b"AAC");
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    pub fn decode(self, buffer: &mut [u8; Self::MAX_K]) -> &[u8] {
        let bases = &mut buffer[..self.k()];
        let mut bits = self.bits;
        for byte in bases.iter_mut().rev() {
            *byte = BASES[(bits & 3) as usize];
            bits >>= 2;
        }
        bases
    }

    /// Reverse the order and complement each base (A ↔ T, C ↔ G).
    #[must_use]
    #[inline]
    pub fn reverse_complement(self) -> Self {
        Self {
            bits: reverse_pairs(!self.bits) >> padding(self.k),
            k: self.k,
        }
    }

    /// Complement each base in place (A ↔ T, C ↔ G).
    #[must_use]
    #[inline]
    pub fn complement(self) -> Self {
        Self {
            bits: !self.bits & (u64::MAX >> padding(self.k)),
            k: self.k,
        }
    }

    /// Reverse the order of the bases without complementing them.
    #[must_use]
    #[inline]
    pub fn reverse(self) -> Self {
        Self {
            bits: reverse_pairs(self.bits) >> padding(self.k),
            k: self.k,
        }
    }

    /// Uppercase base at a zero-based index, or `None` past the end.
    ///
    /// ```
    /// use bitloom::kmer::DnaKmer;
    /// let word = DnaKmer::encode(b"acg")?;
    /// assert_eq!((word.base(2), word.base(3)), (Some(b'G'), None));
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline]
    pub fn base(self, index: usize) -> Option<u8> {
        let shift = 2 * (self.k() - 1).checked_sub(index)?;
        Some(BASES[(self.bits >> shift & 3) as usize])
    }

    /// The word as a code of another [`Format`], in the low `2*k` bits.
    /// `code::<AcgtMsb>()` equals [`bits`](Self::bits).
    #[inline]
    pub fn code<F: Format>(self) -> u64 {
        convert::<F>(self.bits, self.k)
    }

    /// Restore a word from its code in any [`Format`] and its length.
    ///
    /// # Errors
    /// The same as [`from_bits`](Self::from_bits).
    ///
    /// ```
    /// use bitloom::{format::ActgLsb, kmer::DnaKmer};
    /// let word = DnaKmer::from_code::<ActgLsb>(0b11_10_01_00, 4)?;
    /// assert_eq!(word.to_string(), "ACTG");
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    pub fn from_code<F: Format>(code: u64, k: usize) -> Result<Self, Error> {
        let word = Self::from_bits(code, k)?;
        // Recoding acts within pairs, so the conversion is its own inverse.
        Ok(Self {
            bits: convert::<F>(word.bits, word.k),
            ..word
        })
    }

    /// The lexicographically smaller of this word and its reverse complement,
    /// with orientation relative to this word. A tie is a palindrome.
    ///
    /// ```
    /// use bitloom::kmer::{DnaKmer, Strand};
    /// let (key, strand) = DnaKmer::encode(b"GTT")?.canonical();
    /// assert_eq!(key.to_string(), "AAC");
    /// assert_eq!(strand, Strand::Reverse);
    /// assert_eq!(DnaKmer::encode(b"AT")?.canonical().1, Strand::Tie);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline]
    pub fn canonical(self) -> (Self, Strand) {
        let (bits, strand) = choose(self.bits, self.reverse_complement().bits, true);
        (Self { bits, ..self }, strand)
    }
}

/// Lexicographic by spelling, with a prefix before its extensions.
impl Ord for DnaKmer {
    fn cmp(&self, other: &Self) -> Ordering {
        let aligned = |word: &Self| word.bits << padding(word.k);
        aligned(self)
            .cmp(&aligned(other))
            .then(self.k.cmp(&other.k))
    }
}

impl PartialOrd for DnaKmer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for DnaKmer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buffer = [0; Self::MAX_K];
        let bases = self.decode(&mut buffer);
        f.pad(core::str::from_utf8(bases).expect("DNA bases are ASCII"))
    }
}

/// Rolling `(start, word)` pairs in increasing zero-based byte order.
/// Each word covers `start..start+k` in the original slice. Overlaps and
/// repeated words are retained. The scan takes linear time and constant space.
#[derive(Clone, Debug)]
pub struct DnaKmers<'a> {
    sequence: &'a [u8],
    next: usize,
    first_end: usize,
    bits: u64,
    mask: u64,
    k: u8,
}

impl<'a> DnaKmers<'a> {
    /// Scan one record. Any non-ACGT byte breaks the run; the next word
    /// needs `k` fresh bases. A slice shorter than `k` yields no words.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] for a length outside `1..=32`.
    ///
    /// ```
    /// use bitloom::kmer::{DnaKmer, DnaKmers};
    /// let mut words = DnaKmers::new(b"aCgNtt", 2)?;
    /// assert_eq!(words.next(), Some((0, DnaKmer::encode(b"AC")?)));
    /// assert_eq!(words.next(), Some((1, DnaKmer::encode(b"CG")?)));
    /// assert_eq!(words.next(), Some((4, DnaKmer::encode(b"TT")?)));
    /// assert_eq!(words.next(), None);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    pub fn new(sequence: &'a [u8], k: usize) -> Result<Self, Error> {
        Ok(Self::with_k(sequence, checked_k(k)?))
    }

    fn with_k(sequence: &'a [u8], k: u8) -> Self {
        Self {
            sequence,
            next: 0,
            first_end: k as usize - 1,
            bits: 0,
            mask: u64::MAX >> padding(k),
            k,
        }
    }
}

impl Iterator for DnaKmers<'_> {
    type Item = (usize, DnaKmer);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while let Some(&byte) = self.sequence.get(self.next) {
            let end = self.next;
            self.next += 1;
            let digit = DIGITS[byte as usize];
            // Keep the mask off the rolling dependency. At a break the low
            // pair is a placeholder; k fresh shifts evict it before emission.
            self.bits = (self.bits << 2) | u64::from(digit & 3);
            if digit == INVALID {
                self.first_end = end + self.k as usize;
            }
            if end >= self.first_end {
                let word = DnaKmer {
                    bits: self.bits & self.mask,
                    k: self.k,
                };
                return Some((self.next - word.k(), word));
            }
        }
        None
    }

    #[inline]
    fn fold<B, F>(self, mut acc: B, mut consume: F) -> B
    where
        F: FnMut(B, Self::Item) -> B,
    {
        let k = self.k as usize;
        // first_end + 1 = run_start + k, even after a partial scan.
        let mut run = self.next + (k - 1) - self.first_end;
        let mut bits = self.bits;
        for (i, &byte) in self.sequence[self.next..].iter().enumerate() {
            let digit = DIGITS[byte as usize];
            bits = (bits << 2) | u64::from(digit & 3);
            run = if digit < INVALID { run + 1 } else { 0 };
            if run >= k {
                let word = DnaKmer {
                    bits: bits & self.mask,
                    k: self.k,
                };
                acc = consume(acc, (self.next + i + 1 - k, word));
            }
        }
        acc
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let earliest = self.next.max(self.first_end);
        (0, Some(self.sequence.len().saturating_sub(earliest)))
    }
}

impl FusedIterator for DnaKmers<'_> {}

#[cfg(test)]
pub(crate) mod tests;
