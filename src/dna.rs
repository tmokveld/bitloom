//! Packed DNA records, independent of k-mer width and record boundaries.
//!
//! Every input byte occupies one position. ASCII A/C/G/T in either case
//! decode to uppercase; **everything else** decodes to `N` and breaks a run.
//! Neither case nor the original spelling of a break can be recovered.
//!
//! ```
//! use bitloom::dna::PackedDna;
//! let dna = PackedDna::encode(b"taCg?uT");
//! let read = dna.view().slice(1..6).unwrap();
//! assert_eq!(read.get(0), Some(b'A'));
//! assert!(!read.is_valid(3));
//! assert_eq!(read.get(5), None);
//! assert_eq!(read.decode(&mut [0; 5]).unwrap(), b"ACGNN");
//! ```

use crate::format::{AcgtMsb, Format};
use crate::kmer::DnaKmer;
use crate::window::load;
use core::ops::Range;

mod codes;
#[cfg(all(feature = "simd", not(target_feature = "sse2")))]
mod simd;
#[cfg(test)]
mod tests;
#[cfg(all(feature = "simd", target_feature = "sse2"))]
mod x86;
pub use codes::{pack_codes, pack_codes_trusted};
#[cfg(all(feature = "simd", target_feature = "sse2"))]
use x86 as simd;

/// Whether this build packs with vector instructions.
pub(crate) const VECTORS: bool = cfg!(all(
    feature = "simd",
    any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "sse2",
        target_feature = "simd128"
    )
));

// Classify once. The portable loop leaves the digit in bits 0..2 and
// validity in bit 4 of each byte, separate from the two gathers below.
#[inline]
pub(crate) fn pack(bytes: &[u8; 32]) -> (u64, u32) {
    #[cfg(feature = "simd")]
    if VECTORS {
        return simd::pack(bytes);
    }
    let mut tags = [0; 32];
    for (out, &byte) in tags.iter_mut().zip(bytes) {
        let x = byte | 32;
        let (a, c, g, t) = (x == b'a', x == b'c', x == b'g', x == b't');
        *out = u8::from(c | t) | (u8::from(g | t) << 1) | (u8::from(a | c | g | t) << 4);
    }
    let mut payload = 0;
    let mut valid = 0;
    for (i, &group) in tags.as_chunks::<8>().0.iter().enumerate() {
        let raw = u64::from_le_bytes(group);
        let rev = raw.swap_bytes();
        // Join neighboring digits and gather the four nibbles at bits 36..52.
        let pairs = (rev | (rev >> 6)) & 0x000f_000f_000f_000f;
        let digits = pairs.wrapping_mul(0x0010_0100_1001) >> 36;
        payload = (payload << 16) | (digits & 0xffff);
        // Move bit 8*j+4 to 56+j with multiplier bit 52-7*j.
        let flags = (raw & 0x1010_1010_1010_1010).wrapping_mul(0x0010_2040_8102_0408) >> 56;
        valid |= (flags as u32) << (8 * i);
    }
    (payload, valid)
}

/// Pack 128 bases to the bytes of `F`, with one flag per base. Without
/// `CHECK` every byte counts as valid, and one that is no letter of DNA
/// gives any digit. `branch` allows a branch on whether there is a break,
/// which is faster if it can be predicted.
#[inline(always)]
pub(crate) fn pack128<F: Format, const CHECK: bool>(
    bytes: &[u8; 128],
    branch: bool,
) -> ([u8; 32], [u64; 2]) {
    #[cfg(all(
        feature = "simd",
        any(
            all(target_arch = "aarch64", target_feature = "neon"),
            target_feature = "sse2"
        )
    ))]
    return simd::pack128::<F, CHECK>(bytes, branch);
    #[cfg(not(all(
        feature = "simd",
        any(
            all(target_arch = "aarch64", target_feature = "neon"),
            target_feature = "sse2"
        )
    )))]
    {
        let _ = branch;
        let blocks = [0, 1, 2, 3].map(|i| pack(&bytes.as_chunks().0[i]));
        let mut digits = [0; 32];
        for (out, block) in digits.as_chunks_mut().0.iter_mut().zip(blocks) {
            *out = codes::to_bytes::<F>(block.0);
        }
        let flags = |i: usize| match CHECK {
            true => u64::from(blocks[i].1) | u64::from(blocks[i + 1].1) << 32,
            false => u64::MAX,
        };
        (digits, [flags(0), flags(2)])
    }
}

/// Pack 1 to 32 bases, first base high. Digits and flags past the end are
/// zero. `last` holds the last 32 bases of a record that has as many.
#[inline(always)]
pub(crate) fn pack_tail(tail: &[u8], last: Option<&[u8; 32]>) -> (u64, u32) {
    let n = tail.len();
    debug_assert!((1..=32).contains(&n));
    if let Some(last) = last {
        // A full load overlaps bases that are already packed. Discard that
        // prefix in opposite directions, zeroing both unused tails.
        let (digits, flags) = pack(last);
        return (digits << (2 * (32 - n)), flags >> (32 - n));
    }
    let mut padded = [0; 32];
    if let (Some(head), Some(tail)) = (tail.first_chunk::<16>(), tail.last_chunk::<16>()) {
        // Two fixed-size copies cover a short record. Any overlap writes
        // the same bytes twice and never reaches the padding.
        padded[..16].copy_from_slice(head);
        padded[n - 16..n].copy_from_slice(tail);
    } else {
        padded[..n].copy_from_slice(tail);
    }
    pack(&padded)
}

/// Pack up to 128 bases, 32 at a time. Visits each word with its index and
/// flags. `last` holds the last 32 bases of a record that has as many.
#[inline(always)]
pub(crate) fn pack_rest(
    rest: &[u8],
    last: Option<&[u8; 32]>,
    mut visit: impl FnMut(usize, u64, u32),
) {
    let (blocks, tail) = rest.as_chunks();
    for i in 0..blocks.len() + usize::from(!tail.is_empty()) {
        let (digits, flags) = match blocks.get(i) {
            Some(block) => pack(block),
            None => pack_tail(tail, last),
        };
        visit(i, digits, flags);
    }
}

/// Owned DNA in sequence order. The payload uses `ceil(len/4)` bytes,
/// plus `ceil(len/8)` bytes of validity only if there is a break. No guard
/// bytes or reverse strand are stored. See [`Self::view`] for access.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct PackedDna {
    payload: Vec<u8>,
    validity: Vec<u8>,
    len: usize,
}

impl PackedDna {
    /// Pack any byte slice, including an empty record. Non-ACGT bytes become breaks.
    pub fn encode(record: &[u8]) -> Self {
        let mut dna = Self::default();
        dna.repack(record);
        dna
    }

    /// Pack a record known to contain only A, C, G and T in either case,
    /// skipping validation. Any other byte becomes an unspecified base
    /// instead of a break. No validity plane is stored.
    ///
    /// ```
    /// use bitloom::dna::PackedDna;
    /// assert_eq!(PackedDna::encode_trusted(b"acGT"), PackedDna::encode(b"acGT"));
    /// ```
    pub fn encode_trusted(record: &[u8]) -> Self {
        let mut dna = Self::default();
        dna.repack_trusted(record);
        dna
    }

    /// Replace the record as [`Self::encode_trusted`] does, reusing the
    /// payload allocation.
    pub fn repack_trusted(&mut self, record: &[u8]) {
        self.validity.clear();
        self.len = record.len();
        // Every byte is overwritten.
        self.payload.resize(self.len.div_ceil(4), 0);
        codes::fill_trusted::<AcgtMsb>(record, &mut self.payload);
    }

    /// Adopt codes in any format, four bases per byte, as written by
    /// [`pack_codes`]. Validity has one bit per base, low bit first. Pass
    /// `None` if all bases are valid. Bits past the end are ignored.
    ///
    /// Returns `None` if a plane is shorter than the record needs.
    ///
    /// ```
    /// use bitloom::{dna::PackedDna, format::AcgtLsb};
    /// let dna = PackedDna::from_codes::<AcgtLsb>(&[0b11_10_01_00], Some(&[0b1011]), 4).unwrap();
    /// assert_eq!(dna, PackedDna::encode(b"ACNT"));
    /// ```
    pub fn from_codes<F: Format>(
        codes: &[u8],
        validity: Option<&[u8]>,
        len: usize,
    ) -> Option<Self> {
        codes::adopt::<F>(codes, validity, len)
    }

    /// Replace the record, reusing both allocations. Capacity from previous
    /// records is retained even when the new record needs no validity plane.
    pub fn repack(&mut self, record: &[u8]) {
        if !record.is_empty() && self.validity.capacity() >= record.len().div_ceil(8) {
            // With room for the flags there is no need to look out for the
            // first break. Every byte is overwritten.
            self.len = record.len();
            self.payload.resize(self.len.div_ceil(4), 0);
            self.validity.resize(self.len.div_ceil(8), 0);
            if codes::fill::<AcgtMsb, true>(record, &mut self.payload, &mut self.validity) {
                self.validity.clear();
            }
            return;
        }
        self.payload.clear();
        self.validity.clear();
        self.len = record.len();
        self.payload.reserve_exact(self.len.div_ceil(4));
        let rest = self.blocks(record, |block| {
            let (digits, [a, b]) = pack128::<AcgtMsb, true>(block, true);
            let flags = u128::from(b) << 64 | u128::from(a);
            (digits, flags.to_le_bytes())
        });
        let tail = self.blocks(rest, |word| {
            let (bits, valid) = pack(word);
            (bits.to_be_bytes(), valid.to_le_bytes())
        });
        let n = tail.len();
        if n == 0 {
            return;
        }
        let (bits, valid) = pack_tail(tail, record.last_chunk());
        self.payload
            .extend_from_slice(&bits.to_be_bytes()[..n.div_ceil(4)]);
        if valid != (1 << n) - 1 || !self.validity.is_empty() {
            self.append_flags((self.len - n) / 8, &valid.to_le_bytes()[..n.div_ceil(8)]);
        }
    }

    // Only the first break changes the storage decision. Once a bitmap
    // exists, write both planes without inspecting each block's flags. It has
    // its size by then, since compilers for x86-64 may move the flags past an
    // append one byte at a time.
    #[inline]
    fn blocks<'a, const N: usize, const D: usize, const V: usize>(
        &mut self,
        record: &'a [u8],
        encode: impl Fn(&[u8; N]) -> ([u8; D], [u8; V]),
    ) -> &'a [u8] {
        let (blocks, tail) = record.as_chunks::<N>();
        let mut remaining = blocks.iter();
        if self.validity.is_empty() {
            for (i, block) in remaining.by_ref().enumerate() {
                let (digits, flags) = encode(block);
                self.payload.extend_from_slice(&digits);
                if flags != [0xff; V] {
                    self.append_flags((self.len - record.len()) / 8 + i * V, &flags);
                    break;
                }
            }
        }
        let start = self.validity.len();
        self.validity.resize(start + V * remaining.len(), 0);
        let planes = self.validity[start..].as_chunks_mut().0;
        for (block, plane) in remaining.zip(planes) {
            let (digits, flags) = encode(block);
            *plane = flags;
            self.payload.extend_from_slice(&digits);
        }
        tail
    }

    #[inline]
    fn append_flags(&mut self, offset: usize, flags: &[u8]) {
        if self.validity.is_empty() {
            // The first break certifies that all earlier words were clean.
            self.validity.reserve_exact(self.len.div_ceil(8));
            self.validity.resize(offset, 0xff);
        }
        self.validity.extend_from_slice(flags);
    }

    /// Number of positions, including invalid bases.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the record contains no positions.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Four pairs per byte, most significant first: A=00, C=01, G=10, T=11.
    /// Breaks and unused pairs are zero. Keep the length and validity with it.
    pub fn payload(&self) -> &[u8] {
        &self.payload
    }

    /// One bit per position, least significant first; set for A/C/G/T.
    /// Unused bits are zero. `None` means all positions are valid.
    pub fn validity(&self) -> Option<&[u8]> {
        (!self.validity.is_empty()).then_some(&self.validity)
    }

    /// Borrow the entire record without allocating or copying bases.
    pub fn view(&self) -> PackedDnaView<'_> {
        PackedDnaView {
            payload: &self.payload,
            validity: &self.validity,
            len: self.len,
            dp: 0,
            dv: 0,
        }
    }
}

/// One record for a whole-record scan. ASCII and packed input give the same
/// positions and words. Plain byte slices and views convert implicitly.
///
/// ```
/// use bitloom::{dna::{PackedDna, Record}, kmer::DnaKmerScanner};
/// let text = b"ACGTTGCA";
/// let dna = PackedDna::encode(text);
/// let scanner = DnaKmerScanner::new(4)?;
/// let count = |record: Record<'_>| {
///     let mut n = 0;
///     scanner.scan(record, |_, _| n += 1);
///     n
/// };
/// assert_eq!(count(text.into()), 5);
/// assert_eq!(count(Record::Trusted(text)), 5);
/// assert_eq!(count(dna.view().into()), 5);
/// # Ok::<(), bitloom::kmer::Error>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub enum Record<'a> {
    /// ASCII bases. Every byte other than A, C, G and T is a break.
    Ascii(&'a [u8]),
    /// ASCII bases known to be A, C, G or T in either case. Any other byte
    /// gives an unspecified base instead of a break.
    Trusted(&'a [u8]),
    /// A packed record or part of one.
    Packed(PackedDnaView<'a>),
}

impl Record<'_> {
    /// Number of positions, including breaks.
    pub fn len(&self) -> usize {
        match self {
            Self::Ascii(text) | Self::Trusted(text) => text.len(),
            Self::Packed(view) => view.len(),
        }
    }

    /// Whether the record contains no positions.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Whether it is known without a scan that there are no breaks.
    pub(crate) fn is_clean(&self) -> bool {
        match self {
            Self::Ascii(_) => false,
            Self::Trusted(_) => true,
            Self::Packed(view) => view.validity.is_empty(),
        }
    }
}

impl<'a> From<&'a [u8]> for Record<'a> {
    fn from(text: &'a [u8]) -> Self {
        Self::Ascii(text)
    }
}

impl<'a, const N: usize> From<&'a [u8; N]> for Record<'a> {
    fn from(text: &'a [u8; N]) -> Self {
        Self::Ascii(text)
    }
}

impl<'a> From<&'a Vec<u8>> for Record<'a> {
    fn from(text: &'a Vec<u8>) -> Self {
        Self::Ascii(text)
    }
}

impl<'a> From<&'a str> for Record<'a> {
    fn from(text: &'a str) -> Self {
        Self::Ascii(text.as_bytes())
    }
}

impl<'a> From<PackedDnaView<'a>> for Record<'a> {
    fn from(view: PackedDnaView<'a>) -> Self {
        Self::Packed(view)
    }
}

impl<'a> From<&'a PackedDna> for Record<'a> {
    fn from(dna: &'a PackedDna) -> Self {
        Self::Packed(dna.view())
    }
}

/// A borrowed interval of packed DNA. Copying or slicing a view is O(1).
/// All positions are relative to this view, not its parent. A view can
/// outlive an intermediate view, but never its backing storage.
#[derive(Clone, Copy, Debug)]
pub struct PackedDnaView<'a> {
    payload: &'a [u8],
    validity: &'a [u8], // Empty means implicit all-valid.
    len: usize,
    dp: u8,
    dv: u8,
}

impl<'a> PackedDnaView<'a> {
    /// Borrow `len` positions from `(bytes, starting_bit)` in each plane.
    /// Count payload bits from the MSB of byte zero and validity bits from
    /// the LSB. Origins are independent; a pair may straddle two bytes.
    /// The digit order is that of [`PackedDna::payload`]. Pass `None` only
    /// for all-valid data. A clear flag hides its pair regardless of value.
    /// No alignment, zero padding or guard bytes are required.
    ///
    /// Returns `None` if a requested bit range overflows `usize` or extends
    /// past its slice. Empty ranges may start at the end but not beyond it.
    /// This is a bounds check, not a check of the caller's encoding.
    ///
    /// ```
    /// use bitloom::dna::PackedDnaView;
    /// let dna = PackedDnaView::from_parts((&[0x1b], 2), Some((&[0x14], 2)), 3).unwrap();
    /// assert_eq!(dna.decode(&mut [0; 3]).unwrap(), b"CNT");
    /// ```
    pub fn from_parts(
        payload: (&'a [u8], usize),
        validity: Option<(&'a [u8], usize)>,
        len: usize,
    ) -> Option<Self> {
        fn plane((bytes, start): (&[u8], usize), bits: usize) -> Option<(&[u8], u8)> {
            let end = start.checked_add(bits)?;
            let span = bytes.get(start / 8..end.div_ceil(8))?;
            Some((span, (start % 8) as u8))
        }
        let (payload, dp) = plane(payload, len.checked_mul(2)?)?;
        let (validity, dv) = match validity {
            Some(flags) => plane(flags, len)?,
            None => (&[][..], 0),
        };
        Some(Self {
            payload,
            validity,
            len,
            dp,
            dv,
        })
    }

    // Payload, validity and the starting bit in each.
    #[inline]
    pub(crate) fn planes(self) -> (&'a [u8], &'a [u8], usize, usize) {
        (self.payload, self.validity, self.dp.into(), self.dv.into())
    }

    /// Whether all bases are valid.
    pub(crate) fn is_unbroken(self) -> bool {
        // The bits in use of the first and the last byte.
        let end = usize::from(self.dv) + self.len;
        let (low, high) = (u8::MAX << self.dv, u8::MAX >> (end.wrapping_neg() % 8));
        match self.validity {
            [] => true,
            [flags] => !flags & low & high == 0,
            [first, flags @ .., last] => {
                let all = flags.iter().fold(u8::MAX, |all, flags| all & flags);
                !first & low == 0 && !last & high == 0 && all == u8::MAX
            }
        }
    }

    /// The `k` bases from `start` on, which must be in this interval.
    #[inline(always)]
    pub(crate) fn word(self, start: usize, k: usize) -> DnaKmer {
        let bit = usize::from(self.dp) + 2 * start;
        let bytes = u128::from_be_bytes(load(self.payload, bit / 8));
        DnaKmer::of((bytes << (bit % 8) >> (128 - 2 * k)) as u64, k)
    }

    /// Number of positions in this interval, including breaks.
    pub fn len(self) -> usize {
        self.len
    }

    /// Whether this interval is empty.
    pub fn is_empty(self) -> bool {
        self.len == 0
    }

    /// Borrow a half-open range relative to this view. Returns `None` for
    /// reversed or out-of-bounds ranges, without clipping either endpoint.
    #[inline]
    pub fn slice(self, range: Range<usize>) -> Option<Self> {
        if range.end > self.len {
            return None;
        }
        let len = range.end.checked_sub(range.start)?;
        // End bit coordinates fit by construction, even after nested cuts.
        let payload = (self.payload, usize::from(self.dp) + 2 * range.start);
        let flags = (!self.validity.is_empty())
            .then_some((self.validity, usize::from(self.dv) + range.start));
        Self::from_parts(payload, flags, len)
    }

    /// True only for an in-bounds A/C/G/T position.
    #[inline]
    pub fn is_valid(self, index: usize) -> bool {
        if index >= self.len {
            return false;
        }
        let bit = usize::from(self.dv) + index;
        self.validity.is_empty() || self.validity[bit / 8] & (1 << (bit % 8)) != 0
    }

    /// Uppercase ASCII base, `Some(b'N')` for a break, or `None` out of bounds.
    #[inline]
    pub fn get(self, index: usize) -> Option<u8> {
        if !self.is_valid(index) {
            return (index < self.len).then_some(b'N');
        }
        let bit = usize::from(self.dp) + 2 * index;
        let byte = self.payload[bit / 8];
        let pair = if bit % 8 == 7 {
            (byte << 1) | (self.payload[bit / 8 + 1] >> 7)
        } else {
            byte >> (6 - bit % 8)
        };
        Some(b"ACGT"[usize::from(pair & 3)])
    }

    /// Write normalized ASCII into the first `len()` bytes and return them.
    /// Returns `None` without writing if the destination is too short.
    pub fn decode(self, buffer: &mut [u8]) -> Option<&[u8]> {
        let out = buffer.get_mut(..self.len)?;
        for (i, byte) in out.iter_mut().enumerate() {
            *byte = self.get(i).unwrap();
        }
        Some(out)
    }
}
