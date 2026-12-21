//! Packing to and from the codes of any format, outside the owned record.
use super::{PackedDna, pack128};
use crate::format::{Format, convert, lsb};

/// Join the bytes of several words.
#[inline(always)]
pub(super) fn bytes<const N: usize, const W: usize>(words: [[u8; 8]; W]) -> [u8; N] {
    let mut out = [0; N];
    out.copy_from_slice(words.as_flattened());
    out
}

// Both layouts keep base i in byte i / 4. Only the order inside a byte
// differs, which a little-endian store of the low-first word gives.
#[inline(always)]
fn to_bytes<F: Format>(digits: u64) -> [u8; 8] {
    let word = convert::<F>(digits, 32);
    if lsb::<F>() {
        word.to_le_bytes()
    } else {
        word.to_be_bytes()
    }
}

#[inline(always)]
fn from_bytes<F: Format>(bytes: [u8; 8]) -> u64 {
    let word = if lsb::<F>() {
        u64::from_le_bytes(bytes)
    } else {
        u64::from_be_bytes(bytes)
    };
    convert::<F>(word, 32)
}

// Whole blocks, then one padded block. Digits and flags past the end are
// zero. `flags` receives the first base and the flags of each block.
#[inline(always)]
fn fill<F: Format, const CHECK: bool>(
    text: &[u8],
    codes: &mut [u8],
    mut flags: impl FnMut(usize, [u8; 16], usize),
) {
    let encode = |block: &[u8; 128]| {
        let (digits, live) = pack128::<CHECK>(block);
        let digits: [u8; 32] = bytes(digits.map(to_bytes::<F>));
        (digits, bytes(live.map(u64::to_le_bytes)))
    };
    let (blocks, rest) = text.as_chunks::<128>();
    let (out, tail) = codes.as_chunks_mut::<32>();
    for (i, (block, out)) in blocks.iter().zip(&mut *out).enumerate() {
        let (digits, live) = encode(block);
        *out = digits;
        flags(i, live, 128);
    }
    if !rest.is_empty() {
        let mut last = [0; 128];
        last[..rest.len()].copy_from_slice(rest);
        let (digits, live) = encode(&last);
        // A partial block of 125 to 127 bases still fills 32 bytes.
        let out = out.get_mut(blocks.len()).map_or(tail, |full| &mut full[..]);
        out.copy_from_slice(&digits[..rest.len().div_ceil(4)]);
        flags(blocks.len(), live, rest.len());
    }
}

pub(super) fn fill_trusted<F: Format>(text: &[u8], codes: &mut [u8]) {
    fill::<F, false>(text, codes, |_, _, _| {});
}

fn sized(plane: &mut [u8], bytes: usize, what: &str) {
    assert!(
        plane.len() == bytes,
        "{what} has {} bytes instead of {bytes}",
        plane.len()
    );
}

/// Write the codes of an ASCII record in any [`Format`], four bases per
/// byte, and one validity bit per base with the first in bit zero. Breaks
/// have code zero and a clear bit, like the unused bits of the last bytes.
/// Returns whether all bases are valid.
///
/// Use [`PackedDna`] for records to scan with this crate. This function
/// fills buffers for other consumers, without allocating.
///
/// # Panics
/// Panics unless `codes` has `text.len().div_ceil(4)` bytes and `validity`
/// has `text.len().div_ceil(8)` bytes.
///
/// ```
/// use bitloom::{dna::pack_codes, format::{AcgtLsb, ActgMsb}};
/// let (mut codes, mut valid) = ([0; 2], [0; 1]);
/// assert!(!pack_codes::<AcgtLsb>(b"ACGTN", &mut codes, &mut valid));
/// assert_eq!((codes, valid), ([0b11_10_01_00, 0], [0b01111]));
/// pack_codes::<ActgMsb>(b"ACGTN", &mut codes, &mut valid);
/// assert_eq!(codes, [0b00_01_11_10, 0]);
/// ```
pub fn pack_codes<F: Format>(text: &[u8], codes: &mut [u8], validity: &mut [u8]) -> bool {
    sized(codes, text.len().div_ceil(4), "codes");
    sized(validity, text.len().div_ceil(8), "validity");
    let mut clean = true;
    fill::<F, true>(text, codes, |i, live, n| {
        clean &= u128::from_le_bytes(live) == u128::MAX >> (128 - n);
        let out = &mut validity[16 * i..];
        if let Some(word) = out.first_chunk_mut() {
            *word = live;
        } else {
            let bytes = out.len();
            out.copy_from_slice(&live[..bytes]);
        }
    });
    clean
}

/// Write the codes of a record known to contain only A, C, G and T in
/// either case. Any other byte gives an unspecified code.
///
/// # Panics
/// Panics unless `codes` has `text.len().div_ceil(4)` bytes.
pub fn pack_codes_trusted<F: Format>(text: &[u8], codes: &mut [u8]) {
    sized(codes, text.len().div_ceil(4), "codes");
    fill_trusted::<F>(text, codes);
}

pub(super) fn adopt<F: Format>(
    codes: &[u8],
    validity: Option<&[u8]>,
    len: usize,
) -> Option<PackedDna> {
    let codes = codes.get(..len.div_ceil(4))?;
    let flags = match validity {
        Some(plane) => Some(plane.get(..len.div_ceil(8))?),
        None => None,
    };
    let mut payload = Vec::with_capacity(codes.len());
    let mut valid = Vec::new();
    // The owner stores a bitmap only for a record with a break.
    let keep = |i: usize| flags.map_or(u8::MAX, |f| f[i]);
    let live = |i: usize| u8::MAX >> (8 - (len - 8 * i).min(8));
    if (0..len.div_ceil(8)).any(|i| keep(i) & live(i) != live(i)) {
        valid.extend((0..len.div_ceil(8)).map(|i| keep(i) & live(i)));
    }
    for (i, bytes) in codes.chunks(8).enumerate() {
        let mut word = [0; 8];
        word[..bytes.len()].copy_from_slice(bytes);
        let mut digits = from_bytes::<F>(word);
        // Zero the digits of breaks and of unused pairs.
        for j in 0..32 {
            let pos = 32 * i + j;
            if pos >= len || keep(pos / 8) >> (pos % 8) & 1 == 0 {
                digits &= !(3 << (62 - 2 * j));
            }
        }
        payload.extend_from_slice(&digits.to_be_bytes()[..bytes.len()]);
    }
    Some(PackedDna {
        payload,
        validity: valid,
        len,
    })
}
