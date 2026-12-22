//! Packing to and from the codes of any format, outside the owned record.
use super::{PackedDna, pack, pack_tail, pack128};
use crate::format::{Format, convert, lsb};

// Both layouts keep base i in byte i / 4. Only the order inside a byte
// differs, which a little-endian store of the low-first word gives.
#[inline(always)]
pub(super) fn to_bytes<F: Format>(digits: u64) -> [u8; 8] {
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

// Copy 1 to 8 bytes without a loop over them.
#[inline(always)]
fn copy_short(out: &mut [u8], bytes: [u8; 8]) {
    let n = out.len();
    if let Some(all) = out.first_chunk_mut() {
        *all = bytes;
    } else if n >= 4 {
        out[..4].copy_from_slice(&bytes[..4]);
        out[n - 4..].copy_from_slice(&bytes[n - 4..n]);
    } else {
        for (out, byte) in out.iter_mut().zip(bytes) {
            *out = byte;
        }
    }
}

/// Write codes and, with `CHECK`, one flag per base. Both slices fit the
/// text. Returns whether all bases are valid. `last` holds the last 32 bases
/// of a record that ends with the text and has as many.
#[inline(always)]
pub(super) fn fill<F: Format, const CHECK: bool>(
    text: &[u8],
    last: Option<&[u8; 32]>,
    codes: &mut [u8],
    flags: &mut [u8],
) -> bool {
    let mut clean = true;
    let (blocks, rest) = text.as_chunks::<128>();
    let (out, codes) = codes.split_at_mut(32 * blocks.len());
    let (live, flags) = flags.split_at_mut(if CHECK { 16 * blocks.len() } else { 0 });
    let mut live = live.as_chunks_mut::<16>().0.iter_mut();
    for (i, (block, out)) in blocks.iter().zip(out.as_chunks_mut::<32>().0).enumerate() {
        // Nothing predicts a branch on the first block of many records.
        let (digits, [a, b]) = pack128::<F, CHECK>(block, i > 0);
        *out = digits;
        if let Some(live) = live.next() {
            clean &= a & b == u64::MAX;
            *live = (u128::from(b) << 64 | u128::from(a)).to_le_bytes();
        }
    }
    let mut codes = codes.chunks_mut(8);
    let mut flags = flags.chunks_mut(4);
    let (blocks, tail) = rest.as_chunks::<32>();
    let last = (!tail.is_empty()).then(|| (pack_tail(tail, last), tail.len()));
    let blocks = blocks.iter().map(|block| (pack(block), 32));
    for (((digits, live), n), out) in blocks.chain(last).zip(&mut codes) {
        copy_short(out, to_bytes::<F>(digits));
        if CHECK && let Some(out) = flags.next() {
            clean &= live == u32::MAX >> (32 - n);
            let mut bytes = [0; 8];
            bytes[..4].copy_from_slice(&live.to_le_bytes());
            copy_short(out, bytes);
        }
    }
    clean
}

pub(super) fn fill_trusted<F: Format>(text: &[u8], codes: &mut [u8]) {
    fill::<F, false>(text, text.last_chunk(), codes, &mut []);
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
    fill::<F, true>(text, text.last_chunk(), codes, validity)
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
