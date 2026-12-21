use super::{Tile, low};
use crate::dna::PackedDnaView;

/// Tiles at arbitrary positions of a packed record, for windows wider than
/// one word. Loads stay within the borrowed bytes.
#[derive(Clone, Copy)]
pub(crate) struct Reader<'a> {
    payload: &'a [u8],
    validity: &'a [u8],
    len: usize,
    dp: usize,
    dv: usize,
}

// The next N bytes, with zeros past the end.
#[inline(always)]
fn load<const N: usize>(bytes: &[u8], at: usize) -> [u8; N] {
    let mut out = [0; N];
    let Some(rest) = bytes.get(at..) else {
        return out;
    };
    if let Some(full) = rest.first_chunk() {
        return *full;
    }
    out[..rest.len()].copy_from_slice(rest);
    out
}

impl<'a> Reader<'a> {
    #[inline]
    pub(crate) fn new(view: PackedDnaView<'a>) -> Self {
        let (payload, validity, dp, dv) = view.planes();
        Self {
            payload,
            validity,
            len: view.len(),
            dp,
            dv,
        }
    }

    /// The 64 positions from `pos`, which may lie past the end.
    #[inline(always)]
    pub(crate) fn tile(&self, pos: usize) -> Tile {
        if pos >= self.len {
            return Tile::default();
        }
        let bit = self.dp + 2 * pos;
        let bytes: [u8; 17] = load(self.payload, bit / 8);
        let shift = bit % 8;
        let whole = u128::from_be_bytes(*bytes.first_chunk().unwrap());
        let whole = whole << shift | u128::from(bytes[16]) >> (8 - shift);
        let mut flags = low(self.len - pos);
        if !self.validity.is_empty() {
            let bit = self.dv + pos;
            let bytes: [u8; 9] = load(self.validity, bit / 8);
            let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
            let shift = bit % 8;
            flags &= ((u128::from(bytes[8]) << 64 | u128::from(word)) >> shift) as u64;
        }
        Tile {
            head: (whole >> 64) as u64,
            tail: whole as u64,
            flags,
        }
    }
}
