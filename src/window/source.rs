//! Loads of consecutive bases from any kind of record.
use super::{BYTES, TILES, WORDS, low};
use crate::dna::{PackedDnaView, Record, pack128};
use crate::format::AcgtMsb;

/// Bases per load, and the distance between consecutive loads.
const BASES: usize = 32 * WORDS;
const STEP: usize = 32 * TILES;

/// 576 bases in the native packed form, with one flag per base. Positions
/// past the end of the record have a clear flag and any digit.
#[derive(Clone, Debug)]
pub(super) struct Bases {
    bytes: [u8; BYTES],
    flags: [[u8; 8]; WORDS / 2],
    /// Position from which the last 64 bases can be reused.
    next: usize,
}

impl Bases {
    pub(super) const EMPTY: Self = Self {
        bytes: [0; BYTES],
        flags: [[0; 8]; WORDS / 2],
        next: usize::MAX,
    };

    #[inline(always)]
    pub(super) fn flags(&self, t: usize) -> u64 {
        let word = u64::from_le_bytes(self.flags[t / 2]);
        if t.is_multiple_of(2) {
            return word;
        }
        word >> 32 | u64::from_le_bytes(self.flags[t / 2 + 1]) << 32
    }

    /// The bases from `pos`, at least the first `32 * (tiles + 1)`.
    #[inline(always)]
    pub(super) fn load<'a>(
        &'a mut self,
        record: Record<'a>,
        pos: usize,
        tiles: usize,
    ) -> &'a [u8; BYTES] {
        match record {
            Record::Ascii(text) => self.ascii::<true>(text, pos, tiles),
            Record::Trusted(text) => self.ascii::<false>(text, pos, tiles),
            Record::Packed(view) => return self.packed(view, pos),
        }
        &self.bytes
    }

    // Consecutive loads classify every byte once.
    #[inline(always)]
    fn ascii<const CHECK: bool>(&mut self, text: &[u8], pos: usize, tiles: usize) {
        let mut have = 0;
        if self.next == pos {
            self.bytes.copy_within(BYTES - 16.., 0);
            self.flags[0] = self.flags[TILES / 2];
            have = BASES - STEP;
        }
        self.next = pos + STEP;
        let text = text.get(pos..).unwrap_or_default();
        let end = BASES.min(32 * (tiles + 1));
        while have < end {
            // The last block of a first load overlaps the one before it.
            let at = have.min(BASES - 128);
            let rest = text.get(at..).unwrap_or_default();
            let mut padded = [0; 128];
            let (block, live) = if let Some(block) = rest.first_chunk() {
                (block, 128)
            } else {
                padded[..rest.len()].copy_from_slice(rest);
                (&padded, rest.len())
            };
            let (digits, [a, b]) = pack128::<AcgtMsb, CHECK>(block);
            *self.bytes[at / 4..].first_chunk_mut().unwrap() = digits;
            let flags = &mut self.flags[at / 64..];
            flags[0] = (a & low(live)).to_le_bytes();
            flags[1] = (b & low(live.saturating_sub(64))).to_le_bytes();
            have = at + 128;
        }
    }

    #[inline(always)]
    fn packed<'a>(&'a mut self, view: PackedDnaView<'a>, pos: usize) -> &'a [u8; BYTES] {
        let (payload, validity, dp, dv) = view.planes();
        let left = view.len().saturating_sub(pos);
        if validity.is_empty() {
            for (i, out) in self.flags.iter_mut().enumerate() {
                *out = low(left.saturating_sub(64 * i)).to_le_bytes();
            }
        } else {
            let bit = dv + pos;
            let bytes = validity.get(bit / 8..).unwrap_or_default();
            let shift = bit % 8;
            for (i, out) in self.flags.iter_mut().enumerate() {
                let word = u128::from_le_bytes(load(bytes, 8 * i)) >> shift;
                *out = (word as u64 & low(left.saturating_sub(64 * i))).to_le_bytes();
            }
        }
        let bit = dp + 2 * pos;
        let bytes = payload.get(bit / 8..).unwrap_or_default();
        let shift = bit as u32 % 8;
        if shift == 0
            && let Some(bytes) = bytes.first_chunk()
        {
            return bytes;
        }
        for (i, out) in self.bytes.as_chunks_mut::<8>().0.iter_mut().enumerate() {
            let word = u128::from_be_bytes(load(bytes, 8 * i)) << shift;
            *out = ((word >> 64) as u64).to_be_bytes();
        }
        &self.bytes
    }
}

/// 128 bases from `pos` in the native packed form, with one flag per base.
/// Positions past the end have a clear flag and any digit.
#[inline(always)]
pub(crate) fn block(record: Record<'_>, pos: usize) -> ([u8; 32], u128) {
    let left = record.len().saturating_sub(pos);
    let live = if left < 128 {
        (1 << left) - 1
    } else {
        u128::MAX
    };
    let ascii = |(digits, [a, b]): ([u8; 32], [u64; 2])| {
        let flags = u128::from(b) << 64 | u128::from(a);
        (digits, flags & live)
    };
    match record {
        Record::Ascii(text) => ascii(pack128::<AcgtMsb, true>(&load(text, pos))),
        Record::Trusted(text) => ascii(pack128::<AcgtMsb, false>(&load(text, pos))),
        Record::Packed(view) => {
            let (payload, validity, dp, dv) = view.planes();
            let bit = dp + 2 * pos;
            let (bytes, shift) = (load::<33>(payload, bit / 8), bit % 8);
            let digits = core::array::from_fn(|i| {
                (u16::from_be_bytes([bytes[i], bytes[i + 1]]) >> (8 - shift)) as u8
            });
            if validity.is_empty() {
                return (digits, live);
            }
            let bit = dv + pos;
            let (bytes, shift) = (load::<17>(validity, bit / 8), bit % 8);
            let flags = u128::from_le_bytes(*bytes.first_chunk().unwrap());
            let more = u128::from(bytes[16]) << (127 - shift) << 1;
            (digits, (flags >> shift | more) & live)
        }
    }
}

// The next N bytes, with zeros past the end.
#[inline(always)]
fn load<const N: usize>(bytes: &[u8], at: usize) -> [u8; N] {
    let rest = bytes.get(at..).unwrap_or_default();
    if let Some(full) = rest.first_chunk() {
        return *full;
    }
    let mut out = [0; N];
    for (out, byte) in out.iter_mut().zip(rest) {
        *out = *byte;
    }
    out
}
