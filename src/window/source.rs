//! Loads of consecutive bases from any kind of record.
use super::{BYTES, TILES, low};
use crate::dna::{PackedDnaView, Record, pack_rest, pack128};
use crate::format::AcgtMsb;

/// Bases per load, and the distance between consecutive loads.
const BASES: usize = 4 * BYTES;
const STEP: usize = 32 * TILES;

/// 1088 bases in the native packed form, with one flag per base unless the
/// record is known to be clean. Positions past the end of the record have a
/// clear flag and any digit.
#[derive(Clone, Debug)]
pub(super) struct Bases {
    pub(super) bytes: [u8; BYTES],
    flags: [[u8; 8]; BASES / 64],
}

impl Bases {
    // All zero, which is cheaper to set up than a copy of a constant.
    pub(super) const EMPTY: Self = Self {
        bytes: [0; BYTES],
        flags: [[0; 8]; BASES / 64],
    };

    #[inline(always)]
    pub(super) fn flags(&self, t: usize) -> u64 {
        let word = u64::from_le_bytes(self.flags[t / 2]);
        if t.is_multiple_of(2) {
            return word;
        }
        word >> 32 | u64::from_le_bytes(self.flags[t / 2 + 1]) << 32
    }

    /// Whether the bases of the first `tiles` tiles and the windows that
    /// start there have no break.
    #[inline(always)]
    pub(super) fn unbroken(&self, tiles: usize) -> bool {
        let flags = &self.flags[..=tiles.div_ceil(2)];
        flags
            .iter()
            .fold(true, |all, word| all & (*word == [u8::MAX; 8]))
    }

    /// Read the bases from `pos`, at least the first `32 * (tiles + 1)`.
    /// Unless `pos` is zero, this must follow the load for `pos - STEP`.
    /// If the record has them as whole bytes, they are returned instead of
    /// being copied.
    #[inline(always)]
    pub(super) fn load<'a>(
        &mut self,
        record: Record<'a>,
        pos: usize,
        tiles: usize,
    ) -> Option<&'a [u8; BYTES]> {
        match record {
            Record::Ascii(text) => self.ascii::<true>(text, pos, tiles),
            Record::Trusted(text) => self.ascii::<false>(text, pos, tiles),
            Record::Packed(view) => return self.packed(view, pos, tiles),
        }
        None
    }

    // Consecutive loads classify every byte once.
    #[inline(always)]
    fn ascii<const CHECK: bool>(&mut self, text: &[u8], pos: usize, tiles: usize) {
        let mut have = 0;
        if pos > 0 {
            self.bytes.copy_within(BYTES - 16.., 0);
            self.flags[0] = self.flags[TILES / 2];
            have = BASES - STEP;
        }
        let text = text.get(pos..).unwrap_or_default();
        let end = BASES.min(32 * (tiles + 1));
        while have < end {
            // The last block of a first load overlaps the one before it.
            let at = have.min(BASES - 128);
            let rest = text.get(at..).unwrap_or_default();
            let digits = self.bytes[at / 4..].first_chunk_mut().unwrap();
            let flags = self.flags[at / 64..].first_chunk_mut().unwrap();
            if let Some(block) = rest.first_chunk() {
                let packed = pack128::<AcgtMsb, CHECK>(block, true);
                *digits = packed.0;
                if CHECK {
                    *flags = packed.1.map(u64::to_le_bytes);
                }
            } else {
                let mut live = [0; 4];
                let digits = digits.as_chunks_mut().0;
                pack_rest(rest, text.last_chunk(), |i, word, flags| {
                    digits[i] = word.to_be_bytes();
                    live[i] = u64::from(flags);
                });
                *flags = [0, 2].map(|i| (live[i] | live[i + 1] << 32).to_le_bytes());
            }
            have = at + 128;
        }
    }

    #[inline(always)]
    fn packed<'a>(
        &mut self,
        view: PackedDnaView<'a>,
        pos: usize,
        tiles: usize,
    ) -> Option<&'a [u8; BYTES]> {
        let (payload, validity, dp, dv) = view.planes();
        let blocks = (tiles / 2 + 2).min(BASES / 64);
        if !validity.is_empty() {
            let left = view.len().saturating_sub(pos);
            let bit = dv + pos;
            let bytes = validity.get(bit / 8..).unwrap_or_default();
            for (i, out) in self.flags[..blocks].iter_mut().enumerate() {
                let word = u128::from_le_bytes(load(bytes, 8 * i)) >> (bit % 8);
                *out = (word as u64 & low(left.saturating_sub(64 * i))).to_le_bytes();
            }
        }
        let bit = dp + 2 * pos;
        let bytes = payload.get(bit / 8..).unwrap_or_default();
        let shift = bit as u32 % 8;
        if shift == 0
            && let Some(bytes) = bytes.first_chunk()
        {
            return Some(bytes);
        }
        let out = &mut self.bytes.as_chunks_mut::<16>().0[..blocks];
        for (i, out) in out.iter_mut().enumerate() {
            let word = load(bytes, 16 * i);
            *out = if shift == 0 {
                word
            } else {
                let next = bytes.get(16 * i + 16).copied().unwrap_or(0);
                let word = u128::from_be_bytes(word) << shift;
                (word | u128::from(next >> (8 - shift))).to_be_bytes()
            };
        }
        None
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
        Record::Ascii(text) => ascii(pack128::<AcgtMsb, true>(&load(text, pos), true)),
        Record::Trusted(text) => ascii(pack128::<AcgtMsb, false>(&load(text, pos), true)),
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

/// The next N bytes, with zeros past the end.
#[inline(always)]
pub(crate) fn load<const N: usize>(bytes: &[u8], at: usize) -> [u8; N] {
    let rest = bytes.get(at..).unwrap_or_default();
    if let Some(full) = rest.first_chunk() {
        return *full;
    }
    let mut out = [0; N];
    out[..rest.len()].copy_from_slice(rest);
    out
}
