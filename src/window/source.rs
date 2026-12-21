//! Loads of consecutive bases from any kind of record.
use super::{TILES, WORDS, low};
use crate::dna::{PackedDnaView, Record, pack_blocks};

const BASES: usize = 32 * WORDS;
const STEP: usize = 32 * TILES;

/// 576 bases as native digits, first base high, with one flag per base.
/// Positions past the end of the record have a clear flag.
#[derive(Clone, Debug)]
pub(crate) struct Bases {
    pub(super) digits: [u64; WORDS],
    flags: [u64; WORDS / 2],
    /// Position from which the last two words can be reused.
    next: usize,
}

// The next N bytes, with zeros past the end.
#[inline(always)]
fn load<const N: usize>(bytes: &[u8], at: usize) -> [u8; N] {
    let mut out = [0; N];
    let rest = bytes.get(at..).unwrap_or_default();
    if let Some(full) = rest.first_chunk() {
        return *full;
    }
    out[..rest.len()].copy_from_slice(rest);
    out
}

impl Bases {
    pub(super) const EMPTY: Self = Self {
        digits: [0; WORDS],
        flags: [0; WORDS / 2],
        next: usize::MAX,
    };

    #[inline(always)]
    pub(super) fn flags(&self, t: usize) -> u64 {
        let (word, shift) = (t / 2, 32 * (t as u32 % 2));
        (self.flags[word] >> shift) | ((self.flags[word + 1] << 1) << (63 - shift))
    }

    #[inline(always)]
    pub(super) fn load(&mut self, record: Record<'_>, pos: usize) {
        match record {
            Record::Ascii(text) => self.ascii::<true>(text, pos),
            Record::Trusted(text) => self.ascii::<false>(text, pos),
            Record::Packed(view) => self.packed(view, pos),
        }
    }

    // Consecutive loads classify every byte once.
    #[inline(always)]
    fn ascii<const CHECK: bool>(&mut self, text: &[u8], pos: usize) {
        let mut have = 0;
        if self.next == pos {
            self.digits.copy_within(TILES.., 0);
            self.flags[0] = self.flags[TILES / 2];
            have = BASES - STEP;
        }
        self.next = pos + STEP;
        let rest = text.get(pos + have..).unwrap_or_default();
        let rest = &rest[..rest.len().min(BASES - have)];
        let digits = &mut self.digits[have / 32..];
        let flags = &mut self.flags[have / 64..];
        pack_blocks::<CHECK>(rest, digits, flags);
    }

    #[inline(always)]
    fn packed(&mut self, view: PackedDnaView<'_>, pos: usize) {
        let (payload, validity, dp, dv) = view.planes();
        let left = view.len().saturating_sub(pos);
        let bit = dp + 2 * pos;
        let bytes: [u8; 8 * WORDS + 8] = load(payload, bit / 8);
        let words = bytes.as_chunks::<8>().0;
        let shift = bit as u32 % 8;
        for (i, out) in self.digits.iter_mut().enumerate() {
            let (word, next) = (
                u64::from_be_bytes(words[i]),
                u64::from_be_bytes(words[i + 1]),
            );
            *out = (word << shift) | ((next >> 1) >> (63 - shift));
        }
        let bit = dv + pos;
        let bytes: [u8; 4 * WORDS + 8] = if validity.is_empty() {
            [u8::MAX; _]
        } else {
            load(validity, bit / 8)
        };
        let words = bytes.as_chunks::<8>().0;
        let shift = bit as u32 % 8;
        for (i, out) in self.flags.iter_mut().enumerate() {
            let (word, next) = (
                u64::from_le_bytes(words[i]),
                u64::from_le_bytes(words[i + 1]),
            );
            let live = low(left.saturating_sub(64 * i));
            *out = ((word >> shift) | ((next << 1) << (63 - shift))) & live;
        }
    }
}
