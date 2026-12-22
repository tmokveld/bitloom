//! One window at a time, for callbacks that take single codes.
//!
//! A row is the four starts of one byte. The eight bytes from there hold the
//! windows of all four for up to 29 bases. Wider ones need more: the buffer
//! has further copies of the bases, and without a buffer the word one byte
//! later has the rest. Rows without a break have a loop for each k: with
//! constant shifts, most codes are a single instruction.
//!
//! One strand on AArch64 is different. Compilers turn such a loop into vectors,
//! which Apple CPUs run faster than scalars, but Neoverse only at half the
//! speed. Outside of Apple systems all k up to 29 share a loop that compilers
//! leave scalar, see [`SCALAR`].

use super::short::eight;
use super::{BYTES, Chunk, STARTS, TILES, ascending, native};
use crate::dna::Record;
use crate::format::Format;

/// Bytes `r..r + 8` of a tile with the bases of one strand in order.
#[inline(always)]
fn word<F: Format>(tile: &[u8], r: usize, reverse: bool) -> u64 {
    let bytes = *tile[r..].first_chunk().unwrap();
    if ascending::<F>(reverse) {
        u64::from_le_bytes(bytes)
    } else {
        u64::from_be_bytes(bytes)
    }
}

/// The 32 bases of the forward strand from base `q` of a word, for `q < 4`.
/// `next` is the word one byte later. Where the two overlap they agree, so an
/// OR joins them. Taking only the missing bases from a whole word would need a
/// slower instruction. If the first base is in the high digits, the last byte
/// of `next` alone is enough.
#[inline(always)]
fn join<F: Format>(word: u64, next: u64, q: usize) -> u64 {
    if ascending::<F>(false) {
        word >> (2 * q) | next << (8 - 2 * q)
    } else {
        word << (2 * q) | next >> (8 - 2 * q)
    }
}

/// Starts of a row whose windows of k bases share a load.
const fn group(k: usize) -> usize {
    match k {
        ..30 => 4,
        30 | 31 => 2,
        _ => 1,
    }
}

/// Whether one strand is better scanned without vectors. The target system
/// stands for the CPU here: AArch64 is Apple silicon on Apple systems, and most
/// likely Neoverse or similar elsewhere.
pub(crate) const SCALAR: bool = cfg!(all(target_arch = "aarch64", not(target_vendor = "apple")));

/// The codes of a row, each from the word of its group.
#[inline(always)]
fn row<F: Format>(words: [u64; 4], k: usize, masks: Masks, r: usize, reverse: bool) -> [u64; 4] {
    let mut codes = [0; 4];
    let mut p = 0;
    if let Some(spare) = masks.spare {
        // One shift by a variable for the row, then constant ones.
        let up = ascending::<F>(reverse);
        let word = if up {
            words[0]
        } else {
            words[0] >> (spare & 63)
        };
        while p < 4 {
            let below = if up { p } else { 3 - p };
            let mask = if p == 0 { masks.top[r % 2] } else { masks.rest };
            codes[p] = word >> (2 * below) & mask;
            p += 1;
        }
        return codes;
    }
    while p < 4 {
        let i = p % group(k);
        let below = if ascending::<F>(reverse) {
            i
        } else {
            32 - k - i
        };
        let mask = if below + k == 32 {
            masks.top[r % 2]
        } else {
            masks.rest
        };
        codes[p] = words[p] >> (2 * below);
        // Compilers can miss that the mask of 32 bases has no effect.
        if k < 32 {
            codes[p] &= mask;
        }
        p += 1;
    }
    codes
}

/// Run one copy of an expression for each k, which is a constant in it.
///
/// The function that it calls is inlined only without debug assertions. A
/// build without optimization would otherwise keep the locals of all copies
/// on the stack at once.
macro_rules! for_k {
    ($of:ident as $k:ident => $run:expr) => {
        for_k!($of, $k, $run, 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32)
    };
    ($of:ident, $k:ident, $run:expr, $($value:literal)*) => {
        match $of {
            $($value => { const $k: usize = $value; $run })*
            _ => unreachable!("k was checked"),
        }
    };
}

/// Masks of k bases.
///
/// A code at the top of a word needs a shift alone, and one of 4, 8 or 16
/// bases can be a whole register. Compilers fold either into the addition of
/// a sum, which keeps them from adding codes in any other order. A mask that
/// they do not know prevents that, for one more instruction. Additions on
/// x86-64 have no shift, and a mask that differs from the others would keep
/// four codes out of one vector.
#[derive(Clone, Copy)]
struct Masks {
    /// For codes at the top of a word in even and odd rows.
    top: [u64; 2],
    rest: u64,
    /// Bits below the last code of a big-endian word, if k is not a constant.
    spare: Option<u32>,
}

impl Masks {
    /// For a loop that all k up to 29 share. Hides everything about k, and
    /// that the masks are the same. That keeps the loop scalar.
    #[inline(always)]
    fn shared(k: usize) -> Self {
        use core::hint::black_box;
        let mask = u64::MAX >> (64 - 2 * k);
        Self {
            top: [black_box(mask); 2],
            rest: black_box(mask),
            spare: Some(black_box(2 * (29 - k) as u32)),
        }
    }

    /// With the given ones hidden from the compiler.
    #[inline(always)]
    fn new<const STRANDS: usize>(k: usize, top: [bool; 2], rest: bool) -> Self {
        let mask = u64::MAX >> (64 - 2 * k);
        let hide = |hide| {
            if hide && !(STRANDS == 1 && cfg!(target_arch = "x86_64")) {
                core::hint::black_box(mask)
            } else {
                mask
            }
        };
        Self {
            top: top.map(hide),
            rest: hide(rest),
            spare: None,
        }
    }
}

/// Visit all starts of consecutive tiles, of which `pos` is the first start.
/// `blocks` has the bases of the forward strand and eight bytes after them.
#[cfg_attr(not(debug_assertions), inline(always))]
fn direct<F: Format, const STRANDS: usize>(
    blocks: &[[u8; 8]],
    pos: usize,
    k: usize,
    split: bool,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    let masks = Masks::new::<STRANDS>(k, [split && k > 28; 2], false);
    // A counted loop without a test that could end it early, so that
    // compilers can combine tiles.
    for (t, tile) in blocks.windows(2).enumerate() {
        let tile = tile.as_flattened();
        let mut here = word::<F>(tile, 0, false);
        for r in 0..STARTS / 4 {
            let next = word::<F>(tile, r + 1, false);
            let mut words = [here; 4];
            for (p, word) in words.iter_mut().enumerate().skip(group(k)) {
                *word = join::<F>(here, next, p - p % group(k));
            }
            let words = [words; STRANDS];
            four::<F, STRANDS>(words, pos + STARTS * t, r, k, masks, visit);
            here = next;
        }
    }
}

/// Visit all starts of a tile in the buffer.
#[inline(always)]
fn full<F: Format, const PLANES: usize, const STRANDS: usize>(
    tile: [[&[u8]; PLANES]; STRANDS],
    pos: usize,
    k: usize,
    masks: Masks,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    // Two loops for two strands, since compilers only unroll small ones.
    let half = STARTS / 4 / STRANDS;
    for r in 0..half {
        four::<F, STRANDS>(load::<F, PLANES, STRANDS>(tile, r), pos, r, k, masks, visit);
    }
    if STRANDS > 1 {
        for r in half..STARTS / 4 {
            four::<F, STRANDS>(load::<F, PLANES, STRANDS>(tile, r), pos, r, k, masks, visit);
        }
    }
}

/// The word of each start of a row, from the copy for its group.
#[inline(always)]
fn load<F: Format, const PLANES: usize, const STRANDS: usize>(
    tile: [[&[u8]; PLANES]; STRANDS],
    r: usize,
) -> [[u64; 4]; STRANDS] {
    let mut words = [[0; 4]; STRANDS];
    for s in 0..STRANDS {
        for p in 0..4 {
            words[s][p] = word::<F>(tile[s][p * PLANES / 4], r, s == 1);
        }
    }
    words
}

/// Visit the starts of a tile in the buffer that have a hit.
#[inline(always)]
fn part<F: Format, const PLANES: usize, const STRANDS: usize>(
    tile: [[&[u8]; PLANES]; STRANDS],
    live: u32,
    pos: usize,
    k: usize,
    masks: Masks,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    let group = 4 / PLANES;
    for r in 0..STARTS / 4 {
        let mut hits = live >> (4 * r) & 15;
        if hits == 15 {
            four::<F, STRANDS>(load::<F, PLANES, STRANDS>(tile, r), pos, r, k, masks, visit);
            continue;
        }
        while hits != 0 {
            let p = hits.trailing_zeros() as usize;
            let mut codes = [0; STRANDS];
            for s in 0..STRANDS {
                let bases = word::<F>(tile[s][p / group], r, s == 1);
                let i = p % group;
                let below = if ascending::<F>(s == 1) {
                    i
                } else {
                    32 - k - i
                };
                codes[s] = bases >> (2 * below) & masks.rest;
            }
            visit(pos + 4 * r + p, codes, k.is_multiple_of(2));
            hits &= hits - 1;
        }
    }
}

/// Visit the four starts of a row, for a constant k.
#[inline(always)]
fn four<F: Format, const STRANDS: usize>(
    words: [[u64; 4]; STRANDS],
    pos: usize,
    r: usize,
    k: usize,
    masks: Masks,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    // All codes before the first call. It may store them, for all the
    // compiler knows into the bases.
    let mut codes = [[0; STRANDS]; 4];
    for s in 0..STRANDS {
        let row = row::<F>(words[s], k, masks, r, s == 1);
        for p in 0..4 {
            codes[p][s] = row[p];
        }
    }
    let start = pos + 4 * r;
    let tie = k.is_multiple_of(2);
    visit(start, codes[0], tie);
    visit(start + 1, codes[1], tie);
    visit(start + 2, codes[2], tie);
    visit(start + 3, codes[3], tie);
}

/// The payload of a record from which a scan can read its codes as they are:
/// packed bases without breaks from a whole byte on, for one strand in the
/// native format. With [`SCALAR`] loops this only pays in short records.
#[inline(always)]
pub(crate) fn payload<'a, F: Format, const STRANDS: usize>(record: Record<'a>) -> Option<&'a [u8]> {
    if STRANDS == 1
        && native::<F>(false)
        && let Record::Packed(view) = record
        && let (bytes, [], 0, _) = view.planes()
    {
        return Some(bytes);
    }
    None
}

/// Visit the first `starts` windows of a [`payload`]. `split` is for
/// callbacks that may add codes as they are. The last argument of `visit` tells
/// whether the codes of two strands can be equal. No base is its own complement,
/// so a window with a base in the middle differs from its reverse complement.
#[inline(always)]
pub(crate) fn unbuffered<F: Format, const STRANDS: usize>(
    bytes: &[u8],
    starts: usize,
    k: usize,
    split: bool,
    mut visit: impl FnMut(usize, [u64; STRANDS], bool),
) {
    let blocks = bytes.as_chunks().0;
    let tiles = (starts / STARTS).min(blocks.len().saturating_sub(1));
    if tiles > 0 {
        let blocks = &blocks[..=tiles];
        for_k!(k as K => direct::<F, STRANDS>(blocks, 0, K, split, &mut visit));
    }
    for r in 8 * tiles..starts.div_ceil(4) {
        let here = eight(bytes, r);
        // One byte is all that the native form needs of the next word.
        let next = bytes.get(r + 8).copied().unwrap_or(0).into();
        // All four codes first, since a short record has few rows to learn
        // from which of them end early.
        let mut codes = [0; 4];
        for (p, code) in codes.iter_mut().enumerate() {
            *code = join::<F>(here, next, p) >> (64 - 2 * k as u32);
        }
        for (p, code) in codes.into_iter().enumerate() {
            if 4 * r + p < starts {
                visit(4 * r + p, [code; STRANDS], k.is_multiple_of(2));
            }
        }
    }
}

/// Visit every start with a hit and its codes on each strand, by way of a
/// buffer. Leaves the starts after the last whole tile of a clean record to
/// the caller. Returns the number of tiles before them. For `split` and
/// `visit` see [`unbuffered`].
#[inline(always)]
pub(crate) fn buffered<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    split: bool,
    mut visit: impl FnMut(usize, [u64; STRANDS], bool),
) -> usize {
    let starts = (record.len() + 1).saturating_sub(k);
    let tiles = if record.is_clean() {
        starts / STARTS
    } else {
        starts.div_ceil(STARTS)
    };
    if STRANDS == 1 && SCALAR {
        let visit = &mut visit;
        match k {
            ..30 => chunks::<F, 1, STRANDS>(record, tiles, k, split, true, visit),
            30 => chunks::<F, 2, STRANDS>(record, tiles, 30, split, false, visit),
            31 => chunks::<F, 2, STRANDS>(record, tiles, 31, split, false, visit),
            _ => chunks::<F, 4, STRANDS>(record, tiles, 32, split, false, visit),
        }
        return tiles;
    }
    for_k!(k as K => match const { 4 / group(K) } {
        1 => chunks::<F, 1, STRANDS>(record, tiles, K, split, false, &mut visit),
        2 => chunks::<F, 2, STRANDS>(record, tiles, K, split, false, &mut visit),
        _ => chunks::<F, 4, STRANDS>(record, tiles, K, split, false, &mut visit),
    });
    tiles
}

impl<const PLANES: usize, const STRANDS: usize> Chunk<PLANES, STRANDS> {
    /// The bytes of tile `t` in each copy, and eight more.
    #[inline(always)]
    fn tile_bytes<'a, F: Format>(
        &'a self,
        shared: Option<&'a [u8; BYTES]>,
        t: usize,
    ) -> [[&'a [u8]; PLANES]; STRANDS] {
        // Written out, since a loop here would take compilers long. There is
        // one for each k.
        let mut tile: [[&[u8]; PLANES]; STRANDS] = [[&[]; PLANES]; STRANDS];
        tile[0][0] = self.copy::<F>(shared, t, 0, 0);
        if PLANES > 1 {
            tile[0][1] = self.copy::<F>(shared, t, 0, 1);
        }
        if PLANES > 2 {
            tile[0][2] = self.copy::<F>(shared, t, 0, 2);
            tile[0][3] = self.copy::<F>(shared, t, 0, 3);
        }
        if STRANDS > 1 {
            tile[1][0] = self.copy::<F>(shared, t, 1, 0);
            if PLANES > 1 {
                tile[1][1] = self.copy::<F>(shared, t, 1, 1);
            }
            if PLANES > 2 {
                tile[1][2] = self.copy::<F>(shared, t, 1, 2);
                tile[1][3] = self.copy::<F>(shared, t, 1, 3);
            }
        }
        tile
    }

    #[inline(always)]
    fn copy<'a, F: Format>(
        &'a self,
        shared: Option<&'a [u8; BYTES]>,
        t: usize,
        s: usize,
        p: usize,
    ) -> &'a [u8] {
        let bytes = if p == 0 && native::<F>(s == 1) {
            shared.unwrap_or(&self.bases.bytes)
        } else {
            &self.strands[s][p]
        };
        &bytes[8 * (t % TILES)..][..16]
    }
}

/// Visit the starts of the first `tiles` tiles. `common` is for a loop that
/// more than one k uses.
#[cfg_attr(not(debug_assertions), inline(always))]
fn chunks<F: Format, const PLANES: usize, const STRANDS: usize>(
    record: Record<'_>,
    tiles: usize,
    k: usize,
    split: bool,
    common: bool,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    let mut chunk = Chunk::<PLANES, STRANDS>::EMPTY;
    let mut shared = None;
    // See `tiles` for the copy.
    let own = record;
    let masks = if common {
        Masks::shared(k)
    } else {
        // Compilers make other loops for x86-64 if the masks are an argument.
        let whole = split && matches!(k, 4 | 8 | 16);
        Masks::new::<STRANDS>(k, [split, split && k > 29], whole)
    };
    if STRANDS == 1 && cfg!(target_arch = "x86_64") {
        // Compilers turn the four codes of a row into one vector operation
        // in the loop for packed bases, but not in `full`.
        for first in (0..tiles).step_by(TILES) {
            let count = TILES.min(tiles - first);
            shared = chunk.fill::<F>(&own, STARTS * first, k, count);
            if own.is_clean() || chunk.live[..count].iter().all(|live| *live == u32::MAX) {
                let bytes = if native::<F>(false) {
                    shared.unwrap_or(&chunk.bases.bytes)
                } else {
                    &chunk.strands[0][0]
                };
                let blocks = &bytes.as_chunks().0[..=count];
                direct::<F, STRANDS>(blocks, STARTS * first, k, split, visit);
                continue;
            }
            for i in first..first + count {
                let live = chunk.live[i % TILES];
                let tile = chunk.tile_bytes::<F>(shared, i);
                if live == u32::MAX {
                    full::<F, PLANES, STRANDS>(tile, STARTS * i, k, masks, visit);
                } else if live != 0 {
                    part::<F, PLANES, STRANDS>(tile, live, STARTS * i, k, masks, visit);
                }
            }
        }
        return;
    }
    // Compilers know that the low five bits of a first start are zero. On AArch64
    // they then insert the rest of a position there, which takes two
    // instructions. If they do not know, they add.
    let origin = if cfg!(target_arch = "aarch64") {
        core::hint::black_box(0)
    } else {
        0
    };
    // Compilers for x86-64 make other loops of a sum with zero.
    let at = |i: usize| {
        if cfg!(target_arch = "aarch64") {
            origin + STARTS * i
        } else {
            STARTS * i
        }
    };
    if record.is_clean() {
        // One loop over all tiles, in which compilers can tell how far a
        // write index of the callback moves.
        for i in 0..tiles {
            if i.is_multiple_of(TILES) {
                shared = chunk.fill::<F>(&own, STARTS * i, k, tiles - i);
            }
            let tile = chunk.tile_bytes::<F>(shared, i);
            full::<F, PLANES, STRANDS>(tile, at(i), k, masks, visit);
        }
        return;
    }
    for i in 0..tiles {
        if i.is_multiple_of(TILES) {
            shared = chunk.fill::<F>(&own, STARTS * i, k, tiles - i);
        }
        let live = chunk.live[i % TILES];
        let tile = chunk.tile_bytes::<F>(shared, i);
        if live == u32::MAX {
            full::<F, PLANES, STRANDS>(tile, at(i), k, masks, visit);
        } else if live != 0 {
            part::<F, PLANES, STRANDS>(tile, live, at(i), k, masks, visit);
        }
    }
}
