//! Contiguous windows of up to 32 bases at consecutive starts.
//!
//! Loads begin at every fourth base, where a byte of packed bases begins.
//! One unaligned 64-bit load covers the windows at all four starts from
//! there if they have at most 29 bases. A shift and a mask, constant for
//! each k, then give the code. Wider windows read two or four copies of the
//! bases, each moved ahead for its own starts.
//!
//! No window needs a reverse complement or conversion of its own. Each
//! strand and format has its own copy of the bases, made byte by byte: a
//! big-endian load has the first base in the high digits, a little-endian
//! load of bytes with their digits reversed has it in the low ones. The
//! native format reads the forward strand from the record where it can.
//! Short records take the simpler way in [`short`].

use crate::dna::Record;
use crate::format::{Encoding, Format, lsb};

mod lanes;
mod short;
mod source;
pub(crate) use lanes::Pair;
pub(crate) use short::{Aligned, SHORT, short};
use source::Bases;
pub(crate) use source::block;

/// Starts per tile. A window of 32 bases at the last one needs 63.
pub(crate) const STARTS: usize = 32;

/// Codes that one callback of the block scans can receive.
pub(crate) const LANES: usize = 8;

/// Tiles per chunk.
const TILES: usize = 32;

/// Bytes of four bases per chunk. Windows of the last start reach into the
/// first additional eight. The others round up to whole vectors.
const BYTES: usize = 8 * (TILES + 2);

/// Whether the first base of a load is in the low digits.
const fn ascending<F: Format>(reverse: bool) -> bool {
    lsb::<F>() != reverse
}

/// Whether a strand can use the native digits as they are.
const fn native<F: Format>(reverse: bool) -> bool {
    matches!(F::ENCODING, Encoding::Acgt) && !lsb::<F>() && !reverse
}

/// The native digits of four bases, turned to `F` and one strand.
#[inline(always)]
fn turn<F: Format>(digits: u8, reverse: bool) -> u8 {
    // Complement while the digits are native, where it is a NOT.
    let digits = if reverse { !digits } else { digits };
    let digits = match F::ENCODING {
        Encoding::Acgt => digits,
        Encoding::Actg => digits ^ (digits >> 1 & 0x55),
    };
    if !ascending::<F>(reverse) {
        return digits;
    }
    let digits = digits.rotate_left(4);
    (digits & 0x33) << 2 | (digits >> 2 & 0x33)
}

/// The bases of `STRANDS` strands from 1024 starts on. Copy p is moved
/// ahead by `4 / PLANES * p` bases.
#[derive(Clone, Debug)]
struct Chunk<const PLANES: usize, const STRANDS: usize> {
    strands: [[[u8; BYTES]; PLANES]; STRANDS],
    bases: Bases,
    /// Starts with a hit in each tile, unless the record is clean.
    live: [u32; TILES],
}

impl<const PLANES: usize, const STRANDS: usize> Chunk<PLANES, STRANDS> {
    const EMPTY: Self = Self {
        strands: [[[0; BYTES]; PLANES]; STRANDS],
        bases: Bases::EMPTY,
        live: [0; TILES],
    };

    /// Read the bases from `pos` on for the windows of `k` bases in up to
    /// `tiles` tiles. Returns those of the record itself if they are in the
    /// native form there.
    #[inline(never)]
    fn fill<'a, F: Format>(
        &mut self,
        record: Record<'a>,
        pos: usize,
        k: usize,
        tiles: usize,
    ) -> Option<&'a [u8; BYTES]> {
        let tiles = tiles.min(TILES);
        let shared = self.bases.load(record, pos, tiles);
        let bytes = shared.unwrap_or(&self.bases.bytes);
        // Bytes that the windows of these tiles reach.
        let used = 8 * (tiles + 1);
        for (strand, reverse) in self.strands.iter_mut().zip([false, true]) {
            for (p, plane) in strand.iter_mut().enumerate() {
                let bits = 8 / PLANES * p;
                let pairs = bytes[..used].iter().zip(&bytes[1..=used]);
                let out = plane[..used].iter_mut();
                if p > 0 {
                    for (out, (here, next)) in out.zip(pairs) {
                        *out = turn::<F>(here << bits | next >> (8 - bits), reverse);
                    }
                } else if !native::<F>(reverse) {
                    for (out, here) in out.zip(bytes) {
                        *out = turn::<F>(*here, reverse);
                    }
                }
            }
        }
        if !record.is_clean() {
            let live = &mut self.live[..tiles];
            if self.bases.unbroken(tiles) {
                live.fill(u32::MAX);
            } else {
                for (t, live) in live.iter_mut().enumerate() {
                    *live = runs(self.bases.flags(t), k);
                }
            }
        }
        shared
    }

    /// The windows at the 32 starts of tile `t`.
    #[inline(always)]
    fn tile<'a>(&'a self, shared: Option<&'a [u8; BYTES]>, t: usize) -> Tile<'a, PLANES, STRANDS> {
        Tile {
            strands: &self.strands,
            native: shared.unwrap_or(&self.bases.bytes),
            at: 8 * (t % TILES),
        }
    }
}

/// The windows at 32 starts on each strand. Those at the same start cover
/// the same bases of the input.
///
/// This holds no array of references, and the code that uses it avoids
/// helpers with closures such as `from_fn`. Either can end up in memory or as
/// a call and then hides constants from the hot loops.
#[derive(Clone, Copy)]
pub(crate) struct Tile<'a, const PLANES: usize, const STRANDS: usize> {
    strands: &'a [[[u8; BYTES]; PLANES]; STRANDS],
    native: &'a [u8; BYTES],
    /// The byte of the first start, a multiple of eight.
    at: usize,
}

impl<const PLANES: usize, const STRANDS: usize> Tile<'_, PLANES, STRANDS> {
    /// Eight or sixteen bytes from the given row of copy `p`.
    #[inline(always)]
    fn load<F: Format, const N: usize>(&self, strand: usize, p: usize, row: usize) -> &[u8; N] {
        let plane = if p == 0 && native::<F>(strand == 1) {
            self.native
        } else {
            &self.strands[strand][p]
        };
        plane[self.at + row..].first_chunk().unwrap()
    }

    /// The bases from start `4 * (row + p / PLANES)` on one strand.
    #[inline(always)]
    fn word<F: Format>(&self, strand: usize, p: usize, row: usize) -> u64 {
        let bytes = *self.load::<F, 8>(strand, p, row);
        if ascending::<F>(strand == 1) {
            u64::from_le_bytes(bytes)
        } else {
            u64::from_be_bytes(bytes)
        }
    }

    /// The code of `k` bases at start `4 * row + phase` on each strand.
    /// `mask` keeps `k` digits.
    #[inline(always)]
    pub(crate) fn code<F: Format>(
        &self,
        k: usize,
        mask: u64,
        row: usize,
        phase: usize,
    ) -> [u64; STRANDS] {
        let group = 4 / PLANES;
        let mut codes = [0; STRANDS];
        let mut strand = 0;
        while strand < STRANDS {
            let word = self.word::<F>(strand, phase / group, row);
            codes[strand] = cut::<F>(word, strand == 1, k, mask, phase % group);
            strand += 1;
        }
        codes
    }

    /// The codes of `k` bases at the starts `4 * row..` on each strand, for
    /// one row after the other. `next` passes from each row to the next.
    ///
    /// The first code of a big-endian load is at its top. For up to 28 bases
    /// the load before has it too, in a better place, see [`mask`].
    #[inline(always)]
    pub(crate) fn row<F: Format>(
        &self,
        k: usize,
        mask: u64,
        row: usize,
        next: &mut [u64; STRANDS],
    ) -> [[u64; STRANDS]; 4] {
        let group = 4 / PLANES;
        let mut codes = [[0; STRANDS]; 4];
        let mut strand = 0;
        while strand < STRANDS {
            let reverse = strand == 1;
            let mut p = 0;
            while p < PLANES {
                let word = self.word::<F>(strand, p, row);
                let mut j = 0;
                while j < group {
                    codes[group * p + j][strand] = cut::<F>(word, reverse, k, mask, j);
                    j += 1;
                }
                if k <= 28 && !ascending::<F>(reverse) {
                    if row > 0 {
                        codes[0][strand] = next[strand];
                    }
                    next[strand] = cut::<F>(word, reverse, k, mask, 4);
                }
                p += 1;
            }
            strand += 1;
        }
        codes
    }
}

/// The code of `k` bases after the first `skip` bases of a load.
#[inline(always)]
fn cut<F: Format>(word: u64, reverse: bool, k: usize, mask: u64, skip: usize) -> u64 {
    let below = if ascending::<F>(reverse) {
        skip
    } else {
        32 - k - skip
    };
    let digits = word >> (2 * below);
    if below + k == 32 {
        digits & mask
    } else {
        digits & u64::MAX >> (64 - 2 * k)
    }
}

/// Copies of the bases for blocks of windows with 30 or 31 bases.
#[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
pub(crate) const BLOCK_PLANES: usize = 4;
#[cfg(not(all(feature = "simd", target_arch = "aarch64", target_feature = "neon")))]
pub(crate) const BLOCK_PLANES: usize = 2;

impl<const PLANES: usize, const STRANDS: usize> Tile<'_, PLANES, STRANDS> {
    /// The codes at the eight starts from `8 * group` on each strand.
    #[inline(always)]
    pub(crate) fn block<F: Format>(
        &self,
        k: usize,
        mask: u64,
        group: usize,
    ) -> [[u64; LANES]; STRANDS] {
        let mut out = [[0; LANES]; STRANDS];
        #[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
        if PLANES == 4 {
            // Every window is at the end of its own load. A vector takes two
            // at a time, with one operation to bring them there.
            for (strand, out) in out.iter_mut().enumerate() {
                for (i, out) in out.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                    let (row, phase) = (2 * group + i / 2, i % 2 * 2);
                    let planes = [
                        self.load::<F, 16>(strand, phase, 0),
                        self.load::<F, 16>(strand, phase + 1, 0),
                    ];
                    // `splat` has a loop, which can become a library call.
                    let pair = |x| wide::u64x2::from_array([x, x]);
                    let codes = if ascending::<F>(strand == 1) {
                        lanes::columns::<false>(planes, row) & pair(u64::MAX >> (64 - 2 * k))
                    } else if k == 32 {
                        lanes::columns::<true>(planes, row)
                    } else {
                        // Also unknown to the compiler, see [`mask`].
                        let shift = u64::from(mask.leading_zeros());
                        lanes::columns::<true>(planes, row) >> pair(shift)
                    };
                    *out = codes.to_array();
                }
            }
            return out;
        }
        let per_load = 4 / PLANES;
        let mut strand = 0;
        while strand < STRANDS {
            let mut load = 0;
            while load < 2 * PLANES {
                let word = self.word::<F>(strand, load % PLANES, 2 * group + load / PLANES);
                let mut j = 0;
                while j < per_load {
                    out[strand][per_load * load + j] = cut::<F>(word, strand == 1, k, mask, j);
                    j += 1;
                }
                load += 1;
            }
            strand += 1;
        }
        out
    }
}

/// The mask of `k` digits, but unknown to the compiler. A code at the
/// top of its load needs a shift alone. Compilers fold that into the next
/// operation, which costs a sum more than the mask does.
#[inline(always)]
pub(crate) fn mask(k: usize) -> u64 {
    core::hint::black_box(u64::MAX >> (64 - 2 * k))
}

/// Visit every tile of a record with a hit: its first start, the starts
/// with a hit and the windows of `k` bases there.
///
/// There are two calls of `visit`, so that callers are compiled into the
/// loops. Whole tiles of a record without breaks have their own, in which
/// the compiler can see that every visit covers all 32 starts.
#[inline(always)]
pub(crate) fn tiles<F: Format, const PLANES: usize, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    mut visit: impl FnMut(usize, u32, Tile<'_, PLANES, STRANDS>),
) {
    let starts = (record.len() + 1).saturating_sub(k);
    let count = starts.div_ceil(STARTS);
    if count == 0 {
        return;
    }
    let clean = record.is_clean();
    let whole = if clean { starts / STARTS } else { 0 };
    let mut chunk = Chunk::<PLANES, STRANDS>::EMPTY;
    let mut shared = None;
    for i in 0..whole {
        if i.is_multiple_of(TILES) {
            shared = chunk.fill::<F>(record, STARTS * i, k, count - i);
        }
        visit(STARTS * i, u32::MAX, chunk.tile(shared, i));
    }
    for i in whole..count {
        if i.is_multiple_of(TILES) {
            shared = chunk.fill::<F>(record, STARTS * i, k, count - i);
        }
        let live = if clean {
            low(starts - STARTS * i) as u32
        } else {
            chunk.live[i % TILES]
        };
        if live != 0 {
            visit(STARTS * i, live, chunk.tile(shared, i));
        }
    }
}

/// Starts whose next `span` flags are all set.
#[inline]
fn runs(mut flags: u64, span: usize) -> u32 {
    // Intersect two shorter runs, which overlap unless the span is a
    // power of two.
    let mut have = 1;
    if span >= 16 {
        flags &= flags >> 1;
        flags &= flags >> 2;
        flags &= flags >> 4;
        flags &= flags >> 8;
        have = 16;
    } else {
        while 2 * have <= span {
            flags &= flags >> have;
            have *= 2;
        }
    }
    (flags & (flags >> (span - have))) as u32
}

/// The low `n` flags, for any `n`.
#[inline(always)]
fn low(n: usize) -> u64 {
    if n >= 64 { u64::MAX } else { (1 << n) - 1 }
}
