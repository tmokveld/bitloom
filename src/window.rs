//! Windows of up to 32 bases at consecutive starts, for contiguous and
//! spaced words alike.
//!
//! A [`Chunk`] covers 512 starts. For each strand it holds four copies of
//! the bases, shifted by zero to three places, so that the window at
//! **any** start is one unaligned 64-bit load. Orientation, format and
//! window length are settled while the chunk is filled, a whole vector at a
//! time. No window needs a reverse complement or conversion of its own.
//! Records with at most 32 starts skip the chunk, see [`Short`].

use crate::dna::Record;
use crate::format::{Format, lsb};

mod lanes;
mod short;
mod source;
pub(crate) use lanes::Pair;
pub(crate) use short::Short;
use source::Bases;
pub(crate) use source::block;

/// Starts per tile. A window of 32 bases at the last one needs 63.
pub(crate) const STARTS: usize = 32;

/// Codes that one callback of the block scans can receive.
pub(crate) const LANES: usize = 8;

/// Tiles per chunk.
pub(crate) const TILES: usize = 16;

/// Words of 32 bases per chunk. Windows of the last start reach into the
/// first additional word. The second rounds up to whole vectors.
const WORDS: usize = TILES + 2;

/// The bases of a chunk, four per byte.
const BYTES: usize = 8 * WORDS;

/// One strand of a chunk. Read as a little-endian number, plane r is moved
/// so that a window at start 4b + r ends on a byte boundary.
#[derive(Clone, Copy, Debug)]
struct Phases([[u8; BYTES]; 4]);

/// The native digits of 64 bases, turned to `F` and one strand. The first
/// base ends up in the top bits of the first lane, or with `LOW` in the
/// bottom bits. Works on whole vectors.
#[inline(always)]
fn turn<F: Format, const LOW: bool, const COMPLEMENT: bool>(bytes: &[u8; 16]) -> Pair {
    let words = bytes.as_chunks::<8>().0;
    let digits = if LOW {
        // Little-endian words already have the first byte lowest.
        Pair::new([0, 1].map(|i| u64::from_le_bytes(words[i]))).swap_in_bytes()
    } else {
        Pair::new([0, 1].map(|i| u64::from_be_bytes(words[i])))
    };
    // Complement while the digits are native, where it is a NOT.
    let digits = if COMPLEMENT { digits.not() } else { digits };
    digits.recode::<F>()
}

impl Phases {
    const ZERO: Self = Self([[0; BYTES]; 4]);

    /// Fill what the windows of the first `tiles` tiles need.
    #[inline(always)]
    fn fill<F: Format, const LOW: bool, const COMPLEMENT: bool>(
        &mut self,
        bytes: &[u8; BYTES],
        span: usize,
        tiles: usize,
    ) {
        // Room for one word before the bases and for reading past them.
        let mut words = [0; WORDS + 4];
        let used = (tiles / 2 + 1).min(WORDS / 2);
        let blocks = bytes.as_chunks::<16>().0;
        for (i, block) in blocks[..used].iter().enumerate() {
            let turned = turn::<F, LOW, COMPLEMENT>(block);
            if LOW {
                turned.write(&mut words, 1 + 2 * i);
            } else {
                turned.write(&mut words, 2 * i);
            }
        }
        for (phase, plane) in self.0.iter_mut().enumerate() {
            let plane = plane.as_chunks_mut::<16>().0;
            if LOW {
                // Bits `first..` of the number whose lowest word is first.
                let first = 2 * (phase + span);
                let words: &[u64; WORDS + 1] = words[first / 64..].first_chunk().unwrap();
                let bits = first as u32 % 64;
                for (i, out) in plane[..used].iter_mut().enumerate() {
                    let (low, high) = (Pair::read(words, 2 * i), Pair::read(words, 2 * i + 1));
                    *out = low.shr(bits).or(high.shl_wide(64 - bits)).bytes();
                }
            } else {
                // Later words are lower, so they are stored in reverse.
                let bits = 2 * phase as u32;
                for (i, out) in plane.iter_mut().rev().take(used).enumerate() {
                    let (high, low) = (Pair::read(&words, 2 * i), Pair::read(&words, 2 * i + 1));
                    *out = high.shl(bits).or(low.shr_wide(64 - bits)).swap().bytes();
                }
            }
        }
    }
}

/// The planes of `STRANDS` strands and the flags of 512 starts.
#[derive(Clone, Debug)]
pub(crate) struct Chunk<const STRANDS: usize> {
    strands: [Phases; STRANDS],
    bases: Bases,
}

impl<const STRANDS: usize> Chunk<STRANDS> {
    pub(crate) const EMPTY: Self = Self {
        strands: [Phases::ZERO; STRANDS],
        bases: Bases::EMPTY,
    };

    /// Read the bases from `pos` on, which may lie past the end, for the
    /// windows of `span` bases in up to `tiles` tiles.
    #[inline(never)]
    pub(crate) fn fill<F: Format>(
        &mut self,
        record: Record<'_>,
        pos: usize,
        span: usize,
        tiles: usize,
    ) {
        let bytes = self.bases.load(record, pos, tiles);
        let (forward, reverse) = self.strands.split_first_mut().expect("one strand");
        if lsb::<F>() {
            forward.fill::<F, true, false>(bytes, span, tiles);
        } else {
            forward.fill::<F, false, false>(bytes, span, tiles);
        }
        if let [reverse] = reverse {
            if lsb::<F>() {
                reverse.fill::<F, false, true>(bytes, span, tiles);
            } else {
                reverse.fill::<F, true, true>(bytes, span, tiles);
            }
        }
    }

    /// Windows of one strand at the 32 starts of tile `t`. The one at start
    /// j covers the same input bases on both strands. With one strand,
    /// both are the forward one.
    #[inline(always)]
    pub(crate) fn tile<F: Format>(&self, t: usize, reverse: bool) -> Tile<'_> {
        let reverse = reverse && STRANDS == 2;
        let low = lsb::<F>() != reverse;
        let at = 8 * if low { t } else { TILES - t };
        let planes = &self.strands[usize::from(reverse)].0;
        let planes = [0, 1, 2, 3].map(|r| planes[r][at..].first_chunk().unwrap());
        Tile { planes, low }
    }

    /// Validity of the 64 bases from the first start of tile `t`.
    #[inline(always)]
    pub(crate) fn flags(&self, t: usize) -> u64 {
        self.bases.flags(t)
    }
}

/// The windows of one strand at 32 starts. Each is returned with its most
/// significant digit in the top bits. The bits below the window are those
/// of its neighbors.
#[derive(Clone, Copy)]
pub(crate) struct Tile<'a> {
    planes: [&'a [u8; 16]; 4],
    /// Whether later starts are at higher addresses.
    low: bool,
}

impl Tile<'_> {
    /// The window at start `4 * row + phase`, for `row < 8`.
    #[inline(always)]
    pub(crate) fn word(&self, row: usize, phase: usize) -> u64 {
        let byte = if self.low { row } else { 8 - row };
        u64::from_le_bytes(*self.planes[phase][byte..].first_chunk().unwrap())
    }

    /// The windows at starts `2i` and `2i + 1`, for `i < 16`.
    #[inline(always)]
    pub(crate) fn pair(&self, i: usize) -> Pair {
        let (row, phase) = (i / 2, i % 2 * 2);
        #[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
        {
            // One table lookup reads both from registers.
            let byte = if self.low { row } else { 8 - row };
            Pair::columns([self.planes[phase], self.planes[phase + 1]], byte)
        }
        #[cfg(not(all(feature = "simd", target_arch = "aarch64", target_feature = "neon")))]
        Pair::new([self.word(row, phase), self.word(row, phase + 1)])
    }
}

/// Visit the 32 starts of each tile with a hit, the live ones as a mask,
/// with their windows on both strands. Windows have `span <= 32` bases.
///
/// There are two calls of `visit`, so that callers are compiled into the
/// loops. Whole tiles of a record without breaks have their own, in which
/// the compiler can see that every visit covers all 32 starts.
#[inline(always)]
pub(crate) fn tiles<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    span: usize,
    mut visit: impl FnMut(usize, u32, Tile<'_>, Tile<'_>),
) {
    let starts = (record.len() + 1).saturating_sub(span);
    let count = starts.div_ceil(STARTS);
    let mut clean = 0;
    let mut short = None;
    let mut chunk = None;
    if count == 1 {
        short = Some(Short::new(record).planes::<F, STRANDS>(span));
    } else if count > 1 {
        chunk = Some(Chunk::<STRANDS>::EMPTY);
        if record.is_clean() {
            clean = starts / STARTS;
        }
    }
    let enter = |chunk: &mut Chunk<STRANDS>, i: usize| {
        if i.is_multiple_of(TILES) {
            chunk.fill::<F>(record, STARTS * i, span, (count - i).min(TILES));
        }
    };
    if let Some(chunk) = &mut chunk {
        for i in 0..clean {
            enter(chunk, i);
            let tile = |reverse| chunk.tile::<F>(i % TILES, reverse);
            visit(STARTS * i, u32::MAX, tile(false), tile(true));
        }
    }
    for i in clean..count {
        let (flags, forward, reverse) = if let Some(short) = &short {
            (short.flags, short.tile::<F>(false), short.tile::<F>(true))
        } else if let Some(chunk) = &mut chunk {
            enter(chunk, i);
            let tile = |reverse| chunk.tile::<F>(i % TILES, reverse);
            (chunk.flags(i % TILES), tile(false), tile(true))
        } else {
            return;
        };
        let live = runs(flags, span);
        if live != 0 {
            visit(STARTS * i, live, forward, reverse);
        }
    }
}

/// Starts whose next `span` flags are all set.
#[inline]
pub(crate) fn runs(mut flags: u64, span: usize) -> u32 {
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
pub(crate) fn low(n: usize) -> u64 {
    if n >= 64 { u64::MAX } else { (1 << n) - 1 }
}
