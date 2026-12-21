//! Windows of up to 32 bases at consecutive starts, for contiguous and
//! spaced words alike.
//!
//! A [`Chunk`] covers 512 starts. It holds four copies of the bases of each
//! strand, shifted by zero to three places, so that the window at **any**
//! start is one unaligned 64-bit load. Orientation, format and window
//! length are settled while the chunk is filled, once per 32 bases. No
//! window needs a reverse complement or a conversion of its own.

use crate::dna::Record;
use crate::format::{Format, lsb, recode, reverse_pairs};

mod lanes;
mod source;
pub(crate) use lanes::Pair;
pub(crate) use source::Bases;

/// Starts per tile. A window of 32 bases at the last one needs 63.
pub(crate) const STARTS: usize = 32;

/// Codes that one callback of the block scans can receive.
pub(crate) const LANES: usize = 8;

/// Tiles per chunk.
pub(crate) const TILES: usize = 16;

/// Words of 32 bases per chunk. Windows of the last start reach into the
/// first additional word, the second rounds up to whole vectors.
const WORDS: usize = TILES + 2;

/// One strand of a chunk. Read as a little-endian number, plane r is moved
/// so that a window at start 4b + r begins or ends on a byte boundary.
#[derive(Clone, Copy, Debug)]
struct Phases([[u8; 8 * WORDS]; 4]);

impl Phases {
    const ZERO: Self = Self([[0; 8 * WORDS]; 4]);

    // Bits `first..` of the number in `words`, low word first.
    #[inline(always)]
    fn shift(&mut self, phase: usize, words: &[u64; WORDS + 4], first: usize) {
        let (skip, bits) = (first / 64, first as u32 % 64);
        let words: &[u64; WORDS + 1] = words[skip..].first_chunk().unwrap();
        let out = self.0[phase].as_chunks_mut::<8>().0;
        for (i, out) in out.iter_mut().enumerate() {
            // Two shifts, because the second distance can be 64.
            let word = (words[i] >> bits) | ((words[i + 1] << 1) << (63 - bits));
            *out = word.to_le_bytes();
        }
    }

    /// First base in the high bits. Later starts are at lower addresses.
    #[inline(always)]
    fn high(&mut self, digits: &[u64; WORDS]) {
        let mut words = [0; WORDS + 4];
        for (out, word) in words[2..].iter_mut().zip(digits.iter().rev()) {
            *out = *word;
        }
        for phase in 0..4 {
            self.shift(phase, &words, 128 - 2 * phase);
        }
    }

    /// First base in the low bits, `digits` having its pairs reversed. The
    /// last base of a window of `span` bases ends its 64-bit load.
    #[inline(always)]
    fn low(&mut self, digits: &[u64; WORDS], span: usize) {
        let mut words = [0; WORDS + 4];
        words[1..=WORDS].copy_from_slice(digits);
        for phase in 0..4 {
            self.shift(phase, &words, 2 * (phase + span));
        }
    }
}

/// The planes and flags of 512 starts.
#[derive(Clone, Debug)]
pub(crate) struct Chunk {
    forward: Phases,
    reverse: Phases,
    bases: Bases,
}

impl Chunk {
    pub(crate) const EMPTY: Self = Self {
        forward: Phases::ZERO,
        reverse: Phases::ZERO,
        bases: Bases::EMPTY,
    };

    /// Read the bases from `pos` on, which may lie past the end. Windows
    /// have `span` bases. The reverse strand is filled only if asked for.
    #[inline(never)]
    pub(crate) fn fill<F: Format, const BOTH: bool>(
        &mut self,
        record: Record<'_>,
        pos: usize,
        span: usize,
    ) {
        self.bases.load(record, pos);
        let digits = &self.bases.digits;
        // Complement while the digits are native, where it is a NOT.
        let ahead = digits.map(|x| recode::<F>(x));
        if lsb::<F>() {
            self.forward.low(&ahead.map(reverse_pairs), span);
        } else {
            self.forward.high(&ahead);
        }
        if BOTH {
            let back = digits.map(|x| recode::<F>(!x));
            if lsb::<F>() {
                self.reverse.high(&back);
            } else {
                self.reverse.low(&back.map(reverse_pairs), span);
            }
        }
    }

    /// Windows of the forward strand at the 32 starts of tile `t`.
    #[inline(always)]
    pub(crate) fn forward<F: Format>(&self, t: usize) -> Tile<'_> {
        Tile::new(&self.forward, !lsb::<F>(), t)
    }

    /// Windows of the reverse complement. The one at start j covers the
    /// same input bases as the forward window at start j.
    #[inline(always)]
    pub(crate) fn reverse<F: Format>(&self, t: usize) -> Tile<'_> {
        Tile::new(&self.reverse, lsb::<F>(), t)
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
    high: bool,
}

impl<'a> Tile<'a> {
    #[inline(always)]
    fn new(phases: &'a Phases, high: bool, t: usize) -> Self {
        let at = 8 * if high { TILES - t } else { t };
        let planes = [0, 1, 2, 3].map(|r| phases.0[r][at..].first_chunk().unwrap());
        Self { planes, high }
    }

    /// The window at start `j < 32`.
    #[inline(always)]
    pub(crate) fn word(&self, j: usize) -> u64 {
        let byte = if self.high { 8 - j / 4 } else { j / 4 };
        u64::from_le_bytes(*self.planes[j % 4][byte..].first_chunk().unwrap())
    }

    /// The windows at starts `2i` and `2i + 1`, for `i < 16`.
    #[inline(always)]
    pub(crate) fn pair(&self, i: usize) -> Pair {
        #[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
        {
            // One table lookup reads both from registers.
            let byte = if self.high { 8 - i / 2 } else { i / 2 };
            let planes = [self.planes[i % 2 * 2], self.planes[i % 2 * 2 + 1]];
            Pair::columns(planes, byte)
        }
        #[cfg(not(all(feature = "simd", target_arch = "aarch64", target_feature = "neon")))]
        Pair::new([self.word(2 * i), self.word(2 * i + 1)])
    }
}

/// Visit the 32 starts of each tile with a hit, the live ones as a mask.
/// Windows have `span <= 32` bases.
///
/// A record without breaks has its own loop, in which the compiler can see
/// that every visit but the last covers all 32 starts.
#[inline(always)]
pub(crate) fn tiles<F: Format, const BOTH: bool>(
    record: Record<'_>,
    span: usize,
    mut visit: impl FnMut(usize, u32, Tile<'_>, Tile<'_>),
) {
    let starts = (record.len() + 1).saturating_sub(span);
    let mut chunk = Chunk::EMPTY;
    let clean = if record.is_clean() {
        starts / STARTS
    } else {
        0
    };
    for i in 0..clean {
        let t = i % TILES;
        if t == 0 {
            chunk.fill::<F, BOTH>(record, STARTS * i, span);
        }
        visit(
            STARTS * i,
            u32::MAX,
            chunk.forward::<F>(t),
            chunk.reverse::<F>(t),
        );
    }
    let needed = low(STARTS - 1 + span);
    for i in clean..starts.div_ceil(STARTS) {
        let t = i % TILES;
        if t == 0 {
            chunk.fill::<F, BOTH>(record, STARTS * i, span);
        }
        let flags = chunk.flags(t);
        if flags & needed == needed {
            visit(
                STARTS * i,
                u32::MAX,
                chunk.forward::<F>(t),
                chunk.reverse::<F>(t),
            );
            continue;
        }
        let live = runs(flags, span);
        if live != 0 {
            visit(
                STARTS * i,
                live,
                chunk.forward::<F>(t),
                chunk.reverse::<F>(t),
            );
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
