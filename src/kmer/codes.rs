use super::{Error, Strand, checked_k, choose};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format};
use crate::window::{Aligned, BLOCK_PLANES, LANES, Pair, SHORT, STARTS, Tile, mask, short, tiles};
use core::marker::PhantomData;

/// Call a function with k as a constant, together with the number of copies
/// of the bases that its windows need, see [`crate::window`]. For 30 and 31
/// bases that is `$wide`. Most targets then take a code from its load in a
/// single instruction.
macro_rules! with_k {
    ($k:expr, $wide:ident, $scan:ident::<$format:ident, $strands:tt> $args:tt) => {
        with_k!(@ $k, $scan, $format, $strands, $args,
            (1, 1) (2, 1) (3, 1) (4, 1) (5, 1) (6, 1) (7, 1) (8, 1) (9, 1) (10, 1) (11, 1)
            (12, 1) (13, 1) (14, 1) (15, 1) (16, 1) (17, 1) (18, 1) (19, 1) (20, 1) (21, 1)
            (22, 1) (23, 1) (24, 1) (25, 1) (26, 1) (27, 1) (28, 1) (29, 1) (30, $wide)
            (31, $wide) (32, 4))
    };
    (@ $k:expr, $scan:ident, $format:ident, $strands:tt, $args:tt,
        $(($n:literal, $planes:tt))*) => {
        match $k {
            $($n => $scan::<$format, $n, $planes, $strands> $args,)*
            _ => unreachable!("k was checked"),
        }
    };
}

/// Copies of the bases for single windows of 30 or 31 bases.
const PLANES: usize = 2;

// The scans are always inlined. They have a loop for every k and would
// otherwise be too large for that, which leaves what a callback captures in
// memory. Each callback has its own type and so its own copy in any case.
//
// Debug builds call the functions per k instead. Without optimization, the
// frame of the caller would hold the buffers of all of them at once.

/// Whole-record k-mer scans that emit bare codes in any [`Format`], one at
/// a time or eight starts at once.
///
/// Use this instead of [`DnaKmerScanner`](super::DnaKmerScanner) to feed a
/// table or sketch that stores `u64` keys, to match the codes of another
/// tool, or to process several words together. Windows, order and
/// positions are the same. The scanner holds only k and can be shared.
///
/// ```
/// use bitloom::format::AcgtLsb;
/// use bitloom::kmer::CodeScanner;
/// let mut codes = Vec::new();
/// CodeScanner::new(3)?
///     .format::<AcgtLsb>()
///     .scan(b"AACNGTT", |pos, code| codes.push((pos, code)));
/// assert_eq!(codes, [(0, 0b01_00_00), (4, 0b11_11_10)]);
/// # Ok::<(), bitloom::kmer::Error>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct CodeScanner<F: Format = AcgtMsb> {
    k: u8,
    format: PhantomData<F>,
}

impl CodeScanner {
    /// Prepare scans with the native [`AcgtMsb`] codes.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32`.
    pub fn new(k: usize) -> Result<Self, Error> {
        Ok(Self::with_k(checked_k(k)?))
    }
}

impl<F: Format> CodeScanner<F> {
    pub(super) fn with_k(k: u8) -> Self {
        Self {
            k,
            format: PhantomData,
        }
    }

    /// The same scans with codes in another format.
    pub fn format<G: Format>(self) -> CodeScanner<G> {
        CodeScanner::with_k(self.k)
    }

    /// Number of bases in each window.
    pub fn k(&self) -> usize {
        self.k.into()
    }

    /// Visit `(start, code)` for every window without a break, in
    /// increasing order.
    #[inline(always)]
    pub fn scan<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, u64)) {
        let record = record.into();
        if is_short(record, self.k()) {
            return short_words::<F, 1>(
                record,
                self.k(),
                #[inline(always)]
                |start, [code]| visit(start, code),
            );
        }
        with_k!(
            self.k,
            PLANES,
            words::<F, 1>(
                record,
                #[inline(always)]
                |start, [code]| visit(start, code)
            )
        );
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows.
    #[inline(always)]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        let record = record.into();
        if is_short(record, self.k()) {
            return short_words::<F, 2>(
                record,
                self.k(),
                #[inline(always)]
                |start, [f, r]| visit(start, f, r),
            );
        }
        with_k!(
            self.k,
            PLANES,
            words::<F, 2>(
                record,
                #[inline(always)]
                |start, [f, r]| visit(start, f, r)
            )
        );
    }

    /// Visit `(start, code, strand)` with the smaller of the two codes.
    /// The choice compares codes of format `F`. Only [`AcgtMsb`] makes it
    /// lexicographic. Every format is consistent across strands.
    #[inline(always)]
    pub fn scan_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, u64, Strand),
    ) {
        self.scan_both(
            record,
            #[inline(always)]
            |start, forward, reverse| {
                let (code, strand) = choose(forward, reverse);
                visit(start, code, strand);
            },
        );
    }

    /// Visit the codes of eight starts at a time, in increasing order.
    /// Blocks without a hit are skipped.
    ///
    /// ```
    /// use bitloom::kmer::CodeScanner;
    /// let mut hits = Vec::new();
    /// CodeScanner::new(2)?.blocks(b"ACNGTTTTTTT", |block| hits.extend(block.hits()));
    /// assert_eq!(hits.len(), 8);
    /// assert_eq!(hits[..2], [(0, 0b00_01), (3, 0b10_11)]);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline(always)]
    pub fn blocks<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(&Block)) {
        let record = record.into();
        if is_short(record, self.k()) {
            return short_groups::<F, 1>(
                record,
                self.k(),
                #[inline(always)]
                |[a]| visit(&a),
            );
        }
        with_k!(
            self.k,
            BLOCK_PLANES,
            groups::<F, 1>(
                record,
                #[inline(always)]
                |[block]| visit(&block)
            )
        );
    }

    /// Visit `(forward, reverse_complement)` blocks for the same starts.
    /// Both have the same live lanes.
    #[inline(always)]
    pub fn blocks_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block, &Block),
    ) {
        let record = record.into();
        if is_short(record, self.k()) {
            return short_groups::<F, 2>(
                record,
                self.k(),
                #[inline(always)]
                |[a, b]| visit(&a, &b),
            );
        }
        with_k!(
            self.k,
            BLOCK_PLANES,
            groups::<F, 2>(
                record,
                #[inline(always)]
                |[f, r]| visit(&f, &r)
            )
        );
    }

    /// Visit blocks of canonical codes, see [`Self::scan_canonical`].
    #[inline(always)]
    pub fn blocks_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block),
    ) {
        self.blocks_both(
            record,
            #[inline(always)]
            |forward, reverse| {
                let codes = gather(|i| {
                    Pair::read(&forward.codes, 2 * i).min(Pair::read(&reverse.codes, 2 * i))
                });
                visit(&Block { codes, ..*forward });
            },
        );
    }
}

/// Visit every start with a hit and its codes on each strand.
#[cfg_attr(not(debug_assertions), inline(always))]
fn words<F: Format, const K: usize, const PLANES: usize, const STRANDS: usize>(
    record: Record<'_>,
    mut visit: impl FnMut(usize, [u64; STRANDS]),
) {
    let mask = mask(K);
    tiles::<F, PLANES, STRANDS>(
        record,
        K,
        #[inline(always)]
        |pos, live, tile| {
            if live == u32::MAX {
                let mut next = [0; STRANDS];
                // One by one, since compilers do not reliably unroll a loop
                // of this size. Each row then has constant offsets.
                row::<F, K, PLANES, STRANDS, 0>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 1>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 2>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 3>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 4>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 5>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 6>(pos, &tile, mask, &mut next, &mut visit);
                row::<F, K, PLANES, STRANDS, 7>(pos, &tile, mask, &mut next, &mut visit);
                return;
            }
            for r in 0..STARTS / 4 {
                let mut hits = live >> (4 * r) & 15;
                let start = pos + 4 * r;
                if hits == 15 {
                    visit(start, tile.code::<F>(K, mask, r, 0));
                    visit(start + 1, tile.code::<F>(K, mask, r, 1));
                    visit(start + 2, tile.code::<F>(K, mask, r, 2));
                    visit(start + 3, tile.code::<F>(K, mask, r, 3));
                    continue;
                }
                while hits != 0 {
                    let phase = hits.trailing_zeros() as usize;
                    visit(start + phase, tile.code::<F>(K, mask, r, phase));
                    hits &= hits - 1;
                }
            }
        },
    );
}

/// Whether a record is best read without a buffer.
#[inline(always)]
fn is_short(record: Record<'_>, k: usize) -> bool {
    record.len() < SHORT + k
}

/// The same as [`words`] for a short record and any k.
#[inline(always)]
fn short_words<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    visit: impl FnMut(usize, [u64; STRANDS]),
) {
    match k {
        ..30 => short_rows::<F, STRANDS, 1>(record, k, visit),
        30..32 => short_rows::<F, STRANDS, 2>(record, k, visit),
        _ => short_rows::<F, STRANDS, 4>(record, k, visit),
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn short_rows<F: Format, const STRANDS: usize, const WORDS: usize>(
    record: Record<'_>,
    k: usize,
    mut visit: impl FnMut(usize, [u64; STRANDS]),
) {
    short::<F, STRANDS>(
        record,
        k,
        #[inline(always)]
        |pos, live, tile| {
            short_row::<F, STRANDS, WORDS, 0>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 1>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 2>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 3>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 4>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 5>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 6>(pos, live, &tile, &mut visit);
            short_row::<F, STRANDS, WORDS, 7>(pos, live, &tile, &mut visit);
        },
    );
}

/// Visit the starts of a row with a hit.
#[inline(always)]
fn short_row<F: Format, const STRANDS: usize, const WORDS: usize, const ROW: usize>(
    pos: usize,
    live: u32,
    tile: &Aligned<STRANDS>,
    visit: &mut impl FnMut(usize, [u64; STRANDS]),
) {
    let (start, hits) = (pos + 4 * ROW, live >> (4 * ROW) & 15);
    if hits == 0 {
        return;
    }
    let codes = tile.row::<F, WORDS>(ROW);
    if hits == 15 {
        visit(start, codes[0]);
        visit(start + 1, codes[1]);
        visit(start + 2, codes[2]);
        visit(start + 3, codes[3]);
        return;
    }
    for (phase, codes) in codes.into_iter().enumerate() {
        if hits >> phase & 1 != 0 {
            visit(start + phase, codes);
        }
    }
}

/// The same as [`groups`] for a short record and any k.
#[inline(always)]
fn short_groups<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    visit: impl FnMut([Block; STRANDS]),
) {
    match k {
        ..30 => short_blocks::<F, STRANDS, 1>(record, k, visit),
        30..32 => short_blocks::<F, STRANDS, 2>(record, k, visit),
        _ => short_blocks::<F, STRANDS, 4>(record, k, visit),
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn short_blocks<F: Format, const STRANDS: usize, const WORDS: usize>(
    record: Record<'_>,
    k: usize,
    mut visit: impl FnMut([Block; STRANDS]),
) {
    short::<F, STRANDS>(
        record,
        k,
        #[inline(always)]
        |pos, live, tile| {
            for g in 0..STARTS / LANES {
                let (start, live) = (pos + LANES * g, (live >> (LANES * g)) as u8);
                if live == 0 {
                    continue;
                }
                let codes = [0; LANES];
                let mut blocks = [Block { start, live, codes }; STRANDS];
                let rows = [tile.row::<F, WORDS>(2 * g), tile.row::<F, WORDS>(2 * g + 1)];
                for (j, codes) in rows.as_flattened().iter().enumerate() {
                    for (block, code) in blocks.iter_mut().zip(codes) {
                        block.codes[j] = *code;
                    }
                }
                visit(blocks);
            }
        },
    );
}

/// Visit the four starts of a row, all with a hit.
#[cfg_attr(not(debug_assertions), inline(always))]
fn row<F: Format, const K: usize, const PLANES: usize, const STRANDS: usize, const ROW: usize>(
    pos: usize,
    tile: &Tile<'_, PLANES, STRANDS>,
    mask: u64,
    next: &mut [u64; STRANDS],
    visit: &mut impl FnMut(usize, [u64; STRANDS]),
) {
    // All codes before the first call. It may store them, for all the
    // compiler knows into the bases.
    let codes = tile.row::<F>(K, mask, ROW, next);
    let start = pos + 4 * ROW;
    visit(start, codes[0]);
    visit(start + 1, codes[1]);
    visit(start + 2, codes[2]);
    visit(start + 3, codes[3]);
}

/// Visit every eight starts with a hit as a block for each strand.
#[cfg_attr(not(debug_assertions), inline(always))]
fn groups<F: Format, const K: usize, const PLANES: usize, const STRANDS: usize>(
    record: Record<'_>,
    mut visit: impl FnMut([Block; STRANDS]),
) {
    let mask = mask(K);
    tiles::<F, PLANES, STRANDS>(
        record,
        K,
        #[inline(always)]
        |pos, live, tile| {
            // A constant for whole tiles, so that a callback can write or
            // add them without a look at each block.
            if live == u32::MAX {
                for g in 0..STARTS / LANES {
                    visit(group::<F, K, PLANES, STRANDS>(pos, u8::MAX, &tile, mask, g));
                }
                return;
            }
            for g in 0..STARTS / LANES {
                let live = (live >> (LANES * g)) as u8;
                if live != 0 {
                    visit(group::<F, K, PLANES, STRANDS>(pos, live, &tile, mask, g));
                }
            }
        },
    );
}

/// The blocks for group `g` of eight starts in a tile.
#[inline(always)]
fn group<F: Format, const K: usize, const PLANES: usize, const STRANDS: usize>(
    pos: usize,
    live: u8,
    tile: &Tile<'_, PLANES, STRANDS>,
    mask: u64,
    g: usize,
) -> [Block; STRANDS] {
    let start = pos + LANES * g;
    let codes = [0; LANES];
    let mut blocks = [Block { start, live, codes }; STRANDS];
    for (block, codes) in blocks.iter_mut().zip(tile.block::<F>(K, mask, g)) {
        block.codes = codes;
    }
    blocks
}

/// Four pairs as one array.
#[inline(always)]
pub(crate) fn gather(pair: impl Fn(usize) -> Pair) -> [u64; LANES] {
    let mut codes = [0; LANES];
    for (i, out) in codes.as_chunks_mut::<2>().0.iter_mut().enumerate() {
        *out = pair(i).get();
    }
    codes
}
