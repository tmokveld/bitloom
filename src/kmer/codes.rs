use super::{Error, Strand, checked_k, choose};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format};
use crate::window::{self, Aligned, BLOCK_PLANES, LANES, SHORT, STARTS, Tile, short, tiles};
use core::marker::PhantomData;

// The scans are always inlined. Otherwise they are too large for it, which
// leaves what a callback captures in memory and hides a constant k. Each
// callback has its own type and so its own copy in any case.
//
// All k up to 29 share a loop. Each longer k has its own, since it needs
// other copies of the bases, see [`crate::window`].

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
    #[inline]
    pub fn new(k: usize) -> Result<Self, Error> {
        Ok(Self::with_k(checked_k(k)?))
    }
}

impl<F: Format> CodeScanner<F> {
    #[inline]
    pub(super) fn with_k(k: u8) -> Self {
        Self {
            k,
            format: PhantomData,
        }
    }

    /// The same scans with codes in another format.
    #[inline]
    pub fn format<G: Format>(self) -> CodeScanner<G> {
        CodeScanner::with_k(self.k)
    }

    /// Number of bases in each window.
    #[inline]
    pub fn k(&self) -> usize {
        self.k.into()
    }

    /// Call `run` with the same scanner, but k as a constant.
    ///
    /// Scans of blocks and of short records take fewer instructions if the
    /// compiler knows k, which it does if the scanner is made from a constant
    /// where it is used. For a k that is only known at run time, this selects
    /// among one copy of `run` for each of the 32 values. That matters for
    /// callbacks that do very little with a code, and takes several times
    /// longer to compile. Scans of single codes gain nothing on longer
    /// records, since they have a loop for each k as they are. `run` needs
    /// the attribute, without which it may not be specialized. Builds with
    /// debug assertions make no copies.
    ///
    /// ```
    /// use bitloom::kmer::CodeScanner;
    /// let k = std::env::args().count() + 1;
    /// let mut sum = 0u64;
    /// CodeScanner::new(k)?.specialize(
    ///     #[inline(always)]
    ///     |scanner| scanner.scan(b"ACGT", |_, code| sum += code),
    /// );
    /// assert_eq!(sum, 0b00_01 + 0b01_10 + 0b10_11);
    /// # Ok::<(), bitloom::kmer::Error>(())
    /// ```
    #[inline(always)]
    pub fn specialize<R>(self, run: impl FnOnce(Self) -> R) -> R {
        // Without optimization, copies cost time to compile and gain nothing.
        #[cfg(debug_assertions)]
        return run(self);
        #[cfg(not(debug_assertions))]
        self.select(run)
    }

    /// The caller may be compiled without optimization even if this crate is
    /// not, as a doc test is with `--release`. One frame with the buffers of all
    /// copies would then be larger than the stack of a thread. So each copy is a
    /// function of its own, called through a pointer. A direct call is not
    /// enough: optimizing this crate can inline it before the caller is compiled.
    /// An optimized caller inlines the copies all the same.
    #[cfg(not(debug_assertions))]
    #[inline(always)]
    fn select<R>(self, run: impl FnOnce(Self) -> R) -> R {
        macro_rules! select {
            ($($k:literal)*) => {
                match self.k {
                    $($k => {
                        let copy: fn(_) -> R = Self::copy::<$k, R>;
                        copy(run)
                    })*
                    _ => unreachable!("k was checked"),
                }
            };
        }
        select!(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32)
    }

    #[cfg(not(debug_assertions))]
    #[inline]
    fn copy<const K: u8, R>(run: impl FnOnce(Self) -> R) -> R {
        run(Self::with_k(K))
    }

    /// Visit `(start, code)` for every window without a break, in
    /// increasing order.
    #[inline(always)]
    pub fn scan<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, u64)) {
        words::<F, 1>(
            record.into(),
            self.k(),
            true,
            #[inline(always)]
            |start, [code], _| visit(start, code),
        );
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows.
    #[inline(always)]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        words::<F, 2>(
            record.into(),
            self.k(),
            true,
            #[inline(always)]
            |start, [f, r], _| visit(start, f, r),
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
        words::<F, 2>(
            record.into(),
            self.k(),
            false,
            #[inline(always)]
            |start, [forward, reverse], tie| {
                let (code, strand) = choose(forward, reverse, tie);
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
        groups::<F, 1>(
            record.into(),
            self.k(),
            true,
            #[inline(always)]
            |[block]| visit(&block),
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
        groups::<F, 2>(
            record.into(),
            self.k(),
            true,
            #[inline(always)]
            |[f, r]| visit(&f, &r),
        );
    }

    /// Visit blocks of canonical codes, see [`Self::scan_canonical`].
    #[inline(always)]
    pub fn blocks_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block),
    ) {
        groups::<F, 2>(
            record.into(),
            self.k(),
            false,
            #[inline(always)]
            |[forward, reverse]| {
                let codes = window::least(&forward.codes, &reverse.codes);
                visit(&Block { codes, ..forward });
            },
        );
    }
}

/// Visit every start with a hit, its codes on each strand and whether those of
/// two strands can be equal. `split` is for callbacks that may add codes as they
/// are.
#[inline(always)]
fn words<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    split: bool,
    mut visit: impl FnMut(usize, [u64; STRANDS], bool),
) {
    // The scalar loop over a buffer is faster, if it can run for a while.
    if (!window::SCALAR || is_short(record, k))
        && let Some(bytes) = window::payload::<F, STRANDS>(record)
    {
        let starts = (record.len() + 1).saturating_sub(k);
        return window::unbuffered::<F, STRANDS>(bytes, starts, k, split, visit);
    }
    let done = if is_short(record, k) {
        0
    } else {
        window::buffered::<F, STRANDS>(record, k, split, &mut visit)
    };
    short_words::<F, STRANDS>(record, k, done, visit);
}

/// Whether a record is best read without a buffer.
#[inline(always)]
fn is_short(record: Record<'_>, k: usize) -> bool {
    record.len() < SHORT + k
}

/// The same as [`words`] from tile `from` on, for a few tiles and any k.
#[inline(always)]
fn short_words<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    from: usize,
    visit: impl FnMut(usize, [u64; STRANDS], bool),
) {
    match k {
        ..30 => short_rows::<F, 1, STRANDS>(record, k, from, visit),
        30 => short_rows::<F, 2, STRANDS>(record, 30, from, visit),
        31 => short_rows::<F, 2, STRANDS>(record, 31, from, visit),
        _ => short_rows::<F, 4, STRANDS>(record, 32, from, visit),
    }
}

#[inline(always)]
fn short_rows<F: Format, const COPIES: usize, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    from: usize,
    mut visit: impl FnMut(usize, [u64; STRANDS], bool),
) {
    short::<F, COPIES, STRANDS>(
        record,
        k,
        from,
        #[inline(always)]
        |pos, live, tile| {
            if (COPIES == 1 || STRANDS == 1) && live == u32::MAX {
                // Constant hits, so that nothing separates the rows.
                short_row::<F, COPIES, STRANDS, 0>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 1>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 2>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 3>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 4>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 5>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 6>(pos, u32::MAX, &tile, &mut visit);
                short_row::<F, COPIES, STRANDS, 7>(pos, u32::MAX, &tile, &mut visit);
                return;
            }
            short_row::<F, COPIES, STRANDS, 0>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 1>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 2>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 3>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 4>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 5>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 6>(pos, live, &tile, &mut visit);
            short_row::<F, COPIES, STRANDS, 7>(pos, live, &tile, &mut visit);
        },
    );
}

/// Visit the starts of a row with a hit.
#[inline(always)]
fn short_row<F: Format, const COPIES: usize, const STRANDS: usize, const ROW: usize>(
    pos: usize,
    live: u32,
    tile: &Aligned<COPIES, STRANDS>,
    visit: &mut impl FnMut(usize, [u64; STRANDS], bool),
) {
    let (start, hits) = (pos + 4 * ROW, live >> (4 * ROW) & 15);
    if hits == 0 {
        return;
    }
    let codes = tile.row::<F>(ROW);
    if hits == 15 {
        visit(start, codes[0], true);
        visit(start + 1, codes[1], true);
        visit(start + 2, codes[2], true);
        visit(start + 3, codes[3], true);
        return;
    }
    for (phase, codes) in codes.into_iter().enumerate() {
        if hits >> phase & 1 != 0 {
            visit(start + phase, codes, true);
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
        ..30 => short_blocks::<F, 1, STRANDS>(record, k, visit),
        30 => short_blocks::<F, 2, STRANDS>(record, 30, visit),
        31 => short_blocks::<F, 2, STRANDS>(record, 31, visit),
        _ => short_blocks::<F, 4, STRANDS>(record, 32, visit),
    }
}

#[inline(always)]
fn short_blocks<F: Format, const COPIES: usize, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    mut visit: impl FnMut([Block; STRANDS]),
) {
    short::<F, COPIES, STRANDS>(
        record,
        k,
        0,
        #[inline(always)]
        |pos, live, tile| {
            if WRITTEN_OUT && COPIES == 1 {
                short_block::<F, COPIES, STRANDS, 0>(pos, live, &tile, &mut visit);
                short_block::<F, COPIES, STRANDS, 1>(pos, live, &tile, &mut visit);
                short_block::<F, COPIES, STRANDS, 2>(pos, live, &tile, &mut visit);
                short_block::<F, COPIES, STRANDS, 3>(pos, live, &tile, &mut visit);
                return;
            }
            // Not shared with `short_block`. As a function its body made LLVM
            // unroll this loop for more callbacks, which is slower for k = 31.
            for g in 0..STARTS / LANES {
                let (start, live) = (pos + LANES * g, (live >> (LANES * g)) as u8);
                if live == 0 {
                    continue;
                }
                let codes = [0; LANES];
                let mut blocks = [Block { start, live, codes }; STRANDS];
                let rows = [tile.row::<F>(2 * g), tile.row::<F>(2 * g + 1)];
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

/// Whether blocks of short records with k up to 29 write out the groups of a
/// tile instead of leaving it to LLVM to unroll the loop over them, which it
/// does for some callbacks only. The windows then stay in registers. That takes
/// less time or the same on ARM and on x86-64 without further features, but
/// with AVX2 or AVX-512 some callbacks take longer. Not timed elsewhere.
const WRITTEN_OUT: bool = cfg!(any(
    target_arch = "aarch64",
    all(target_arch = "x86_64", not(target_feature = "ssse3"))
));

/// Visit group `G` of eight starts in a tile, if it has a hit.
#[inline(always)]
fn short_block<F: Format, const COPIES: usize, const STRANDS: usize, const G: usize>(
    pos: usize,
    live: u32,
    tile: &Aligned<COPIES, STRANDS>,
    visit: &mut impl FnMut([Block; STRANDS]),
) {
    let (start, live) = (pos + LANES * G, (live >> (LANES * G)) as u8);
    if live == 0 {
        return;
    }
    let codes = [0; LANES];
    let mut blocks = [Block { start, live, codes }; STRANDS];
    let rows = [tile.row::<F>(2 * G), tile.row::<F>(2 * G + 1)];
    for (j, codes) in rows.as_flattened().iter().enumerate() {
        for (block, code) in blocks.iter_mut().zip(codes) {
            block.codes[j] = *code;
        }
    }
    visit(blocks);
}

/// Visit every eight starts with a hit as a block for each strand.
#[inline(always)]
fn groups<F: Format, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    split: bool,
    visit: impl FnMut([Block; STRANDS]),
) {
    if is_short(record, k) {
        return short_groups::<F, STRANDS>(record, k, visit);
    }
    match k {
        ..30 => blocks::<F, 1, STRANDS>(record, k, split, visit),
        30 => blocks::<F, BLOCK_PLANES, STRANDS>(record, 30, split, visit),
        31 => blocks::<F, BLOCK_PLANES, STRANDS>(record, 31, split, visit),
        _ => blocks::<F, 4, STRANDS>(record, 32, split, visit),
    }
}

#[inline(always)]
fn blocks<F: Format, const PLANES: usize, const STRANDS: usize>(
    record: Record<'_>,
    k: usize,
    split: bool,
    mut visit: impl FnMut([Block; STRANDS]),
) {
    tiles::<F, PLANES, STRANDS>(
        record,
        k,
        split,
        #[inline(always)]
        |pos, live, tile| {
            // A constant for whole tiles, so that a callback can write or
            // add them without a look at each block.
            if live == u32::MAX {
                for g in 0..STARTS / LANES {
                    visit(group::<F, PLANES, STRANDS>(pos, u8::MAX, &tile, g));
                }
                return;
            }
            for g in 0..STARTS / LANES {
                let live = (live >> (LANES * g)) as u8;
                if live != 0 {
                    visit(group::<F, PLANES, STRANDS>(pos, live, &tile, g));
                }
            }
        },
    );
}

/// The blocks for group `g` of eight starts in a tile.
#[inline(always)]
fn group<F: Format, const PLANES: usize, const STRANDS: usize>(
    pos: usize,
    live: u8,
    tile: &Tile<'_, PLANES, STRANDS>,
    g: usize,
) -> [Block; STRANDS] {
    let start = pos + LANES * g;
    let codes = [0; LANES];
    let mut blocks = [Block { start, live, codes }; STRANDS];
    for (block, codes) in blocks.iter_mut().zip(tile.block::<F>(g)) {
        block.codes = codes;
    }
    blocks
}
