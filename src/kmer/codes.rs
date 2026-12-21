use super::{Error, Strand, checked_k, choose};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format};
use crate::window::{LANES, Pair, STARTS, Tile, tiles};
use core::marker::PhantomData;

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
    #[inline]
    pub fn scan<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, u64)) {
        let pad = self.pad();
        self.words::<1>(
            record.into(),
            #[inline(always)]
            |pos, f, _| visit(pos, f >> pad),
        );
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows.
    #[inline]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        let pad = self.pad();
        self.words::<2>(
            record.into(),
            #[inline(always)]
            |pos, f, r| visit(pos, f >> pad, r >> pad),
        );
    }

    /// Visit `(start, code, strand)` with the smaller of the two codes.
    /// The choice compares codes of format `F`. Only [`AcgtMsb`] makes it
    /// lexicographic. Every format is consistent across strands.
    #[inline]
    pub fn scan_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, u64, Strand),
    ) {
        let pad = self.pad();
        self.words::<2>(
            record.into(),
            #[inline(always)]
            |pos, f, r| {
                // Bits below the window can only decide between equal codes.
                let code = f.min(r) >> pad;
                visit(pos, code, choose(f >> pad, r >> pad).1);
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
    #[inline]
    pub fn blocks<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(&Block)) {
        let pad = self.pad();
        self.groups::<1>(
            record.into(),
            #[inline(always)]
            |start, live, f, _, first| {
                let codes = gather(|i| f.pair(first + i).shr(pad));
                visit(&Block { start, live, codes });
            },
        );
    }

    /// Visit `(forward, reverse_complement)` blocks for the same starts.
    /// Both have the same live lanes.
    #[inline]
    pub fn blocks_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block, &Block),
    ) {
        let pad = self.pad();
        self.groups::<2>(
            record.into(),
            #[inline(always)]
            |start, live, f, r, first| {
                let codes = gather(|i| f.pair(first + i).shr(pad));
                let forward = Block { start, live, codes };
                let codes = gather(|i| r.pair(first + i).shr(pad));
                visit(&forward, &Block { start, live, codes });
            },
        );
    }

    /// Visit blocks of canonical codes, see [`Self::scan_canonical`].
    #[inline]
    pub fn blocks_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block),
    ) {
        let pad = self.pad();
        self.groups::<2>(
            record.into(),
            #[inline(always)]
            |start, live, f, r, first| {
                let codes = gather(|i| f.pair(first + i).min(r.pair(first + i)).shr(pad));
                visit(&Block { start, live, codes });
            },
        );
    }

    /// Unused low bits of a window that ends at the top of its word.
    #[inline(always)]
    fn pad(&self) -> u32 {
        64 - 2 * u32::from(self.k)
    }

    // Each live start with its windows, not yet moved to the low bits.
    #[inline(always)]
    fn words<const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        tiles::<F, STRANDS>(
            record,
            self.k(),
            #[inline(always)]
            |pos, mut live, f, r| {
                if live == u32::MAX {
                    // Two short loops, so that each step of the inner one
                    // has its own plane even if the outer one is a loop.
                    for row in 0..STARTS / 4 {
                        for phase in 0..4 {
                            let start = pos + 4 * row + phase;
                            visit(start, f.word(row, phase), r.word(row, phase));
                        }
                    }
                    return;
                }
                while live != 0 {
                    let j = live.trailing_zeros() as usize;
                    let (row, phase) = (j / 4, j % 4);
                    visit(pos + j, f.word(row, phase), r.word(row, phase));
                    live &= live - 1;
                }
            },
        );
    }

    // Eight starts with a hit, as the first of four pairs in their tiles.
    #[inline(always)]
    fn groups<const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, u8, Tile<'_>, Tile<'_>, usize),
    ) {
        tiles::<F, STRANDS>(
            record,
            self.k(),
            #[inline(always)]
            |pos, live, f, r| {
                for g in 0..STARTS / LANES {
                    let live = (live >> (LANES * g)) as u8;
                    if live != 0 {
                        visit(pos + LANES * g, live, f, r, LANES / 2 * g);
                    }
                }
            },
        );
    }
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
