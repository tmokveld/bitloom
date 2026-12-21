use super::{Error, Strand, checked_k, choose};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format};
use crate::window::{LANES, Pair, STARTS, Span, low, runs, tiles};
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
        self.words::<false>(record.into(), |pos, code, _| visit(pos, code));
    }

    /// Visit `(start, forward, reverse_complement)` for the same windows.
    #[inline]
    pub fn scan_both<'a>(&self, record: impl Into<Record<'a>>, visit: impl FnMut(usize, u64, u64)) {
        self.words::<true>(record.into(), visit);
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
        self.words::<true>(record.into(), |pos, forward, reverse| {
            let (code, strand) = choose(forward, reverse);
            visit(pos, code, strand);
        });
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
        self.groups::<false>(record.into(), |start, live, codes, _| {
            visit(&Block { start, live, codes });
        });
    }

    /// Visit `(forward, reverse_complement)` blocks for the same starts.
    /// Both have the same live lanes.
    #[inline]
    pub fn blocks_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block, &Block),
    ) {
        self.groups::<true>(record.into(), |start, live, codes, reverse| {
            let forward = Block { start, live, codes };
            let codes = reverse;
            visit(&forward, &Block { start, live, codes });
        });
    }

    /// Visit blocks of canonical codes, see [`Self::scan_canonical`].
    #[inline]
    pub fn blocks_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(&Block),
    ) {
        self.groups::<true>(record.into(), |start, live, forward, reverse| {
            let codes = core::array::from_fn(|j| forward[j].min(reverse[j]));
            visit(&Block { start, live, codes });
        });
    }

    #[inline(always)]
    pub(super) fn words<const BOTH: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, u64, u64),
    ) {
        let k = self.k();
        let span = Span::new(k);
        let needed = low(STARTS - 1 + k);
        tiles(record, k, |pos, tile| {
            let forward = tile.forward::<F>();
            let reverse = tile.reverse::<F>();
            if tile.flags & needed == needed {
                for i in 0..STARTS / 2 {
                    let [f0, f1] = forward.pair(span, i).get();
                    let [r0, r1] = if BOTH {
                        reverse.pair(span, i).get()
                    } else {
                        [0; 2]
                    };
                    visit(pos + 2 * i, f0, r0);
                    visit(pos + 2 * i + 1, f1, r1);
                }
                return;
            }
            let mut live = runs(tile.flags, k);
            while live != 0 {
                let j = live.trailing_zeros() as usize;
                let r = if BOTH { reverse.window(span, j) } else { 0 };
                visit(pos + j, forward.window(span, j), r);
                live &= live - 1;
            }
        });
    }

    #[inline(always)]
    fn groups<const BOTH: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, u8, [u64; LANES], [u64; LANES]),
    ) {
        let k = self.k();
        let span = Span::new(k);
        let needed = low(STARTS - 1 + k);
        tiles(record, k, |pos, tile| {
            let forward = tile.forward::<F>();
            let reverse = tile.reverse::<F>();
            let clean = tile.flags & needed == needed;
            let live = if clean { u32::MAX } else { runs(tile.flags, k) };
            for g in 0..STARTS / LANES {
                let lanes =
                    |plane: &crate::window::Plane| gather(|i| plane.pair(span, LANES / 2 * g + i));
                let live = if clean {
                    u8::MAX
                } else {
                    (live >> (LANES * g)) as u8
                };
                if live != 0 {
                    let r = if BOTH { lanes(&reverse) } else { [0; LANES] };
                    visit(pos + LANES * g, live, lanes(&forward), r);
                }
            }
        });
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
