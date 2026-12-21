use super::network::{Network, STAGES};
use super::{Error, Mask, StrandPolicy};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format, lsb};
use crate::kmer::{Strand, choose, gather};
use crate::window::{Chunk, LANES, STARTS, TILES, low};
use core::marker::PhantomData;

/// Kept bases within one word of the window. The two strands start at
/// different input positions and see the word at different places.
#[derive(Clone, Debug)]
struct Piece {
    /// Places left of the bases that this piece contributes, in bits.
    place: u32,
    forward: Side,
    reverse: Side,
}

/// One strand of a piece.
#[derive(Clone, Copy, Debug)]
struct Side {
    /// Index into the distinct load offsets of the scanner.
    load: usize,
    /// Kept input positions, relative to the load.
    kept: u32,
    network: Network,
}

#[derive(Clone, Debug)]
struct Kernel {
    span: usize,
    pieces: Box<[Piece]>,
}

/// Whole-record scans for a set of [`Mask`]s.
///
/// Hits are ordered by start, then by the index of the mask in the set.
/// Masks can differ in span and weight and may repeat. Codes are bare
/// `u64` words of [`Mask::weight`] bases in the format `F`. The `blocks`
/// methods hand over eight starts of one mask at a time.
///
/// A set of up to 16 masks of span 32 or less needs no allocation while
/// scanning. The scanner can be shared between threads.
#[derive(Clone, Debug)]
pub struct SpacedScanner<F: Format = AcgtMsb> {
    masks: Box<[Mask]>,
    kernels: Box<[Kernel]>,
    loads: Box<[usize]>,
    depth: usize,
    shortest: usize,
    longest: usize,
    format: PhantomData<F>,
}

impl SpacedScanner {
    /// Parse and prepare masks, with native [`AcgtMsb`] codes.
    ///
    /// # Errors
    /// Returns [`Error::NoMasks`] for an empty set, or the first error of
    /// [`Mask::new`].
    pub fn new<P: AsRef<[u8]>>(patterns: impl IntoIterator<Item = P>) -> Result<Self, Error> {
        Self::from_masks(
            patterns
                .into_iter()
                .map(Mask::new)
                .collect::<Result<_, _>>()?,
        )
    }

    /// Prepare parsed masks.
    ///
    /// # Errors
    /// Returns [`Error::NoMasks`] for an empty set.
    pub fn from_masks(masks: Vec<Mask>) -> Result<Self, Error> {
        if masks.is_empty() {
            return Err(Error::NoMasks);
        }
        Ok(Self::build(masks.into()))
    }
}

// Starts whose kept positions all have a set flag.
#[inline(always)]
fn eligible(flags: u64, mut kept: u32) -> u32 {
    let needed = low(STARTS + 31 - kept.leading_zeros() as usize);
    if flags & needed == needed {
        return u32::MAX;
    }
    let mut live = u32::MAX;
    while kept != 0 {
        live &= (flags >> kept.trailing_zeros()) as u32;
        kept &= kept - 1;
    }
    live
}

impl Kernel {
    #[inline(always)]
    fn live(&self, chunks: &[Chunk], t: usize, reverse: bool) -> u32 {
        self.pieces.iter().fold(u32::MAX, |live, piece| {
            let side = piece.side(reverse);
            live & eligible(chunks[side.load].flags(t), side.kept)
        })
    }

    /// The codes at eight starts, from pair `first` of tile `t`. A kernel
    /// that is `NEAR` has a single piece at load zero.
    #[inline(always)]
    fn codes<F: Format, const NEAR: bool, const DEPTH: usize>(
        &self,
        chunks: &[Chunk],
        t: usize,
        first: usize,
        reverse: bool,
    ) -> [u64; LANES] {
        let pairs = |side: &Side| {
            let chunk = &chunks[if NEAR { 0 } else { side.load }];
            let tile = if reverse {
                chunk.reverse::<F>(t)
            } else {
                chunk.forward::<F>(t)
            };
            let network = side.network;
            [0, 1, 2, 3].map(|i| network.gather::<DEPTH>(tile.pair(first + i)))
        };
        let (head, rest) = self.pieces.split_first().expect("a mask keeps a base");
        let mut codes = pairs(head.side(reverse));
        if !NEAR {
            codes = codes.map(|code| code.shl(head.place));
            for piece in rest {
                let more = pairs(piece.side(reverse));
                for (code, more) in codes.iter_mut().zip(more) {
                    *code = code.or(more.shl(piece.place));
                }
            }
        }
        gather(|i| codes[i])
    }
}

impl Piece {
    #[inline(always)]
    fn side(&self, reverse: bool) -> &Side {
        if reverse {
            &self.reverse
        } else {
            &self.forward
        }
    }
}

/// Sets up to this size keep their pending codes on the stack.
const INLINE: usize = 16;

/// Codes of one mask at eight starts, with the live lanes of each strand.
#[derive(Clone, Copy, Default)]
struct Group {
    forward: [u64; LANES],
    reverse: [u64; LANES],
    live: (u8, u8),
}

impl<F: Format> SpacedScanner<F> {
    fn build(masks: Box<[Mask]>) -> Self {
        let mut loads = Vec::new();
        let mut load = |offset: usize| {
            loads.iter().position(|&o| o == offset).unwrap_or_else(|| {
                loads.push(offset);
                loads.len() - 1
            })
        };
        // Near scans read everything from the tile at the start itself.
        load(0);
        let kernels: Box<[_]> = masks.iter().map(|m| compile::<F>(m, &mut load)).collect();
        let pieces = kernels.iter().flat_map(|k| &k.pieces);
        Self {
            depth: pieces
                .map(|p| p.forward.network.depth().max(p.reverse.network.depth()))
                .max()
                .unwrap_or(0),
            shortest: masks.iter().map(Mask::span).min().unwrap_or(1),
            longest: masks.iter().map(Mask::span).max().unwrap_or(1),
            masks,
            kernels,
            loads: loads.into(),
            format: PhantomData,
        }
    }

    /// The same scans with codes in another format.
    pub fn format<G: Format>(self) -> SpacedScanner<G> {
        SpacedScanner::build(self.masks)
    }

    /// The masks, in the order of their indices.
    pub fn masks(&self) -> &[Mask] {
        &self.masks
    }

    /// Visit `(start, mask, code)` for every window whose kept positions
    /// are valid.
    #[inline]
    pub fn scan<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, usize, u64),
    ) {
        self.words::<false>(record.into(), |pos, mask, code, _, (live, _)| {
            if live {
                visit(pos, mask, code);
            }
        });
    }

    /// Visit `(start, mask, forward, reverse)` where at least one strand
    /// is valid.
    #[inline]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, usize, Option<u64>, Option<u64>),
    ) {
        self.words::<true>(record.into(), |pos, mask, f, r, (a, b)| {
            visit(pos, mask, a.then_some(f), b.then_some(r));
        });
    }

    /// Visit `(start, mask, code, strand)` with the smaller code of the two
    /// strands. The policy decides about windows with one valid strand. For
    /// an asymmetric mask, [`Strand::Palindrome`] only means equal codes.
    ///
    /// ```
    /// use bitloom::{kmer::Strand, spaced::{SpacedScanner, StrandPolicy}};
    /// let scanner = SpacedScanner::new(["10"])?;
    /// let mut hits = Vec::new();
    /// scanner.scan_canonical(b"NAT", StrandPolicy::Either, |pos, _, code, strand| {
    ///     hits.push((pos, code, strand));
    /// });
    /// assert_eq!(hits, [(0, 0b11, Strand::Reverse), (1, 0, Strand::Palindrome)]);
    /// # Ok::<(), bitloom::spaced::Error>(())
    /// ```
    #[inline]
    pub fn scan_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        policy: StrandPolicy,
        mut visit: impl FnMut(usize, usize, u64, Strand),
    ) {
        self.words::<true>(record.into(), |pos, mask, f, r, live| match live {
            (true, true) => {
                let (code, strand) = choose(f, r);
                visit(pos, mask, code, strand);
            }
            _ if policy == StrandPolicy::Both => {}
            (true, false) => visit(pos, mask, f, Strand::Forward),
            (false, true) => visit(pos, mask, r, Strand::Reverse),
            (false, false) => {}
        });
    }

    /// Visit `(mask, block)` with the codes of eight starts at a time. The
    /// masks follow each other at the same starts. Blocks without a hit
    /// are skipped.
    #[inline]
    pub fn blocks<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, &Block)) {
        self.groups::<false>(record.into(), |start, mask, group| {
            let (live, codes) = (group.live.0, group.forward);
            visit(mask, &Block { start, live, codes });
        });
    }

    /// Visit `(mask, forward, reverse)` blocks where either strand has a
    /// hit. Their live lanes differ where only one strand is valid.
    #[inline]
    pub fn blocks_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, &Block, &Block),
    ) {
        self.groups::<true>(record.into(), |start, mask, group| {
            let block = |live, codes| Block { start, live, codes };
            let forward = block(group.live.0, group.forward);
            visit(mask, &forward, &block(group.live.1, group.reverse));
        });
    }

    /// Visit `(mask, block)` with canonical codes, see
    /// [`Self::scan_canonical`].
    #[inline]
    pub fn blocks_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        policy: StrandPolicy,
        mut visit: impl FnMut(usize, &Block),
    ) {
        self.groups::<true>(record.into(), |start, mask, group| {
            let (a, b) = group.live;
            let live = match policy {
                StrandPolicy::Both => a & b,
                StrandPolicy::Either => a | b,
            };
            if live == 0 {
                return;
            }
            let codes = core::array::from_fn(|j| {
                let (f, r) = (group.forward[j], group.reverse[j]);
                match (a >> j & 1, b >> j & 1) {
                    (1, 0) => f,
                    (0, 1) => r,
                    _ => f.min(r),
                }
            });
            visit(mask, &Block { start, live, codes });
        });
    }

    // Each start in order, then each mask.
    #[inline(always)]
    fn words<const REVERSE: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, u64, u64, (bool, bool)),
    ) {
        let mut emit = |start: usize, mask: usize, group: &Group, j: usize| {
            let live = (group.live.0 >> j & 1 != 0, group.live.1 >> j & 1 != 0);
            if live.0 || live.1 {
                visit(start + j, mask, group.forward[j], group.reverse[j], live);
            }
        };
        let masks = self.kernels.len();
        if masks == 1 {
            return self.groups::<REVERSE>(
                record,
                #[inline(always)]
                |start, mask, group| {
                    for j in 0..LANES {
                        emit(start, mask, group, j);
                    }
                },
            );
        }
        let mut inline = [Group::default(); INLINE];
        let mut heap = Vec::new();
        let pending = if masks <= INLINE {
            &mut inline[..masks]
        } else {
            heap.resize(masks, Group::default());
            &mut heap[..]
        };
        self.all::<REVERSE>(
            record,
            #[inline(always)]
            |start, mask, group| {
                pending[mask] = *group;
                if mask + 1 != masks {
                    return;
                }
                for j in 0..LANES {
                    for (mask, group) in pending.iter().enumerate() {
                        emit(start, mask, group, j);
                    }
                }
            },
        );
    }

    #[inline(always)]
    fn groups<const REVERSE: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, &Group),
    ) {
        self.all::<REVERSE>(
            record,
            #[inline(always)]
            |start, mask, group| {
                if group.live != (0, 0) {
                    visit(start, mask, group);
                }
            },
        );
    }

    // Every mask at every group of eight starts, with or without a hit.
    #[inline(always)]
    fn all<const REVERSE: bool>(
        &self,
        record: Record<'_>,
        visit: impl FnMut(usize, usize, &Group),
    ) {
        if self.longest > 32 {
            let mut chunks = vec![Chunk::EMPTY; self.loads.len()];
            return self.drive::<REVERSE, false, STAGES>(record, &mut chunks, visit);
        }
        let mut chunk = [Chunk::EMPTY];
        match self.depth {
            0..=3 => self.drive::<REVERSE, true, 3>(record, &mut chunk, visit),
            4 => self.drive::<REVERSE, true, 4>(record, &mut chunk, visit),
            _ => self.drive::<REVERSE, true, STAGES>(record, &mut chunk, visit),
        }
    }

    // As for contiguous windows, tiles without a break have their own loop.
    #[inline(always)]
    fn drive<const REVERSE: bool, const NEAR: bool, const DEPTH: usize>(
        &self,
        record: Record<'_>,
        chunks: &mut [Chunk],
        mut visit: impl FnMut(usize, usize, &Group),
    ) {
        let len = record.len();
        let starts = |span| (len + 1).saturating_sub(span);
        let clean = if record.is_clean() {
            starts(self.longest) / STARTS
        } else {
            0
        };
        for i in 0..starts(self.shortest).div_ceil(STARTS) {
            let (pos, t) = (STARTS * i, i % TILES);
            if t == 0 {
                for (chunk, offset) in chunks.iter_mut().zip(&self.loads) {
                    chunk.fill::<F, REVERSE>(record, pos + offset, 32);
                }
            }
            for g in 0..STARTS / LANES {
                for (mask, kernel) in self.kernels.iter().enumerate() {
                    let live = |reverse| {
                        if i < clean {
                            return u8::MAX;
                        }
                        let fits = low(starts(kernel.span).saturating_sub(pos)) as u32;
                        ((kernel.live(chunks, t, reverse) & fits) >> (LANES * g)) as u8
                    };
                    let codes = |live: u8, reverse| {
                        if live == 0 {
                            return [0; LANES];
                        }
                        kernel.codes::<F, NEAR, DEPTH>(chunks, t, LANES / 2 * g, reverse)
                    };
                    let live = (live(false), if REVERSE { live(true) } else { 0 });
                    let group = Group {
                        forward: codes(live.0, false),
                        reverse: codes(live.1, true),
                        live,
                    };
                    visit(pos + LANES * g, mask, &group);
                }
            }
        }
    }
}

// Split the kept offsets into pieces of at most 32 positions. Gaps between
// pieces are never read.
fn compile<F: Format>(mask: &Mask, load: &mut impl FnMut(usize) -> usize) -> Kernel {
    let (span, weight) = (mask.span(), mask.weight());
    let mut pieces = Vec::new();
    let mut offsets = mask.offsets();
    while let Some(&first) = offsets.first() {
        // A short window is one piece at its own start on both strands.
        let first = if span <= 32 { 0 } else { first };
        let (here, rest) = offsets.split_at(offsets.partition_point(|&o| o < first + 32));
        let len = if span <= 32 {
            span
        } else {
            here[here.len() - 1] + 1 - first
        };
        let kept = here.iter().fold(0, |bits, o| bits | 1u32 << (o - first));
        let mirrored = kept.reverse_bits() >> (32 - len);
        // Loads have 32 bases. The first one is the highest pair of a
        // forward MSB window and the lowest of a reverse one. For LSB it
        // is the other way around.
        let mut side = |offset, kept: u32, reverse: bool| {
            let low = reverse != lsb::<F>();
            let places = if low { kept } else { kept.reverse_bits() };
            Side {
                load: load(offset),
                kept,
                network: Network::new(places),
            }
        };
        let before = weight - offsets.len();
        pieces.push(Piece {
            place: 2 * if lsb::<F>() { before } else { rest.len() } as u32,
            forward: side(first, kept, false),
            reverse: side(span - first - len, mirrored, true),
        });
        offsets = rest;
    }
    Kernel {
        span,
        pieces: pieces.into(),
    }
}
