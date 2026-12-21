use super::network::{Network, STAGES};
use super::{Error, Mask, StrandPolicy};
use crate::block::Block;
use crate::dna::{PackedDna, Record};
use crate::format::{AcgtMsb, Format, lsb};
use crate::kmer::{Strand, choose, gather};
use crate::window::{LANES, Pair, Plane, Reader, STARTS, Span, Tile, low, tiles};
use core::marker::PhantomData;

/// Kept bases within one word of the window. The two strands start at
/// different input positions, but share the network.
#[derive(Clone, Debug)]
struct Piece {
    span: Span,
    network: Network,
    /// Places left of the bases that this piece contributes, in bits.
    place: u32,
    forward: Side,
    reverse: Side,
}

/// Where one strand of a piece reads the record.
#[derive(Clone, Copy, Debug)]
struct Side {
    /// Index into the distinct load offsets of the scanner.
    load: usize,
    /// Kept input positions, relative to the load.
    kept: u32,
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
/// Masks of span 32 or less need no allocation while scanning, unless the
/// set has more than 16. The scanner can be shared between threads.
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

/// One strand of all masks at a tile, with their live starts.
trait Source {
    fn code<const DEPTH: usize>(&self, kernel: &Kernel, reverse: bool, i: usize) -> Pair;
    fn live(&self, kernel: &Kernel, reverse: bool) -> u32;
}

/// All windows lie within one tile.
struct Near {
    forward: Plane,
    reverse: Plane,
    flags: u64,
}

/// Wide windows, assembled from the tiles at each load offset.
struct Far<'a> {
    loads: &'a [(Plane, Plane, u64)],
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

impl Source for Near {
    #[inline(always)]
    fn code<const DEPTH: usize>(&self, kernel: &Kernel, reverse: bool, i: usize) -> Pair {
        let piece = &kernel.pieces[0];
        let plane = if reverse {
            &self.reverse
        } else {
            &self.forward
        };
        piece.network.gather::<DEPTH>(plane.pair(piece.span, i))
    }

    #[inline(always)]
    fn live(&self, kernel: &Kernel, reverse: bool) -> u32 {
        let piece = &kernel.pieces[0];
        let side = if reverse {
            piece.reverse
        } else {
            piece.forward
        };
        eligible(self.flags, side.kept)
    }
}

impl Source for Far<'_> {
    #[inline(always)]
    fn code<const DEPTH: usize>(&self, kernel: &Kernel, reverse: bool, i: usize) -> Pair {
        let mut code = Pair::splat(0);
        for piece in &kernel.pieces {
            let plane = if reverse {
                &self.loads[piece.reverse.load].1
            } else {
                &self.loads[piece.forward.load].0
            };
            let kept = piece.network.gather::<DEPTH>(plane.pair(piece.span, i));
            code = code.or(kept.shl(piece.place));
        }
        code
    }

    #[inline(always)]
    fn live(&self, kernel: &Kernel, reverse: bool) -> u32 {
        kernel.pieces.iter().fold(u32::MAX, |live, piece| {
            let side = if reverse {
                piece.reverse
            } else {
                piece.forward
            };
            live & eligible(self.loads[side.load].2, side.kept)
        })
    }
}

/// Starts packed at a time from ASCII, for spans that exceed one tile.
const CHUNK: usize = 4096;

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
            depth: pieces.map(|p| p.network.depth()).max().unwrap_or(0),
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
        let masks = self.kernels.len();
        let mut inline = [Group::default(); INLINE];
        let mut heap = Vec::new();
        let pending = if masks <= INLINE {
            &mut inline[..masks]
        } else {
            heap.resize(masks, Group::default());
            &mut heap[..]
        };
        self.all::<REVERSE>(record, |start, mask, group| {
            pending[mask] = *group;
            if mask + 1 != masks {
                return;
            }
            for j in 0..LANES {
                for (mask, group) in pending.iter().enumerate() {
                    let live = (group.live.0 >> j & 1 != 0, group.live.1 >> j & 1 != 0);
                    if live.0 || live.1 {
                        visit(start + j, mask, group.forward[j], group.reverse[j], live);
                    }
                }
            }
        });
    }

    #[inline(always)]
    fn groups<const REVERSE: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, &Group),
    ) {
        self.all::<REVERSE>(record, |start, mask, group| {
            if group.live != (0, 0) {
                visit(start, mask, group);
            }
        });
    }

    // Every mask at every group of eight starts, with or without a hit.
    #[inline(always)]
    fn all<const REVERSE: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, &Group),
    ) {
        match self.depth {
            0..=3 => self.drive::<REVERSE, 3>(record, &mut visit),
            4 => self.drive::<REVERSE, 4>(record, &mut visit),
            _ => self.drive::<REVERSE, STAGES>(record, &mut visit),
        }
    }

    #[inline(always)]
    fn drive<const REVERSE: bool, const DEPTH: usize>(
        &self,
        record: Record<'_>,
        visit: &mut impl FnMut(usize, usize, &Group),
    ) {
        let len = record.len();
        if self.longest <= 32 {
            tiles(record, self.shortest, |pos, tile| {
                let near = Near {
                    forward: tile.forward::<F>(),
                    reverse: tile.reverse::<F>(),
                    flags: tile.flags,
                };
                self.tile::<REVERSE, DEPTH>(&near, pos, len - pos, visit);
            });
            return;
        }
        match record {
            Record::Packed(view) => {
                self.far::<REVERSE, DEPTH>(Reader::new(view), 0, len, len, visit);
            }
            Record::Ascii(text) | Record::Trusted(text) => {
                let trusted = matches!(record, Record::Trusted(_));
                let mut dna = PackedDna::default();
                for base in (0..len).step_by(CHUNK) {
                    let end = len.min(base + CHUNK + self.longest - 1);
                    if trusted {
                        dna.repack_trusted(&text[base..end]);
                    } else {
                        dna.repack(&text[base..end]);
                    }
                    let reader = Reader::new(dna.view());
                    let owned = CHUNK.min(len - base);
                    self.far::<REVERSE, DEPTH>(reader, base, owned, len - base, visit);
                }
            }
        }
    }

    // The first `owned` starts of a reader that begins at `base`.
    #[inline(always)]
    fn far<const REVERSE: bool, const DEPTH: usize>(
        &self,
        reader: Reader<'_>,
        base: usize,
        owned: usize,
        left: usize,
        visit: &mut impl FnMut(usize, usize, &Group),
    ) {
        let starts = owned.min((left + 1).saturating_sub(self.shortest));
        let blank = Tile::default();
        let blank = (blank.forward::<F>(), blank.reverse::<F>(), 0);
        let mut loads = vec![blank; self.loads.len()];
        for pos in (0..starts).step_by(STARTS) {
            for (slot, offset) in loads.iter_mut().zip(&self.loads) {
                let tile = reader.tile(pos + offset);
                *slot = (tile.forward::<F>(), tile.reverse::<F>(), tile.flags);
            }
            let far = Far { loads: &loads };
            self.tile::<REVERSE, DEPTH>(&far, base + pos, left - pos, visit);
        }
    }

    // All masks at 32 starts, of which `left` bases remain in the record.
    #[inline(always)]
    fn tile<const REVERSE: bool, const DEPTH: usize>(
        &self,
        source: &impl Source,
        pos: usize,
        left: usize,
        visit: &mut impl FnMut(usize, usize, &Group),
    ) {
        for g in 0..STARTS / LANES {
            for (mask, kernel) in self.kernels.iter().enumerate() {
                let fits = low((left + 1).saturating_sub(kernel.span)) as u32;
                let live = |reverse| ((source.live(kernel, reverse) & fits) >> (LANES * g)) as u8;
                let codes = |live: u8, reverse| {
                    if live == 0 {
                        return [0; LANES];
                    }
                    gather(|i| source.code::<DEPTH>(kernel, reverse, LANES / 2 * g + i))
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
        // The window keeps its last base lowest, or its first for LSB. The
        // reversed window reads the same places from its own start.
        let places = if lsb::<F>() { kept } else { mirrored };
        let before = weight - offsets.len();
        pieces.push(Piece {
            span: Span::new(len),
            network: Network::new(places),
            place: 2 * if lsb::<F>() { before } else { rest.len() } as u32,
            forward: Side {
                load: load(first),
                kept,
            },
            reverse: Side {
                load: load(span - first - len),
                kept: mirrored,
            },
        });
        offsets = rest;
    }
    Kernel {
        span,
        pieces: pieces.into(),
    }
}
