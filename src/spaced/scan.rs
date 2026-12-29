#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
use super::extract::Extract;
use super::slices::{Grams, Planes, STARTS, Slices};
use super::{Error, Mask, StrandPolicy};
use crate::block::Block;
use crate::dna::Record;
use crate::format::{AcgtMsb, Format};
use crate::kmer::{Strand, choose, choose_once};
use crate::window::{LANES, least};
use core::marker::PhantomData;

/// Starts between two moves of the buffer, for masks that are not wider.
pub(super) const STEP: usize = 4 * STARTS;

/// Blocks of a buffer that is kept on the stack, enough for a span of 128.
const NEAR: usize = 6;

/// Whole-record scans for a set of [`Mask`]s.
///
/// Hits are ordered by start, then by the index of the mask in the set.
/// Masks can differ in span and weight and may repeat. Codes are bare
/// `u64` words of [`Mask::weight`] bases in the format `F`. The `blocks`
/// methods hand over eight starts of one mask at a time.
///
/// Scans of one mask with a span up to 128 do not allocate, nor do the
/// `blocks` methods for sets of such masks. The scanner can be shared
/// between threads.
#[derive(Clone, Debug)]
pub struct SpacedScanner<F: Format = AcgtMsb> {
    masks: Box<[Mask]>,
    /// The forward and the reverse strand of each mask.
    kernels: Box<[[Slices; 2]]>,
    shortest: usize,
    longest: usize,
    #[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
    extract: Option<Extract>,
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

/// Buffers from the start of a cache line on, if they are read with 32 bytes at
/// a time. Otherwise the speed of a scan depends on where the frame of its
/// caller puts them. Smaller vectors do not gain from this, and Zen 5 loses.
#[cfg_attr(
    all(feature = "simd", target_arch = "x86_64", target_feature = "avx2"),
    repr(align(64))
)]
struct Lines<T>(T);

/// With `ALL`, the starts that are live on all strands.
#[inline(always)]
fn common<const STRANDS: usize, const ALL: bool>(live: [u128; STRANDS]) -> [u128; STRANDS] {
    if ALL {
        [live.iter().fold(u128::MAX, |all, live| all & live); STRANDS]
    } else {
        live
    }
}

/// Codes of one mask at 128 starts on each strand.
type Batch<const STRANDS: usize> = [[u64; STARTS]; STRANDS];

impl<F: Format> SpacedScanner<F> {
    fn build(masks: Box<[Mask]>) -> Self {
        let strands = |mask| [false, true].map(|reverse| Slices::new::<F>(mask, reverse));
        Self {
            kernels: masks.iter().map(strands).collect(),
            shortest: masks.iter().map(Mask::span).min().unwrap_or(1),
            longest: masks.iter().map(Mask::span).max().unwrap_or(1),
            #[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
            extract: Extract::new::<F>(&masks),
            masks,
            format: PhantomData,
        }
    }

    /// The same scans with codes in another format.
    pub fn format<G: Format>(self) -> SpacedScanner<G> {
        SpacedScanner::build(self.masks)
    }

    /// The same scans, with PEXT if the spans allow it or without.
    #[cfg(all(
        test,
        feature = "simd",
        target_arch = "x86_64",
        target_feature = "bmi2"
    ))]
    pub(super) fn extracting(mut self, on: bool) -> Self {
        self.extract = on.then(|| Extract::fitting::<F>(&self.masks)).flatten();
        self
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
        self.words::<1, false>(
            record.into(),
            #[inline(always)]
            |pos, mask, [code], _| visit(pos, mask, code),
        );
    }

    /// Visit `(start, mask, forward, reverse)` where at least one strand
    /// is valid.
    #[inline]
    pub fn scan_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, usize, Option<u64>, Option<u64>),
    ) {
        self.words::<2, false>(
            record.into(),
            #[inline(always)]
            |pos, mask, [f, r], [a, b]| visit(pos, mask, a.then_some(f), b.then_some(r)),
        );
    }

    /// Visit `(start, mask, code, strand)` with the smaller code of the two
    /// strands. The policy decides about windows with one valid strand.
    /// [`Strand::Tie`] means both codes are equal. For example, the mask
    /// `100` selects A from both ACT and its reverse complement AGT.
    ///
    /// ```
    /// use bitloom::{kmer::Strand, spaced::{SpacedScanner, StrandPolicy}};
    /// let scanner = SpacedScanner::new(["10"])?;
    /// let mut hits = Vec::new();
    /// scanner.scan_canonical(b"NAT", StrandPolicy::Either, |pos, _, code, strand| {
    ///     hits.push((pos, code, strand));
    /// });
    /// assert_eq!(hits, [(0, 0b11, Strand::Reverse), (1, 0, Strand::Tie)]);
    /// # Ok::<(), bitloom::spaced::Error>(())
    /// ```
    #[inline]
    pub fn scan_canonical<'a>(
        &self,
        record: impl Into<Record<'a>>,
        policy: StrandPolicy,
        mut visit: impl FnMut(usize, usize, u64, Strand),
    ) {
        let record = record.into();
        if policy == StrandPolicy::Both {
            return self.words::<2, true>(
                record,
                #[inline(always)]
                |pos, mask, [f, r], _| {
                    let (code, strand) = choose_once(f, r, true);
                    visit(pos, mask, code, strand);
                },
            );
        }
        self.words::<2, false>(
            record,
            #[inline(always)]
            |pos, mask, [f, r], live| {
                let (code, strand) = match live {
                    [true, true] => choose(f, r, true),
                    [true, false] => (f, Strand::Forward),
                    _ => (r, Strand::Reverse),
                };
                visit(pos, mask, code, strand);
            },
        );
    }

    /// Visit `(mask, block)` with the codes of eight starts at a time.
    /// Blocks without a hit are skipped. Those of one mask are in
    /// increasing order, interleaved with those of other masks.
    #[inline]
    pub fn blocks<'a>(&self, record: impl Into<Record<'a>>, mut visit: impl FnMut(usize, &Block)) {
        self.groups::<1>(
            record.into(),
            #[inline(always)]
            |mask, start, [live], [codes]| {
                let codes = *codes;
                visit(mask, &Block { start, live, codes });
            },
        );
    }

    /// Visit `(mask, forward, reverse)` blocks where either strand has a
    /// hit. Their live lanes differ where only one strand is valid.
    #[inline]
    pub fn blocks_both<'a>(
        &self,
        record: impl Into<Record<'a>>,
        mut visit: impl FnMut(usize, &Block, &Block),
    ) {
        self.groups::<2>(
            record.into(),
            #[inline(always)]
            |mask, start, [a, b], [f, r]| {
                let block = |live, codes: &_| Block {
                    start,
                    live,
                    codes: *codes,
                };
                visit(mask, &block(a, f), &block(b, r));
            },
        );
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
        self.groups::<2>(
            record.into(),
            #[inline(always)]
            |mask, start, [a, b], [f, r]| {
                let live = match policy {
                    StrandPolicy::Both => a & b,
                    StrandPolicy::Either => a | b,
                };
                if live == 0 {
                    return;
                }
                // Lanes with one valid strand are not live for `Both`.
                let codes = if a == b || policy == StrandPolicy::Both {
                    least(f, r)
                } else {
                    // The code of a dead lane must not win.
                    let code =
                        |live: u8, code: u64, j| code | u64::from(live >> j & 1).wrapping_sub(1);
                    core::array::from_fn(|j| code(a, f[j], j).min(code(b, r[j], j)))
                };
                visit(mask, &Block { start, live, codes });
            },
        );
    }

    // Eight starts with a hit on either strand. The codes of lanes that are
    // not live are unspecified.
    #[inline(always)]
    fn groups<const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, [u8; STRANDS], [&[u64; LANES]; STRANDS]),
    ) {
        #[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
        if let Some(extract) = &self.extract {
            return extract.groups::<F, STRANDS>(record, visit);
        }
        let own = record; // See `crate::window::tiles`.
        let mut codes = [[0; STARTS]; STRANDS];
        self.batches::<STRANDS>(
            record,
            #[inline(always)]
            |pos, windows| {
                for mask in 0..self.masks.len() {
                    let live = self.codes(mask, &own, pos, windows, &mut codes);
                    for g in 0..STARTS / LANES {
                        let live = live.map(|live| (live >> (LANES * g)) as u8);
                        if live != [0; STRANDS] {
                            let codes = codes.each_ref().map(|codes| &codes.as_chunks().0[g]);
                            visit(mask, pos + LANES * g, live, codes);
                        }
                    }
                }
            },
        );
    }

    // Each start in order, then each mask, where any strand has a hit. With `ALL`
    // those where all have one.
    #[inline(always)]
    fn words<const STRANDS: usize, const ALL: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
    ) {
        #[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
        if let Some(extract) = &self.extract {
            return extract.words::<F, STRANDS, ALL>(record, visit);
        }
        let own = record; // See `crate::window::tiles`.
        let masks = self.masks.len();
        if masks == 1 {
            let mut codes = Lines([[0; STARTS]; STRANDS]);
            let codes = &mut codes.0;
            return self.batches::<STRANDS>(
                record,
                #[inline(always)]
                |pos, windows| {
                    let live = common::<STRANDS, ALL>(self.codes(0, &own, pos, windows, codes));
                    let at = |j: usize| codes.each_ref().map(|codes| codes[j]);
                    if live == [u128::MAX; STRANDS] {
                        for j in 0..STARTS {
                            visit(pos + j, 0, at(j), [true; STRANDS]);
                        }
                        return;
                    }
                    // Around a break most groups of eight still have all hits.
                    let live = live.map(u128::to_le_bytes);
                    for g in 0..STARTS / 8 {
                        let live = live.map(|live| live[g]);
                        if live == [u8::MAX; STRANDS] {
                            for j in 8 * g..8 * g + 8 {
                                visit(pos + j, 0, at(j), [true; STRANDS]);
                            }
                            continue;
                        }
                        let mut any = live.iter().fold(0, |any, live| any | live);
                        while any != 0 {
                            let i = any.trailing_zeros() as usize;
                            let live = live.map(|live| live >> i & 1 != 0);
                            visit(pos + 8 * g + i, 0, at(8 * g + i), live);
                            any &= any - 1;
                        }
                    }
                },
            );
        }
        let mut codes: Vec<Batch<STRANDS>> = vec![[[0; STARTS]; STRANDS]; masks];
        let mut live = vec![[0; STRANDS]; masks];
        self.batches::<STRANDS>(
            record,
            #[inline(always)]
            |pos, windows| {
                let (mut all, mut any) = (u128::MAX, 0);
                for (mask, (codes, live)) in codes.iter_mut().zip(&mut live).enumerate() {
                    *live = common::<STRANDS, ALL>(self.codes(mask, &own, pos, windows, codes));
                    all = live.iter().fold(all, |all, live| all & live);
                    any = live.iter().fold(any, |any, live| any | live);
                }
                // Most breaks are in no window of a start or in those of all
                // masks. Only the others need a look at each mask.
                let (all, any) = (halves(all), halves(any));
                for j in 0..STARTS {
                    let at = |mask: usize| codes[mask].each_ref().map(|codes| codes[j]);
                    if all[j / 64] >> (j % 64) & 1 != 0 {
                        // Four masks with a fixed distance between their codes take
                        // fewer instructions. Only x86-64 gains from it.
                        let fours = if cfg!(target_arch = "x86_64") {
                            codes.as_chunks::<4>().0
                        } else {
                            &[]
                        };
                        for (i, four) in fours.iter().enumerate() {
                            let at = |mask: usize| four[mask].each_ref().map(|codes| codes[j]);
                            visit(pos + j, 4 * i, at(0), [true; STRANDS]);
                            visit(pos + j, 4 * i + 1, at(1), [true; STRANDS]);
                            visit(pos + j, 4 * i + 2, at(2), [true; STRANDS]);
                            visit(pos + j, 4 * i + 3, at(3), [true; STRANDS]);
                        }
                        for mask in 4 * fours.len()..codes.len() {
                            visit(pos + j, mask, at(mask), [true; STRANDS]);
                        }
                        continue;
                    }
                    if any[j / 64] >> (j % 64) & 1 == 0 {
                        continue;
                    }
                    let bit = |live: u128| halves(live)[j / 64] >> (j % 64) & 1;
                    for (i, live) in live.chunks(64).enumerate() {
                        // Gather first. A branch per mask is hard to predict.
                        let mut hits = 0;
                        for (mask, live) in live.iter().enumerate() {
                            hits |= live.iter().fold(0, |any, live| any | bit(*live)) << mask;
                        }
                        while hits != 0 {
                            let mask = hits.trailing_zeros() as usize;
                            let live = live[mask].map(|live| bit(live) != 0);
                            visit(pos + j, 64 * i + mask, at(64 * i + mask), live);
                            hits &= hits - 1;
                        }
                    }
                }
            },
        );
    }

    // The codes of one mask from `pos` on. Returns the live starts.
    #[inline]
    fn codes<const STRANDS: usize>(
        &self,
        mask: usize,
        record: &Record<'_>,
        pos: usize,
        windows: &mut Windows<'_, STRANDS>,
        out: &mut Batch<STRANDS>,
    ) -> [u128; STRANDS] {
        let span = self.masks[mask].span();
        let left = (record.len() + 1).saturating_sub(span + pos);
        let fits = if left < STARTS {
            (1 << left) - 1
        } else {
            u128::MAX
        };
        let flags = &windows.grams.flags[windows.batch..];
        let clean = record.is_clean()
            || flags[..=span.div_ceil(STARTS)]
                .iter()
                .all(|&flags| flags == u128::MAX);
        core::array::from_fn(|strand| {
            let kernel = &self.kernels[mask][strand];
            let live = if clean {
                fits
            } else {
                fits & kernel.live(flags)
            };
            if live != 0 {
                let grams = windows.grams.strands[strand][windows.batch..].as_flattened();
                kernel.codes(grams, windows.planes, &mut out[strand]);
            }
            live
        })
    }

    // Every 128 starts at which the shortest mask still fits.
    #[inline(always)]
    fn batches<const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, &mut Windows<'_, STRANDS>),
    ) {
        let starts = (record.len() + 1).saturating_sub(self.shortest);
        let count = starts.div_ceil(STARTS);
        if count == 0 {
            return;
        }
        let own = record; // See `crate::window::tiles`.
        // A buffer for wide masks moves on by their span, so that the cost
        // of moving it does not depend on the span.
        let step = STEP.max(self.longest).div_ceil(STARTS).min(count);
        let blocks = Grams::<STRANDS>::blocks(self.longest, step);
        let mut near = Lines(([[[0; STARTS]; NEAR]; STRANDS], [0; NEAR]));
        let near = &mut near.0;
        let mut far = (Vec::new(), Vec::new());
        let mut grams = if blocks <= NEAR {
            let strands = near.0.each_mut().map(|strand| &mut strand[..blocks]);
            Grams::new(strands, &mut near.1[..blocks])
        } else {
            far.0.resize(STRANDS * blocks, [0; STARTS]);
            far.1.resize(blocks, 0);
            let mut strands = far.0.chunks_exact_mut(blocks);
            Grams::new(
                core::array::from_fn(|_| strands.next().expect("one part per strand")),
                &mut far.1,
            )
        };
        let mut planes = Lines([[0; STARTS]; 8]);
        for i in 0..count {
            if i.is_multiple_of(step) {
                grams.fill::<F>(&own, STARTS * i, step);
            }
            let mut windows = Windows {
                grams: &grams,
                batch: i % step,
                planes: &mut planes.0,
            };
            visit(STARTS * i, &mut windows);
        }
    }
}

#[inline(always)]
fn halves(flags: u128) -> [u64; 2] {
    [flags as u64, (flags >> 64) as u64]
}

/// The input around 128 starts.
struct Windows<'a, const STRANDS: usize> {
    grams: &'a Grams<'a, STRANDS>,
    /// Blocks before the first start.
    batch: usize,
    planes: &'a mut Planes,
}
