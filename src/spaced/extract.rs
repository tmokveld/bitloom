//! Codes of one window at a time with PEXT.
//!
//! All windows of up to 32 bases at a start are part of one word, from which
//! one instruction takes the code of each mask. [`Slices`](super::slices)
//! computes the codes of one mask at many starts with vectors, which takes
//! more instructions per code.
//!
//! CPUs run one PEXT per cycle, or two at best. The loops here are short enough
//! to keep up with that. Anything else that needs the same unit slows them down.

use super::Mask;
use crate::dna::Record;
use crate::format::{Format, lsb};
use crate::window::{self, LANES, STARTS, Windows};
use safe_arch::population_extract_u64;

/// The widest window that fits a word.
const WIDEST: usize = 32;

/// Whether this CPU has a fast PEXT. AMD CPUs before Zen 3 run it in microcode,
/// which can take hundreds of cycles. They have SSE4a, unlike any from Intel,
/// but not VAES.
fn fast() -> bool {
    !std::is_x86_feature_detected!("sse4a") || std::is_x86_feature_detected!("vaes")
}

/// Masks with spans up to [`WIDEST`].
#[derive(Clone, Debug)]
pub(super) struct Extract {
    masks: Box<[Kept]>,
    shortest: usize,
}

/// What a mask keeps on either strand.
#[derive(Clone, Copy, Debug)]
struct Kept {
    need: [Need; 2],
    /// The digits of a word.
    digits: [u64; 2],
}

/// The bases that a window needs for a hit, one bit each: the kept ones, and in
/// the high half the last one, which must be there even if it is skipped.
type Need = u64;

/// Tiles and starts per batch, and groups of eight starts.
const TILES: usize = 4;
const BATCH: usize = TILES * STARTS;
const EIGHTS: usize = BATCH / LANES;

impl Extract {
    /// For masks that are faster to scan this way.
    pub(super) fn new<F: Format>(masks: &[Mask]) -> Option<Self> {
        if fast() {
            Self::fitting::<F>(masks)
        } else {
            None
        }
    }

    /// For any number of masks and on any CPU, if the spans allow it.
    pub(super) fn fitting<F: Format>(masks: &[Mask]) -> Option<Self> {
        if masks.iter().any(|mask| mask.span() > WIDEST) {
            return None;
        }
        let need = |mask: &Mask| {
            // The reverse complement mirrors the window under the same mask.
            let last = mask.span() - 1;
            let mut need = [1 << (32 + last); 2];
            for offset in mask.offsets() {
                need[0] |= 1 << offset;
                need[1] |= 1 << (last - offset);
            }
            need
        };
        let digits = |need: Need, reverse| {
            let kept = (0..32).filter(|i| need >> i & 1 != 0);
            kept.fold(0, |digits, i| {
                let low = lsb::<F>() != reverse;
                digits | 3 << (2 * if low { i } else { 31 - i })
            })
        };
        let kept = |mask: &Mask| {
            let need = need(mask);
            let digits = [digits(need[0], false), digits(need[1], true)];
            Kept { need, digits }
        };
        Some(Self {
            masks: masks.iter().map(kept).collect(),
            shortest: masks.iter().map(Mask::span).min().unwrap_or(1),
        })
    }

    /// Each start in order, then each mask, where any strand has a hit. With `ALL`
    /// those where all have one.
    #[inline(always)]
    pub(super) fn words<F: Format, const STRANDS: usize, const ALL: bool>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
    ) {
        let len = record.len();
        if let [mask] = *self.masks {
            return one::<F, STRANDS, ALL>(record, mask, self.shortest, visit);
        }
        window::bases::<F, STRANDS, 1>(
            record,
            (len + 1).saturating_sub(self.shortest),
            #[inline(always)]
            |start, [flags], windows| {
                let past = !window::low(len - start);
                let tile = Tile {
                    start,
                    flags,
                    past,
                    windows,
                };
                set::<F, STRANDS, ALL>(&self.masks, tile, &mut visit);
            },
        );
    }

    /// Eight starts of one mask with a hit on either strand. The codes of lanes
    /// that are not live are unspecified.
    ///
    /// Vectors that load what several stores have just written wait for these. So
    /// this hands over a batch that is complete while it computes the next one.
    #[inline(always)]
    pub(super) fn groups<F: Format, const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, [u8; STRANDS], [&[u64; LANES]; STRANDS]),
    ) {
        let len = record.len();
        let (mut one, mut two) = (Batch::EMPTY, Batch::EMPTY);
        let (mut now, mut then) = (&mut one, &mut two);
        window::bases::<F, STRANDS, TILES>(
            record,
            (len + 1).saturating_sub(self.shortest),
            #[inline(always)]
            |start, flags, windows| {
                let breaks = Breaks::of(&flags);
                // `Kept` is copied, since a store of a code might change it for all
                // that compilers know.
                for (mask, &Kept { need, digits }) in self.masks.iter().enumerate() {
                    (now.mask, now.start) = (mask, start);
                    now.whole = breaks.is_none();
                    if let Some(breaks) = &breaks {
                        for (live, need) in now.live.iter_mut().zip(need) {
                            *live = breaks.starts(need, len - start).to_le_bytes();
                        }
                    }
                    let whole = then.whole;
                    for g in 0..EIGHTS {
                        for j in 0..LANES {
                            let window = at::<F, STRANDS>(windows, 2 * g + j / 4, j % 4);
                            let codes = codes(window, &digits);
                            for (now, code) in now.codes.iter_mut().zip(codes) {
                                now[g][j] = code;
                            }
                        }
                        then.visit(g, whole, &mut visit);
                    }
                    core::mem::swap(&mut now, &mut then);
                }
            },
        );
        let whole = then.whole;
        for g in 0..EIGHTS {
            then.visit(g, whole, &mut visit);
        }
    }
}

/// The codes of one mask at 128 starts on each strand, in groups of eight.
#[repr(align(64))]
struct Batch<const STRANDS: usize> {
    codes: [[[u64; LANES]; EIGHTS]; STRANDS],
    /// Whether all starts have a hit. Otherwise there is one bit for each.
    whole: bool,
    live: [[u8; EIGHTS]; STRANDS],
    mask: usize,
    start: usize,
}

impl<const STRANDS: usize> Batch<STRANDS> {
    const EMPTY: Self = Self {
        codes: [[[0; LANES]; EIGHTS]; STRANDS],
        whole: false,
        live: [[0; EIGHTS]; STRANDS],
        mask: 0,
        start: 0,
    };

    /// Hand over a group if any of its starts has a hit.
    #[inline(always)]
    fn visit(
        &self,
        g: usize,
        whole: bool,
        visit: &mut impl FnMut(usize, usize, [u8; STRANDS], [&[u64; LANES]; STRANDS]),
    ) {
        let codes = self.codes.each_ref().map(|codes| &codes[g]);
        let start = self.start + LANES * g;
        if whole {
            return visit(self.mask, start, [u8::MAX; STRANDS], codes);
        }
        let live = self.live.each_ref().map(|live| live[g]);
        if live != [0; STRANDS] {
            visit(self.mask, start, live, codes);
        }
    }
}

/// The missing bases of a batch, for each tile the 64 from its first start on.
/// Entry i has those that are any of the bases in the set i of the next four.
struct Breaks([[u64; TILES]; 16]);

impl Breaks {
    /// The breaks of a batch if it has any.
    #[inline(always)]
    fn of(flags: &[u64; TILES]) -> Option<Self> {
        let whole = flags.iter().fold(1 << 63, |all, flags| all | !flags) == 1 << 63;
        (!whole).then(|| Self::new(flags))
    }

    #[inline(always)]
    fn new(flags: &[u64; TILES]) -> Self {
        let mut any = [[0; TILES]; 16];
        for i in 1..16_usize {
            let rest = any[i & (i - 1)];
            for t in 0..TILES {
                any[i][t] = rest[t] | !flags[t] >> i.trailing_zeros();
            }
        }
        Self(any)
    }

    /// The starts with a hit on one strand, with `left` bases from the first on.
    #[inline(never)]
    fn starts(&self, need: Need, left: usize) -> u128 {
        let mut dead = [0; TILES];
        for i in (0..32).step_by(4) {
            let any = &self.0[(need >> i) as usize & 15];
            for (dead, any) in dead.iter_mut().zip(any) {
                *dead |= any >> i;
            }
        }
        let last = 31 - need.leading_zeros() as usize;
        let fits = left.saturating_sub(last);
        let fits = if fits < BATCH {
            (1 << fits) - 1
        } else {
            u128::MAX
        };
        let mut all = 0;
        for (t, dead) in dead.iter().enumerate() {
            all |= u128::from(!dead as u32) << (STARTS * t);
        }
        all & fits
    }
}

/// The windows at 32 starts.
#[derive(Clone, Copy)]
struct Tile<'a, const STRANDS: usize> {
    start: usize,
    /// Of the 64 bases from the first start on, those that are valid.
    flags: u64,
    /// Those that are past the end of the record.
    past: u64,
    windows: Windows<'a, STRANDS>,
}

impl<const STRANDS: usize> Tile<'_, STRANDS> {
    /// Whether every window of up to 32 bases has a hit.
    #[inline(always)]
    fn is_full(&self) -> bool {
        self.flags | 1 << 63 == u64::MAX
    }

    /// What is missing at start `j`, in the form of [`Need`].
    #[inline(always)]
    fn missing(&self, j: usize) -> Need {
        !(self.flags >> j) & window::low(32) | self.past >> j << 32
    }
}

/// Visit the hits of a single mask. Finding them for a batch at a time takes less
/// work than a look at the bases of each window.
#[inline(always)]
fn one<F: Format, const STRANDS: usize, const ALL: bool>(
    record: Record<'_>,
    Kept { need, digits }: Kept,
    span: usize,
    mut visit: impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    let len = record.len();
    window::bases::<F, STRANDS, TILES>(
        record,
        (len + 1).saturating_sub(span),
        #[inline(always)]
        |start, flags, windows| {
            let mut live = [u128::MAX; STRANDS];
            if let Some(breaks) = Breaks::of(&flags) {
                for (live, need) in live.iter_mut().zip(need) {
                    *live = breaks.starts(need, len - start);
                }
                if ALL {
                    live = [live.iter().fold(u128::MAX, |all, live| all & live); STRANDS];
                }
            }
            for t in 0..TILES {
                let live = live.map(|live| (live >> (STARTS * t)) as u32);
                let start = start + STARTS * t;
                if live == [u32::MAX; STRANDS] {
                    // One index for all rows, since every instruction counts here.
                    let mut start = start;
                    for row in 0..STARTS / 4 {
                        for p in 0..4 {
                            let window = at::<F, STRANDS>(windows, 8 * t + row, p);
                            let codes = codes(window, &digits);
                            visit(start + p, 0, codes, [true; STRANDS]);
                        }
                        start += 4;
                    }
                    continue;
                }
                // The hits after a break depend on the mask alone, so branch
                // predictors learn them.
                for row in 0..STARTS / 4 {
                    for p in 0..4 {
                        let j = 4 * row + p;
                        let live = live.map(|live| live >> j & 1 != 0);
                        if live != [false; STRANDS] {
                            let window = at::<F, STRANDS>(windows, 8 * t + row, p);
                            visit(start + j, 0, codes(window, &digits), live);
                        }
                    }
                }
            }
        },
    );
}

/// Visit a tile for several masks.
#[inline(always)]
fn set<F: Format, const STRANDS: usize, const ALL: bool>(
    masks: &[Kept],
    tile: Tile<'_, STRANDS>,
    visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    if tile.is_full() {
        // A loop for each length of a small set or of the rest, since a counter for
        // it would take long compared to the codes of a few masks.
        return match masks.len() {
            2 => few::<F, STRANDS, 2>(masks, tile, visit),
            3 => few::<F, STRANDS, 3>(masks, tile, visit),
            4 => few::<F, STRANDS, 4>(masks, tile, visit),
            5 => few::<F, STRANDS, 5>(masks, tile, visit),
            6 => few::<F, STRANDS, 6>(masks, tile, visit),
            7 => few::<F, STRANDS, 7>(masks, tile, visit),
            count => match count % 8 {
                0 => full::<F, STRANDS, 0>(masks, tile, visit),
                1 => full::<F, STRANDS, 1>(masks, tile, visit),
                2 => full::<F, STRANDS, 2>(masks, tile, visit),
                3 => full::<F, STRANDS, 3>(masks, tile, visit),
                4 => full::<F, STRANDS, 4>(masks, tile, visit),
                5 => full::<F, STRANDS, 5>(masks, tile, visit),
                6 => full::<F, STRANDS, 6>(masks, tile, visit),
                _ => full::<F, STRANDS, 7>(masks, tile, visit),
            },
        };
    }
    for row in 0..STARTS / 4 {
        for p in 0..4 {
            let j = 4 * row + p;
            let window = at::<F, STRANDS>(tile.windows, row, p);
            let missing = tile.missing(j);
            // Most starts of the tile still have all hits.
            if missing == 0 {
                every::<STRANDS, ALL>(masks, tile.start + j, window, 0, visit);
            } else {
                every::<STRANDS, ALL>(masks, tile.start + j, window, missing, visit);
            }
        }
    }
}

/// Visit a tile where all of `N` masks hit.
#[inline(always)]
fn few<F: Format, const STRANDS: usize, const N: usize>(
    masks: &[Kept],
    tile: Tile<'_, STRANDS>,
    visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    // A copy, or else compilers store what the callback adds up after every code,
    // since that might change a mask for all they know.
    let digits: [[u64; 2]; N] = core::array::from_fn(|k| masks[k].digits);
    for row in 0..STARTS / 4 {
        for p in 0..4 {
            let window = at::<F, STRANDS>(tile.windows, row, p);
            for (k, digits) in digits.iter().enumerate() {
                let codes = codes(window, digits);
                visit(tile.start + 4 * row + p, k, codes, [true; STRANDS]);
            }
        }
    }
}

/// Visit a tile where all masks hit. Their number is `N` more than a multiple of
/// eight. A copy of these masks costs more than it saves.
#[inline(always)]
fn full<F: Format, const STRANDS: usize, const N: usize>(
    masks: &[Kept],
    tile: Tile<'_, STRANDS>,
    visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    let (eights, rest) = masks.as_chunks::<8>();
    let rest = &rest[..N];
    for row in 0..STARTS / 4 {
        for p in 0..4 {
            let window = at::<F, STRANDS>(tile.windows, row, p);
            let start = tile.start + 4 * row + p;
            for (i, eight) in eights.iter().enumerate() {
                // Every mask keeps a base. Compilers do not see that, and unroll no
                // loop with a second end, which would prepare for hundreds of masks.
                if eight[0].digits[0] == 0 {
                    break;
                }
                for (k, mask) in eight.iter().enumerate() {
                    let codes = codes(window, &mask.digits);
                    visit(start, 8 * i + k, codes, [true; STRANDS]);
                }
            }
            for (k, mask) in rest.iter().enumerate() {
                let codes = codes(window, &mask.digits);
                visit(start, 8 * eights.len() + k, codes, [true; STRANDS]);
            }
        }
    }
}

/// Visit the masks that have a hit at a start, given what is missing there.
#[inline(always)]
fn every<const STRANDS: usize, const ALL: bool>(
    masks: &[Kept],
    start: usize,
    window: [u64; STRANDS],
    missing: Need,
    visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    let mut one = |index, mask: &Kept| {
        let live = hits::<STRANDS, ALL>(&mask.need, missing);
        if live != [false; STRANDS] {
            visit(start, index, codes(window, &mask.digits), live);
        }
    };
    let (eights, rest) = masks.as_chunks::<8>();
    for (i, eight) in eights.iter().enumerate() {
        // See `full`.
        if eight[0].digits[0] == 0 {
            break;
        }
        for (k, mask) in eight.iter().enumerate() {
            one(8 * i + k, mask);
        }
    }
    // At most seven, which compilers then write out.
    for k in 0..7 {
        let Some(mask) = rest.get(k) else {
            break;
        };
        one(8 * eights.len() + k, mask);
    }
}

/// Whether each strand of a mask has a hit, or with `ALL` all strands, given
/// what is missing.
#[inline(always)]
fn hits<const STRANDS: usize, const ALL: bool>(need: &[Need; 2], missing: Need) -> [bool; STRANDS] {
    if ALL {
        return [(need[0] | need[1]) & missing == 0; STRANDS];
    }
    core::array::from_fn(|strand| need[strand] & missing == 0)
}

/// The window at start `4 * row + p` of a tile on each strand.
#[inline(always)]
fn at<F: Format, const STRANDS: usize>(
    windows: Windows<'_, STRANDS>,
    row: usize,
    p: usize,
) -> [u64; STRANDS] {
    let mut out = [0; STRANDS];
    for (strand, out) in out.iter_mut().enumerate() {
        *out = windows.window::<F>(strand, row, p);
    }
    out
}

#[inline(always)]
fn codes<const STRANDS: usize>(windows: [u64; STRANDS], digits: &[u64; 2]) -> [u64; STRANDS] {
    let mut codes = [0; STRANDS];
    for (strand, code) in codes.iter_mut().enumerate() {
        *code = population_extract_u64(windows[strand], digits[strand]);
    }
    codes
}
