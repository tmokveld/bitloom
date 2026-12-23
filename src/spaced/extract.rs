//! Codes of one window at a time with PEXT, for sets of masks.
//!
//! All windows of up to 32 bases at a start are part of one word, from which
//! one instruction takes the code of each mask. [`Slices`](super::slices)
//! computes the codes of one mask at many starts with vectors. That is faster
//! for one mask, but those of a set have to be stored and read back in the
//! order of the scan.

use super::Mask;
use crate::dna::Record;
use crate::format::{Format, lsb};
use crate::window::{self, Tile};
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
    /// The digits that each mask keeps of a word, for either strand.
    digits: Box<[[u64; 2]]>,
    needs: Box<[Need]>,
    shortest: usize,
}

/// What a mask needs for a hit.
#[derive(Clone, Copy, Debug)]
struct Need {
    /// One bit for each kept base of the window, for either strand.
    bases: [u32; 2],
    span: usize,
}

impl Extract {
    /// For masks that are faster to scan this way.
    pub(super) fn new<F: Format>(masks: &[Mask]) -> Option<Self> {
        if masks.len() > 1 && fast() {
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
            let mut bases = [0; 2];
            for offset in mask.offsets() {
                bases[0] |= 1 << offset;
                bases[1] |= 1 << (mask.span() - 1 - offset);
            }
            let span = mask.span();
            Need { bases, span }
        };
        let digits = |bases: u32, reverse| {
            let kept = (0..32).filter(|i| bases >> i & 1 != 0);
            kept.fold(0, |digits, i| {
                let low = lsb::<F>() != reverse;
                digits | 3 << (2 * if low { i } else { 31 - i })
            })
        };
        let needs: Box<[Need]> = masks.iter().map(need).collect();
        let both = |need: &Need| [digits(need.bases[0], false), digits(need.bases[1], true)];
        Some(Self {
            digits: needs.iter().map(both).collect(),
            needs,
            shortest: masks.iter().map(Mask::span).min().unwrap_or(1),
        })
    }

    /// Each start in order, then each mask.
    #[inline(always)]
    pub(super) fn words<F: Format, const STRANDS: usize>(
        &self,
        record: Record<'_>,
        mut visit: impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
    ) {
        let len = record.len();
        window::bases::<F, STRANDS>(
            record,
            (len + 1).saturating_sub(self.shortest),
            #[inline(always)]
            |start, flags, tile| {
                // The windows of a tile reach 63 bases.
                if flags | 1 << 63 != u64::MAX {
                    return self.part::<F, STRANDS>(start, len - start, flags, tile, &mut visit);
                }
                // Compilers unroll the loops for a known number of masks, which
                // then take half the time.
                match self.digits.len() {
                    2 => whole::<F, STRANDS, 2>(&self.digits, start, tile, &mut visit),
                    3 => whole::<F, STRANDS, 3>(&self.digits, start, tile, &mut visit),
                    4 => whole::<F, STRANDS, 4>(&self.digits, start, tile, &mut visit),
                    _ => whole::<F, STRANDS, 0>(&self.digits, start, tile, &mut visit),
                }
            },
        );
    }

    /// A tile with a break or near the end of the record, `left` bases from
    /// its first start.
    #[inline(always)]
    fn part<F: Format, const STRANDS: usize>(
        &self,
        start: usize,
        left: usize,
        flags: u64,
        tile: Tile<'_, 1, STRANDS>,
        visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
    ) {
        for j in 0..window::STARTS {
            let mut windows = [0; STRANDS];
            for (strand, window) in windows.iter_mut().enumerate() {
                *window = tile.ahead::<F>(strand, j / 4).window(j % 4);
            }
            // Which of the next 32 bases are missing.
            let breaks = !(flags >> j) as u32;
            if breaks == 0 {
                for (mask, digits) in self.digits.iter().enumerate() {
                    visit(start + j, mask, codes(windows, digits), [true; STRANDS]);
                }
                continue;
            }
            let live = |need: &Need| {
                let mut live = [false; STRANDS];
                for (live, bases) in live.iter_mut().zip(need.bases) {
                    // A mask can skip its last bases, but they must be there.
                    *live = bases & breaks == 0 && j + need.span <= left;
                }
                live
            };
            for (i, needs) in self.needs.chunks(64).enumerate() {
                // Gather first. A branch per mask is hard to predict.
                let mut hits = 0u64;
                for (mask, need) in needs.iter().enumerate() {
                    let any = live(need).iter().fold(false, |any, live| any | live);
                    hits |= u64::from(any) << mask;
                }
                while hits != 0 {
                    let mask = hits.trailing_zeros() as usize;
                    let codes = codes(windows, &self.digits[64 * i + mask]);
                    visit(start + j, 64 * i + mask, codes, live(&needs[mask]));
                    hits &= hits - 1;
                }
            }
        }
    }
}

/// A tile where all masks hit at every start. There are `N` masks, or any
/// number if `N` is zero.
#[inline(always)]
fn whole<F: Format, const STRANDS: usize, const N: usize>(
    digits: &[[u64; 2]],
    start: usize,
    tile: Tile<'_, 1, STRANDS>,
    visit: &mut impl FnMut(usize, usize, [u64; STRANDS], [bool; STRANDS]),
) {
    let digits = if N > 0 { &digits[..N] } else { digits };
    for row in 0..window::STARTS / 4 {
        let mut ahead = [tile.ahead::<F>(0, row); STRANDS];
        for (strand, ahead) in ahead.iter_mut().enumerate().skip(1) {
            *ahead = tile.ahead::<F>(strand, row);
        }
        for i in 0..4 {
            let windows = ahead.map(
                #[inline(always)]
                |ahead| ahead.window(i),
            );
            for (mask, digits) in digits.iter().enumerate() {
                let codes = codes(windows, digits);
                visit(start + 4 * row + i, mask, codes, [true; STRANDS]);
            }
        }
    }
}

#[inline(always)]
fn codes<const STRANDS: usize>(windows: [u64; STRANDS], digits: &[u64; 2]) -> [u64; STRANDS] {
    let mut codes = [0; STRANDS];
    for (strand, code) in codes.iter_mut().enumerate() {
        *code = population_extract_u64(windows[strand], digits[strand]);
    }
    codes
}
