//! The loop over a chunk of windows, and when to take the [other](single).
//!
//! The windows are cut into eight stretches that advance together, one base per
//! step. An element is a hash in the upper and a position in the lower 16 bits, so
//! that an unsigned minimum prefers the smaller hash and then the leftmost
//! position. Positions count from one at the start of a stretch. Zero is smaller
//! than every element. It stands for a k-mer with a break, and the minimum carries
//! it to every window that touches it.

#[cfg(not(feature = "simd"))]
use super::portable::{P, V, append_columns, positions, splat};
#[cfg(feature = "simd")]
use super::simd::{P, V, append_columns, positions, splat};
use super::single;
use crate::dna::PackedDnaView;
use crate::window::load;

/// Largest window.
pub(crate) const MAX_W: usize = 256;

/// Most windows of a stretch. Keeps positions within 16 bits.
pub(crate) const PER: usize = 4096;

/// Most windows of a chunk.
pub(crate) const CHUNK: usize = 8 * PER;

/// Positions of a stretch, with room for a whole vector after the last.
pub(super) const ROOM: usize = PER + 16;

/// Addresses this far apart look the same to a load at first.
const PAGE: usize = 4096;

/// Elements in the largest window, once with the leftmost and once with the
/// rightmost position first, and room to move them by a page.
const WINDOW: usize = 2 * MAX_W + PAGE / size_of::<V>();

/// What a step of the lanes costs, in bases of the loop without them. Vectors that
/// fit the lanes make both cost about the same, so that the lanes always win.
///
/// Measured on EPYC 7763, Xeon 6975P-C, Neoverse-N2, Apple M5 and in Node. With a price
/// that is off by two some short records take twice as long.
const PRICE: usize =
    if cfg!(target_feature = "avx2") || cfg!(all(feature = "simd", target_feature = "simd128")) {
        1
    } else if cfg!(all(feature = "simd", target_arch = "aarch64")) {
        2
    } else if cfg!(any(feature = "simd", target_arch = "aarch64")) {
        3
    } else if cfg!(target_family = "wasm") {
        5
    } else {
        4
    };

const ONE: V = splat(1);
const MOST: V = splat(u32::MAX);
/// The bits of an element that hold its position.
const POSITION: V = splat(0xffff);

/// Eight equal lanes for a value that is not a constant.
#[inline(always)]
fn fill(x: u32) -> V {
    // Without this, compilers for macOS call `memset_pattern16`.
    let x = core::hint::black_box(x);
    V::from_array([x, x, x, x, x, x, x, x])
}

// Of the hash that orders k-mers. The module documentation defines it.
pub(super) const FLIP: u32 = 0x5bd1_e995;
pub(super) const LOW: u32 = 0x9e37_79b1;
pub(super) const HIGH: u32 = 0x85eb_ca77;

#[inline(always)]
fn hash(low: V, high: V) -> V {
    (((low ^ const { splat(FLIP) }) * const { splat(LOW) }) ^ high) * const { splat(HIGH) }
}

/// Whether the leftmost of equal k-mers counts in a window with as many G and T as
/// A and C: unless it comes after its reverse complement in alphabetical order. That
/// is the opposite on the other strand, if the two differ at all.
#[cold]
#[inline(never)]
pub(super) fn is_left(bases: PackedDnaView<'_>, start: usize, span: usize) -> bool {
    // A base that differs has a partner in the other half that does too.
    let half = span / 2;
    let mut i = 0;
    while i < half {
        let n = (half - i).min(32);
        let ahead = bases.word(start + i, n).bits();
        let opposite = bases.word(start + span - i - n, n).reverse_complement();
        if ahead != opposite.bits() {
            return ahead < opposite.bits();
        }
        i += n;
    }
    true
}

/// The words of a k-mer on one or two strands, in halves. Without `LONG` k is at
/// most 16 and the upper halves are zero.
#[derive(Clone, Copy)]
struct Words<const STRANDS: usize, const LONG: bool> {
    /// Low and high half. Digits of bases that have left remain above the word.
    forward: [V; 2],
    reverse: [V; 2],
    /// For the half with the first base.
    mask: V,
    /// Unused bits of that half.
    spare: u32,
}

impl<const STRANDS: usize, const LONG: bool> Words<STRANDS, LONG> {
    #[inline(always)]
    fn new(k: usize) -> Self {
        let spare = if LONG { 64 } else { 32 } - 2 * k as u32;
        Self {
            forward: [V::ZERO; 2],
            reverse: [V::ZERO; 2],
            mask: fill(u32::MAX >> spare),
            spare,
        }
    }

    /// Append the base in the top two bits of each lane and return the hash.
    #[inline(always)]
    fn push(&mut self, base: V) -> V {
        const TOP: V = splat(3 << 30);
        let [low, high] = &mut self.forward;
        if LONG {
            *high = (*high << 2) | (*low >> 30);
        }
        *low = (*low << 2) | (base >> 30);
        let [mut lower, mut upper] = if LONG {
            [*low, *high & self.mask]
        } else {
            [*low & self.mask, V::ZERO]
        };
        if STRANDS == 2 {
            let complement = (!base & TOP) >> self.spare;
            let [low, high] = &mut self.reverse;
            if LONG {
                *low = (*low >> 2) | (*high << 30);
                *high = (*high >> 2) | complement;
                upper = upper.min(*high);
            } else {
                *low = (*low >> 2) | complement;
            }
            lower = lower.min(*low);
        }
        hash(lower, upper)
    }
}

/// The bases of eight stretches. Both planes have at least eight bytes.
#[derive(Clone, Copy)]
struct Bases<'a> {
    payload: &'a [u8],
    validity: &'a [u8],
    /// The bits of the first base of each stretch in both planes.
    digits: [usize; 8],
    flags: [usize; 8],
}

/// Eight bytes with the one that holds `bit`, and how many bits come before it.
#[inline(always)]
fn eight(plane: &[u8], bit: usize) -> ([u8; 8], usize) {
    // Near the end these are the last eight. A copy of the rest would be a call,
    // around which the loop has to save its vectors.
    let start = (bit / 8).min(plane.len() - 8);
    (*plane[start..].first_chunk().unwrap(), bit - 8 * start)
}

impl Bases<'_> {
    /// The 16 bases from step `t` on, the first in the high bits. There must be one.
    /// Those past the end have any digit.
    #[inline(always)]
    fn sixteen(&self, t: usize) -> V {
        let mut out = [0; 8];
        let mut i = 0;
        while i < 8 {
            let (bytes, before) = eight(self.payload, self.digits[i] + 2 * t);
            out[i] = (u64::from_be_bytes(bytes) << before >> 32) as u32;
            i += 1;
        }
        V::from_array(out)
    }

    /// Whether each of them is valid, the first in the low bit.
    #[inline(always)]
    fn valid(&self, t: usize) -> V {
        let mut out = [0; 8];
        let mut i = 0;
        while i < 8 {
            let (bytes, before) = eight(self.validity, self.flags[i] + t);
            out[i] = (u64::from_le_bytes(bytes) >> before) as u32;
            i += 1;
        }
        V::from_array(out)
    }
}

/// The minimum of the last `w` elements in each lane: minima from every element to
/// the end of its group of `w`, and a running minimum over the group after it. `N`
/// kinds of elements go through together.
struct Window<'a, const N: usize> {
    ring: &'a mut [[V; N]],
    at: usize,
    least: [V; N],
}

#[inline(always)]
fn min<const N: usize>(mut a: [V; N], b: [V; N]) -> [V; N] {
    let mut i = 0;
    while i < N {
        a[i] = a[i].min(b[i]);
        i += 1;
    }
    a
}

impl<'a, const N: usize> Window<'a, N> {
    /// Uses the part of `memory` that starts above `address`, modulo [`PAGE`].
    ///
    /// A load can wait for an earlier store to another address with the same low
    /// bits. The loop keeps many values on the stack, so this memory should not
    /// share those bits with its stack frame, which lies below `address`.
    #[inline(always)]
    fn new(memory: &'a mut [V; WINDOW], address: usize, w: usize) -> Self {
        let skipped = address.wrapping_sub(memory.as_ptr() as usize) % PAGE;
        let memory = &mut memory[skipped.div_ceil(size_of::<V>())..];
        Self {
            ring: &mut memory.as_chunks_mut().0[..w],
            at: 0,
            least: [MOST; N],
        }
    }

    /// The result has no meaning before `w` elements are there.
    #[inline(always)]
    fn push(&mut self, x: [V; N]) -> [V; N] {
        self.ring[self.at] = x;
        self.least = min(self.least, x);
        self.at += 1;
        if self.at == self.ring.len() {
            let mut least = [MOST; N];
            for x in self.ring.iter_mut().rev() {
                least = min(least, *x);
                *x = least;
            }
            self.at = 0;
            self.least = [MOST; N];
        }
        min(self.least, self.ring[self.at])
    }
}

/// The element that prefers the rightmost position. Zero remains zero, so the
/// position is negated with `BREAKS` and not only complemented.
#[inline(always)]
fn turn<const BREAKS: bool>(x: V) -> V {
    if BREAKS {
        ((x ^ POSITION) + ONE) & !x.simd_eq(V::ZERO)
    } else {
        x ^ POSITION
    }
}

/// The position in the low half of an element from [`turn`].
#[inline(always)]
fn turn_back<const BREAKS: bool>(x: V) -> V {
    if BREAKS { V::ZERO - x } else { !x }
}

/// Append each column of `rows` to its own output, without values that equal the
/// one before. That of the first row is in `last`. With `BREAKS` zeros are left
/// out too. This goes value by value. The vectors have a version of their own.
#[inline(always)]
pub(super) fn append_each<const BREAKS: bool>(
    last: [u16; 8],
    rows: [[u16; 8]; 8],
    out: &mut [[u16; ROOM]; 8],
    n: &mut [usize; 8],
) {
    for lane in 0..8 {
        let mut before = last[lane];
        let mut end = n[lane];
        for row in &rows {
            let x = row[lane];
            out[lane][end] = x;
            end += usize::from(x != before && !(BREAKS && x == 0));
            before = x;
        }
        n[lane] = end;
    }
}

/// Replace the rightmost by the leftmost minima, which `tied` has if they differ in a
/// draw, where those count. The windows of the first row start at `first`.
#[cold]
#[inline(never)]
fn settle(bases: PackedDnaView<'_>, first: [usize; 8], span: usize, tied: &[P; 8], out: &mut [P]) {
    for (row, (out, tied)) in out.iter_mut().zip(tied).enumerate() {
        let (mut x, tied) = (out.to_array(), tied.to_array());
        for lane in 0..8 {
            if tied[lane] != 0 && is_left(bases, first[lane] + row, span) {
                x[lane] = tied[lane];
            }
        }
        *out = P::from_array(x);
    }
}

/// What a step carries to the next. A step takes one base in each lane, which ends
/// a k-mer and a window.
struct Steps<'a, const STRANDS: usize, const LONG: bool, const BREAKS: bool> {
    bases: Bases<'a>,
    words: Words<STRANDS, LONG>,
    /// One element for the leftmost minimum, a second for the rightmost.
    window: Window<'a, STRANDS>,
    position: V,
    /// Flags of the next bases, and how many valid ones there were in a row.
    valid: V,
    run: V,
    k: V,
    /// Half the bases of a window less those that are G or T. Negative if the
    /// leftmost minimum counts. Zero is a draw if a window has an even number.
    lead: V,
}

impl<const STRANDS: usize, const LONG: bool, const BREAKS: bool> Steps<'_, STRANDS, LONG, BREAKS> {
    /// The bases of 16 steps from step `t` on.
    #[inline(always)]
    fn load(&mut self, t: usize) -> V {
        if BREAKS {
            self.valid = self.bases.valid(t);
        }
        self.bases.sixteen(t)
    }

    /// Take the first of `bases`. Returns the hash of the k-mer that it ends.
    #[inline(always)]
    fn base(&mut self, bases: &mut V) -> V {
        if STRANDS == 2 {
            // The upper bit of a digit is set in G and T.
            self.lead -= *bases >> 31;
        }
        let hash = self.words.push(*bases);
        *bases <<= 2;
        if BREAKS {
            let valid = V::ZERO - (self.valid & ONE);
            self.valid >>= 1;
            self.run = (self.run + ONE) & valid;
        }
        hash
    }

    /// The same, and add the k-mer to the window. Returns its minima.
    #[inline(always)]
    fn kmer(&mut self, bases: &mut V) -> [V; STRANDS] {
        let hash = self.base(bases);
        let mut x = POSITION.bitselect(self.position, hash);
        self.position += ONE;
        if BREAKS {
            x &= self.run.max(self.k).simd_eq(self.run);
        }
        let mut element = [x; STRANDS];
        if STRANDS == 2 {
            element[1] = turn::<BREAKS>(x);
        }
        self.window.push(element)
    }
}

/// Where a stretch starts and which of its positions count.
#[derive(Clone, Copy, Default)]
struct Stretch {
    start: usize,
    from: usize,
    to: usize,
}

/// Memory to reuse from chunk to chunk, and what the last one gave.
pub(crate) struct Selector {
    window: Box<[V; WINDOW]>,
    kept: Box<[[u16; ROOM]; 8]>,
    stretches: [Stretch; 8],
    ring: Box<single::Ring>,
    /// [`PRICE`], which tests change to try both loops.
    pub(crate) price: usize,
}

impl Selector {
    pub(super) fn new() -> Self {
        // Made from vectors, so that they never are on the stack.
        let window = vec![V::ZERO; WINDOW].into_boxed_slice().try_into();
        let kept = vec![[0; ROOM]; 8].into_boxed_slice().try_into();
        Self {
            window: window.expect("the lengths are equal"),
            kept: kept.expect("the lengths are equal"),
            stretches: [Stretch::default(); 8],
            ring: Box::new([[0; 2]; MAX_W]),
            price: PRICE,
        }
    }

    /// Select from all windows of `bases`, from one to [`CHUNK`]. `next` is one past
    /// the start that was selected before them, or zero. That does not count again.
    // Not generic, so that these are compiled once and not for every caller.
    #[inline(never)]
    pub(crate) fn forward(&mut self, bases: PackedDnaView<'_>, k: usize, w: usize, next: usize) {
        if k > 16 {
            self.select::<1, true, false>(bases, k, w, next);
        } else {
            self.select::<1, false, false>(bases, k, w, next);
        }
    }

    /// The same for canonical k-mers.
    #[inline(never)]
    pub(crate) fn canonical(&mut self, bases: PackedDnaView<'_>, k: usize, w: usize, next: usize) {
        // Draws take time to find, so windows without them have a loop of their own.
        match (k > 16, (k + w) % 2 == 1) {
            (true, true) => self.select::<2, true, true>(bases, k, w, next),
            (true, false) => self.select::<2, true, false>(bases, k, w, next),
            (false, true) => self.select::<2, false, true>(bases, k, w, next),
            (false, false) => self.select::<2, false, false>(bases, k, w, next),
        }
    }

    /// The selected starts in the order of their windows, as slices of offsets to
    /// the first value.
    #[inline(always)]
    pub(super) fn starts(&self) -> impl Iterator<Item = (usize, &[u16])> {
        let stretches = self.stretches.iter().zip(self.kept.iter());
        // Positions count from one.
        stretches.map(|(x, kept)| (x.start.wrapping_sub(1), &kept[x.from..x.to]))
    }

    /// `EVEN` is for two strands and windows with an even number of bases.
    #[inline(always)]
    fn select<const STRANDS: usize, const LONG: bool, const EVEN: bool>(
        &mut self,
        bases: PackedDnaView<'_>,
        k: usize,
        w: usize,
        mut next: usize,
    ) {
        let unbroken = bases.is_unbroken();
        let windows = bases.len() + 2 - k - w;
        let steps = windows.div_ceil(8) + k + w - 2;
        if windows <= PER && self.price * steps > bases.len() {
            let (ring, kept) = (&mut *self.ring, &mut self.kept[0]);
            let to = if unbroken {
                single::select::<STRANDS, false, EVEN>(bases, k, w, ring, kept)
            } else {
                single::select::<STRANDS, true, EVEN>(bases, k, w, ring, kept)
            };
            self.stretches = [Stretch::default(); 8];
            self.stretches[0].to = to;
        } else {
            // The loop has a stack frame of its own below this one.
            let here = 0u8;
            let address = &raw const here as usize;
            if unbroken {
                self.lanes::<STRANDS, LONG, false, EVEN>(bases, k, w, address);
            } else {
                self.lanes::<STRANDS, LONG, true, EVEN>(bases, k, w, address);
            }
        }
        // A stretch has no repetitions, but can start with what another has.
        for (x, kept) in self.stretches.iter_mut().zip(self.kept.iter()) {
            // Positions count from one.
            let end = |position: &u16| x.start + usize::from(*position);
            let kept = &kept[..x.to];
            x.from = if STRANDS == 2 {
                usize::from(kept.first().is_some_and(|x| end(x) == next))
            } else {
                // Leftmost minima never go back.
                kept.iter().take_while(|x| end(x) <= next).count()
            };
            if let Some(last) = kept[x.from..].last() {
                next = end(last);
            }
        }
    }

    #[inline(never)]
    fn lanes<const STRANDS: usize, const LONG: bool, const BREAKS: bool, const EVEN: bool>(
        &mut self,
        view: PackedDnaView<'_>,
        k: usize,
        w: usize,
        address: usize,
    ) {
        let span = k + w - 1;
        let windows = view.len() + 1 - span;
        assert!((1..=CHUNK).contains(&windows) && w <= MAX_W);
        // Stretches at the end overlap unless there is a multiple of eight.
        let per = windows.div_ceil(8);
        let start: [usize; 8] = core::array::from_fn(|i| (i * per).min(windows - per));
        let (mut payload, mut validity, dp, dv) = view.planes();
        let short = [payload, validity].map(|plane| load::<8>(plane, 0));
        if payload.len() < 8 {
            payload = &short[0];
        }
        if validity.len() < 8 {
            validity = &short[1];
        }
        let bases = Bases {
            payload,
            validity,
            digits: start.map(|start| dp + 2 * start),
            flags: start.map(|start| dv + start),
        };
        let mut steps = Steps::<STRANDS, LONG, BREAKS> {
            bases,
            words: Words::new(k),
            window: Window::new(&mut self.window, address, w),
            position: ONE,
            valid: V::ZERO,
            run: V::ZERO,
            k: fill(k as u32),
            lead: fill((span / 2) as u32),
        };

        // Everything before the first complete window.
        let mut next = V::ZERO;
        for t in 0..k - 1 {
            if t % 16 == 0 {
                next = steps.load(t);
            }
            steps.base(&mut next);
        }
        for t in 0..w - 1 {
            if t % 16 == 0 {
                next = steps.load(k - 1 + t);
            }
            steps.kmer(&mut next);
        }

        let mut n = [0; 8];
        let mut last = P::ZERO;
        let mut done = 0;
        while done < per {
            let mut next = steps.load(span - 1 + done);
            // The first base of each window.
            let mut leaves = V::ZERO;
            if STRANDS == 2 {
                leaves = bases.sixteen(done);
            }
            for _ in 0..2 {
                let mut out = [P::ZERO; 8];
                // In windows with an even number of bases also the leftmost minima, and
                // what decides between the two.
                let (mut left, mut lead) = ([P::ZERO; 8], [P::ZERO; 8]);
                for i in 0..8 {
                    let least = steps.kmer(&mut next);
                    let mut chosen = least[0];
                    if STRANDS == 2 {
                        let leftmost: V = V::ZERO - (steps.lead >> 31);
                        chosen = leftmost.bitselect(chosen, turn_back::<BREAKS>(least[1]));
                        if EVEN {
                            left[i] = positions(least[0]);
                            lead[i] = positions(steps.lead);
                        }
                        steps.lead += leaves >> 31;
                        leaves <<= 2;
                    }
                    out[i] = positions(chosen);
                }
                if done < per {
                    if EVEN {
                        // A draw only matters if the two differ.
                        let mut any = P::ZERO;
                        let mut tied = [P::ZERO; 8];
                        for i in 0..8 {
                            tied[i] = lead[i].simd_eq(P::ZERO) & !left[i].simd_eq(out[i]);
                            any |= tied[i];
                        }
                        if any.any() {
                            let rows = (per - done).min(8);
                            for i in 0..8 {
                                tied[i] &= left[i];
                            }
                            settle(view, start.map(|x| x + done), span, &tied, &mut out[..rows]);
                        }
                    }
                    if STRANDS == 2 && done == 0 {
                        // Windows that the stretch before has too go with the
                        // repetitions. These are fewer than eight or all. Those of
                        // one strand need no care, since their starts increase.
                        let mut rows = out.map(|x| x.to_array());
                        for lane in 0..8 {
                            let shared = lane * per - start[lane];
                            if shared < 8 {
                                let x = rows[shared][lane];
                                rows[..shared].iter_mut().for_each(|row| row[lane] = x);
                            }
                        }
                        out = rows.map(P::from_array);
                    }
                    if per - done < 8 {
                        // Windows past the last one repeat it.
                        let end = out[per - done - 1];
                        out[per - done..].fill(end);
                    }
                    append_columns::<BREAKS>(last, out, &mut self.kept, &mut n);
                    last = out[7];
                }
                done += 8;
            }
        }
        for (i, x) in self.stretches.iter_mut().enumerate() {
            let shared = i * per - start[i];
            let to = if shared < per { n[i] } else { 0 };
            *x = Stretch {
                start: start[i],
                from: 0,
                to,
            };
        }
    }
}
