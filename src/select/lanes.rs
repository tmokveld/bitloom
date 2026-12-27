//! The loops over a chunk of windows with eight lanes, and when to take those
//! [without](single).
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
use super::{Shape, single};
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

/// Hashes that are kept for the parts of a k-mer. It has fewer after the first one.
pub(super) const PAST: usize = 32;

/// Addresses this far apart look the same to a load at first.
const PAGE: usize = 4096;

/// Elements in the largest window, once with the leftmost and once with the
/// rightmost position first, and room to move them by a page.
const WINDOW: usize = 2 * MAX_W + PAGE / size_of::<V>();

/// What a step of the lanes costs, in eighths of what a base costs the loop without them.
/// Zero if the lanes always win, as with vectors that fit them.
///
/// Measured on EPYC 7763, 9V45 and 9V74, Xeon 6975P-C and 8573C, Neoverse-N2, Apple M5 and
/// in Node. With a price that is off by two bases some short records take twice as long.
/// With `parts` a base gets dearer by more than a step does. That was measured on the M5 only,
/// with 2 to 14 parts. Elsewhere the prices are those without them.
const fn price(strands: usize, long: bool, rule: u8, parts: bool) -> usize {
    let simd = cfg!(feature = "simd");
    if cfg!(target_feature = "avx2") {
        // Without `simd`, two halves of a k-mer cost more than the one word of the other loop.
        match (WIDE && long, is_whole(rule), strands) {
            (false, _, _) => 0,
            (true, false, 2) => 10,
            (true, false, _) => 9,
            (true, true, 2) => 12,
            (true, true, _) => 11,
        }
    } else if simd && cfg!(target_feature = "simd128") {
        0
    } else if simd && cfg!(target_arch = "aarch64") {
        if parts { 14 } else { 16 }
    } else if cfg!(target_arch = "aarch64") {
        if parts { 16 } else { 24 }
    } else if simd {
        24
    } else if cfg!(target_family = "wasm") {
        40
    } else {
        // SSE2. K-mers above 16 bases take two halves in the lanes, but one word without
        // them. Syncmers need less than minimizers without lanes.
        match (strands, long, rule) {
            (2, true, OPEN) => 56,
            (_, true, OPEN) => 48,
            (_, _, CLOSED | OPEN) | (2, true, _) => 40,
            _ => 32,
        }
    }
}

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

impl<'a> Bases<'a> {
    /// Planes with less than eight bytes are copied to `short`.
    #[inline(always)]
    fn new(view: PackedDnaView<'a>, start: [usize; 8], short: &'a mut [[u8; 8]; 2]) -> Self {
        let (mut payload, mut validity, dp, dv) = view.planes();
        *short = [payload, validity].map(|plane| load::<8>(plane, 0));
        if payload.len() < 8 {
            payload = &short[0];
        }
        if validity.len() < 8 {
            validity = &short[1];
        }
        Self {
            payload,
            validity,
            digits: start.map(|start| dp + 2 * start),
            flags: start.map(|start| dv + start),
        }
    }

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

/// The last hashes, for k-mers that are ranked by their parts.
struct Parts {
    recent: [V; PAST],
    /// From one part to the next.
    every: usize,
    /// From the first part to the last.
    reach: usize,
}

impl Parts {
    #[inline(always)]
    fn new(shape: Shape) -> Self {
        Self {
            recent: [V::ZERO; PAST],
            every: shape.w,
            reach: shape.k - shape.t,
        }
    }

    /// Take the hash of the part that ends at base `i`.
    #[inline(always)]
    fn push(&mut self, i: usize, hash: V) {
        self.recent[i % PAST] = hash;
    }

    /// Take the hash of the last part of the k-mer that ends at base `i`. Returns the
    /// smallest of all its parts, or without `PARTS` the hash itself.
    #[inline(always)]
    fn rank<const PARTS: bool>(&mut self, i: usize, mut hash: V) -> V {
        if PARTS {
            self.push(i, hash);
            let mut back = self.every;
            while back <= self.reach {
                hash = hash.min(self.recent[(i - back) % PAST]);
                back += self.every;
            }
        }
        hash
    }
}

/// All ones where the upper halves are equal.
#[inline(always)]
fn same_hash(a: V, b: V) -> V {
    let gap: V = (a ^ b) >> 16;
    gap.simd_eq(V::ZERO)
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

/// Append each column of `rows` to its own output. `REPEATS` leaves out values that
/// equal the one before, which is in `last` for the first row, and `ZEROS` leaves out
/// zeros. This goes value by value. The vectors have a version of their own.
#[inline(always)]
pub(super) fn append_each<const REPEATS: bool, const ZEROS: bool>(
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
            end += usize::from(!(REPEATS && x == before) && !(ZEROS && x == 0));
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

/// Whether draws are looked for in 32 bits. With AVX2 and without `simd`, compilers cut
/// elements to positions one by one if there is more than one row to keep.
const WIDE: bool = cfg!(all(target_feature = "avx2", not(feature = "simd")));

/// [`settle`] for [`WIDE`], from the leftmost minima and the leads.
#[cold]
#[inline(never)]
fn settle_wide(
    bases: PackedDnaView<'_>,
    first: [usize; 8],
    span: usize,
    left: &[V; 8],
    lead: &[V; 8],
    out: &mut [P],
) {
    let tied = |i: usize| positions(left[i] & lead[i].simd_eq(V::ZERO));
    settle(bases, first, span, &core::array::from_fn(tied), out);
}

/// What a step carries to the next. A step takes one base in each lane, which ends
/// a k-mer and a window.
struct Steps<'a, const STRANDS: usize, const N: usize, const LONG: bool, const BREAKS: bool> {
    bases: Bases<'a>,
    words: Words<STRANDS, LONG>,
    /// One element for the leftmost minimum. If `N` is two, another for the rightmost.
    window: Window<'a, N>,
    position: V,
    /// Flags of the next bases, and how many valid ones there were in a row.
    valid: V,
    run: V,
    k: V,
    /// If `N` is two, half the bases of a window less those that are G or T. Negative
    /// if the leftmost minimum counts. Zero is a draw if a window has an even number.
    lead: V,
}

impl<'a, const STRANDS: usize, const N: usize, const LONG: bool, const BREAKS: bool>
    Steps<'a, STRANDS, N, LONG, BREAKS>
{
    #[inline(always)]
    fn new(bases: Bases<'a>, t: usize, k: usize, window: Window<'a, N>, span: usize) -> Self {
        Self {
            bases,
            words: Words::new(t),
            window,
            position: ONE,
            valid: V::ZERO,
            run: V::ZERO,
            k: fill(k as u32),
            lead: fill((span / 2) as u32),
        }
    }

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
        if N == 2 {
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

    /// Take the first `n` bases.
    #[inline(always)]
    fn skip(&mut self, n: usize) {
        let mut next = V::ZERO;
        for t in 0..n {
            if t % 16 == 0 {
                next = self.load(t);
            }
            self.base(&mut next);
        }
    }

    /// Take a base and add the k-mer that it ends to the window. Returns the element
    /// of the k-mer and the minima. `rank` turns the hash of the last bases into that of
    /// the k-mer.
    // In two functions, compilers missed vectors for one strand with breaks without `simd`.
    #[inline(always)]
    fn kmer(&mut self, bases: &mut V, rank: impl FnOnce(V) -> V) -> (V, [V; N]) {
        let hash = rank(self.base(bases));
        let mut x = POSITION.bitselect(self.position, hash);
        self.position += ONE;
        if BREAKS {
            x &= self.run.max(self.k).simd_eq(self.run);
        }
        let mut element = [x; N];
        if N == 2 {
            element[1] = turn::<BREAKS>(x);
        }
        (x, self.window.push(element))
    }
}

/// Where a stretch starts and which of its positions count.
#[derive(Clone, Copy, Default)]
struct Stretch {
    start: usize,
    from: usize,
    to: usize,
}

/// How many windows each stretch has, and where they start. Those at the end overlap
/// unless there is a multiple of eight.
#[inline(always)]
fn cut(windows: usize) -> (usize, [usize; 8]) {
    let per = windows.div_ceil(8);
    (per, core::array::from_fn(|i| (i * per).min(windows - per)))
}

/// The stretches after the loop, with `n` positions each. One that others cover has none.
#[inline(always)]
fn stretches(per: usize, start: [usize; 8], n: [usize; 8]) -> [Stretch; 8] {
    core::array::from_fn(|i| Stretch {
        start: start[i],
        from: 0,
        to: if i * per - start[i] < per { n[i] } else { 0 },
    })
}

// What a window selects, for the parameter `RULE`.
/// The leftmost of the smallest hashes, of k-mers on one strand.
pub(super) const LEFTMOST: u8 = 0;
/// The leftmost or the rightmost, for canonical k-mers. One of them has the majority,
/// since the window has an odd number of bases.
pub(super) const MAJORITY: u8 = 1;
/// The same with an even number of bases, where a draw is possible.
pub(super) const DRAW: u8 = 2;
/// The window itself, if its first or last hash is the smallest.
pub(super) const CLOSED: u8 = 3;
/// The window itself, if its middle hash is the smallest. There is an odd number.
pub(super) const OPEN: u8 = 4;

/// How closed finds out that the first hash is the smallest: from the hash itself, or from
/// the position of the minimum. The second is faster on Apple M5. With AVX2 and without
/// `simd` it took 1.7 times as long on EPYC 7763 and 9V74 for k-mers above 16 bases.
const FIRST_HASH: bool = cfg!(all(target_feature = "avx2", not(feature = "simd")));

/// Whether what is selected is the window and not one of its k-mers.
pub(super) const fn is_whole(rule: u8) -> bool {
    matches!(rule, CLOSED | OPEN)
}

/// Memory to reuse from chunk to chunk, and what the last one gave.
pub(crate) struct Selector {
    window: Box<[V; WINDOW]>,
    kept: Box<[[u16; ROOM]; 8]>,
    stretches: [Stretch; 8],
    ring: Box<single::Ring>,
    /// Instead of [`price`], for tests that try both loops.
    pub(crate) price: Option<usize>,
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
            price: None,
        }
    }

    /// Select from all windows of `bases`, from one to [`CHUNK`]. `next` is one past
    /// the start that was selected before them, or zero. That does not count again.
    // Not generic, so that these are compiled once and not for every caller.
    #[inline(never)]
    pub(crate) fn forward(&mut self, bases: PackedDnaView<'_>, shape: Shape, next: usize) {
        match (shape.t < shape.k, shape.t > 16) {
            (false, true) => self.select::<1, true, LEFTMOST, false>(bases, shape, next),
            (false, false) => self.select::<1, false, LEFTMOST, false>(bases, shape, next),
            (true, true) => self.select::<1, true, LEFTMOST, true>(bases, shape, next),
            (true, false) => self.select::<1, false, LEFTMOST, true>(bases, shape, next),
        }
    }

    /// The same for canonical k-mers.
    #[inline(never)]
    pub(crate) fn canonical(&mut self, bases: PackedDnaView<'_>, shape: Shape, next: usize) {
        if shape.t < shape.k {
            self.pairs::<true>(bases, shape, next);
        } else {
            self.pairs::<false>(bases, shape, next);
        }
    }

    #[inline(always)]
    fn pairs<const PARTS: bool>(&mut self, bases: PackedDnaView<'_>, shape: Shape, next: usize) {
        // Draws take time to find, so windows without them have a loop of their own.
        match (shape.t > 16, shape.span().is_multiple_of(2)) {
            (true, true) => self.select::<2, true, DRAW, PARTS>(bases, shape, next),
            (true, false) => self.select::<2, true, MAJORITY, PARTS>(bases, shape, next),
            (false, true) => self.select::<2, false, DRAW, PARTS>(bases, shape, next),
            (false, false) => self.select::<2, false, MAJORITY, PARTS>(bases, shape, next),
        }
    }

    /// Select the windows whose first or last k-mer has the smallest hash.
    #[inline(never)]
    pub(crate) fn closed<const STRANDS: usize>(
        &mut self,
        bases: PackedDnaView<'_>,
        shape: Shape,
        next: usize,
    ) {
        if shape.t > 16 {
            self.select::<STRANDS, true, CLOSED, false>(bases, shape, next);
        } else {
            self.select::<STRANDS, false, CLOSED, false>(bases, shape, next);
        }
    }

    /// Select the windows whose middle k-mer has the smallest hash. `w` is odd and at
    /// most 31.
    #[inline(never)]
    pub(crate) fn open<const STRANDS: usize>(
        &mut self,
        bases: PackedDnaView<'_>,
        shape: Shape,
        next: usize,
    ) {
        if shape.t > 16 {
            self.select::<STRANDS, true, OPEN, false>(bases, shape, next);
        } else {
            self.select::<STRANDS, false, OPEN, false>(bases, shape, next);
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

    #[inline(always)]
    fn select<const STRANDS: usize, const LONG: bool, const RULE: u8, const PARTS: bool>(
        &mut self,
        bases: PackedDnaView<'_>,
        shape: Shape,
        mut next: usize,
    ) {
        let unbroken = bases.is_unbroken();
        let windows = bases.len() + 1 - shape.span();
        // The lanes do 16 rows at a time, which matters for short records. Only the prices for
        // `WIDE` were measured with that.
        let mut rows = windows.div_ceil(8);
        if WIDE {
            rows = rows.next_multiple_of(16);
        }
        let steps = rows + shape.span() - 1;
        let price = self
            .price
            .unwrap_or(const { price(STRANDS, LONG, RULE, PARTS) });
        if windows <= PER && price * steps > 8 * bases.len() {
            let (ring, kept) = (&mut *self.ring, &mut self.kept[0]);
            let to = match (is_whole(RULE), unbroken) {
                (false, true) => {
                    single::kmers::<STRANDS, false, RULE, PARTS>(bases, shape, ring, kept)
                }
                (false, false) => {
                    single::kmers::<STRANDS, true, RULE, PARTS>(bases, shape, ring, kept)
                }
                (true, true) => single::windows::<STRANDS, false, RULE>(bases, shape, ring, kept),
                (true, false) => single::windows::<STRANDS, true, RULE>(bases, shape, ring, kept),
            };
            self.stretches = [Stretch::default(); 8];
            self.stretches[0].to = to;
        } else {
            // The loop has a stack frame of its own below this one.
            let here = 0u8;
            let address = &raw const here as usize;
            match (is_whole(RULE), unbroken) {
                (false, true) => {
                    self.kmers::<STRANDS, LONG, false, RULE, PARTS>(bases, shape, address)
                }
                (false, false) => {
                    self.kmers::<STRANDS, LONG, true, RULE, PARTS>(bases, shape, address)
                }
                (true, true) => self.windows::<STRANDS, LONG, false, RULE>(bases, shape, address),
                (true, false) => self.windows::<STRANDS, LONG, true, RULE>(bases, shape, address),
            }
        }
        // A stretch has no repetitions, but can start with what another has.
        for (x, kept) in self.stretches.iter_mut().zip(self.kept.iter()) {
            // Positions count from one.
            let end = |position: &u16| x.start + usize::from(*position);
            let kept = &kept[..x.to];
            x.from = if matches!(RULE, MAJORITY | DRAW) {
                usize::from(kept.first().is_some_and(|x| end(x) == next))
            } else {
                // Neither leftmost minima nor windows ever go back.
                kept.iter().take_while(|x| end(x) <= next).count()
            };
            if let Some(last) = kept[x.from..].last() {
                next = end(last);
            }
        }
    }

    /// Keep the k-mers that windows select, without consecutive repetitions.
    #[inline(never)]
    fn kmers<
        const STRANDS: usize,
        const LONG: bool,
        const BREAKS: bool,
        const RULE: u8,
        const PARTS: bool,
    >(
        &mut self,
        view: PackedDnaView<'_>,
        shape: Shape,
        address: usize,
    ) {
        let (Shape { t, k, w }, span) = (shape, shape.span());
        let windows = view.len() + 1 - span;
        assert!((1..=CHUNK).contains(&windows) && w <= MAX_W);
        let (per, start) = cut(windows);
        let mut short = [[0; 8]; 2];
        let bases = Bases::new(view, start, &mut short);
        let window = Window::new(&mut self.window, address, w);
        let mut steps = Steps::<STRANDS, STRANDS, LONG, BREAKS>::new(bases, t, k, window, span);

        let mut parts = Parts::new(shape);

        // Everything before the first complete window. Without `simd` in one loop, because
        // compilers can miss vectors in two. With it, two make the main loop better on SSE2.
        let first = if cfg!(feature = "simd") { t - 1 } else { 0 };
        steps.skip(first);
        let mut next = V::ZERO;
        for i in first..span - 1 {
            if (i - first) % 16 == 0 {
                next = steps.load(i);
            }
            if i + 1 < k {
                let hash = steps.base(&mut next);
                if PARTS {
                    parts.push(i, hash);
                }
            } else {
                steps.kmer(&mut next, |hash| parts.rank::<PARTS>(i, hash));
            }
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
                // The same and the chosen ones for `WIDE`.
                let [mut lefts, mut leads, mut choices] = [[V::ZERO; 8]; 3];
                for i in 0..8 {
                    let end = span - 1 + done + i;
                    let (_, least) = steps.kmer(&mut next, |hash| parts.rank::<PARTS>(end, hash));
                    let mut chosen = least[0];
                    if STRANDS == 2 {
                        let leftmost: V = V::ZERO - (steps.lead >> 31);
                        chosen = leftmost.bitselect(chosen, turn_back::<BREAKS>(least[1]));
                        if RULE == DRAW && WIDE {
                            (lefts[i], leads[i], choices[i]) = (least[0], steps.lead, chosen);
                        } else if RULE == DRAW {
                            left[i] = positions(least[0]);
                            lead[i] = positions(steps.lead);
                        }
                        steps.lead += leaves >> 31;
                        leaves <<= 2;
                    }
                    out[i] = positions(chosen);
                }
                if done < per {
                    if RULE == DRAW && WIDE {
                        let mut any = V::ZERO;
                        for i in 0..8 {
                            // The upper half of a rightmost minimum has no meaning.
                            let same = ((lefts[i] ^ choices[i]) & POSITION).simd_eq(V::ZERO);
                            any |= leads[i].simd_eq(V::ZERO) & !same;
                        }
                        if any.to_array().iter().fold(0, |any, x| any | x) != 0 {
                            let (rows, first) = ((per - done).min(8), start.map(|x| x + done));
                            settle_wide(view, first, span, &lefts, &leads, &mut out[..rows]);
                        }
                    } else if RULE == DRAW {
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
                    append_columns::<true, BREAKS>(last, out, &mut self.kept, &mut n);
                    last = out[7];
                }
                done += 8;
            }
        }
        self.stretches = stretches(per, start, n);
    }

    /// Keep the windows with the smallest hash in a certain place.
    #[inline(never)]
    fn windows<const STRANDS: usize, const LONG: bool, const BREAKS: bool, const RULE: u8>(
        &mut self,
        view: PackedDnaView<'_>,
        shape: Shape,
        address: usize,
    ) {
        let (Shape { k, w, .. }, span) = (shape, shape.span());
        let windows = view.len() + 1 - span;
        assert!((1..=CHUNK).contains(&windows) && w <= 32);
        let (per, starts) = cut(windows);
        let mut short = [[0; 8]; 2];
        let bases = Bases::new(view, starts, &mut short);
        let window = Window::new(&mut self.window, address, w);
        let mut steps = Steps::<STRANDS, 1, LONG, BREAKS>::new(bases, k, k, window, span);
        // The last elements. A window needs its middle one for open and can need its first
        // for closed.
        let mut recent = [V::ZERO; 32];
        let back = if RULE == OPEN { w / 2 } else { w - 1 };
        // The window, with one for the first.
        let mut start = ONE;

        // Everything before the first complete window. Without `simd` a condition as in the
        // other loop can cost vectors too. So this also takes k-mers that are not whole,
        // with positions up to zero. They leave the window before it is complete.
        let first = if cfg!(feature = "simd") { k - 1 } else { 0 };
        steps.skip(first);
        steps.position = fill((first as u32 + 2).wrapping_sub(k as u32));
        let mut next = V::ZERO;
        for t in first..span - 1 {
            if (t - first) % 16 == 0 {
                next = steps.load(t);
            }
            let (x, _) = steps.kmer(&mut next, |hash| hash);
            recent[t % 32] = x;
        }

        let mut n = [0; 8];
        let mut done = 0;
        while done < per {
            let mut next = steps.load(span - 1 + done);
            for _ in 0..2 {
                let mut out = [P::ZERO; 8];
                for (i, out) in out.iter_mut().enumerate() {
                    let (x, [least]) = steps.kmer(&mut next, |hash| hash);
                    let t = span - 1 + done + i;
                    let hit = if RULE == OPEN || FIRST_HASH {
                        // Compilers can miss vectors if the element is stored first.
                        let hit = same_hash(recent[(t - back) % 32], least);
                        recent[t % 32] = x;
                        hit
                    } else {
                        (least & POSITION).simd_eq(start)
                    };
                    let mut hit = if RULE == CLOSED {
                        hit | same_hash(x, least)
                    } else {
                        hit
                    };
                    if BREAKS {
                        // After a break the minimum is zero, and that can be a hash as well.
                        hit &= !least.simd_eq(V::ZERO);
                    }
                    *out = positions(start & hit);
                    start += ONE;
                }
                if done < per {
                    if per - done < 8 {
                        // There are no windows past the last one.
                        out[per - done..].fill(P::ZERO);
                    }
                    // Zeros stand for windows that are not kept. The others differ.
                    append_columns::<false, true>(P::ZERO, out, &mut self.kept, &mut n);
                }
                done += 8;
            }
        }
        self.stretches = stretches(per, starts, n);
    }
}
