//! Collects seeds and sorts them, in little memory.
//!
//! Whenever `CHUNK` seeds have come, they are packed into buckets by the top bits of their
//! codes. The bucket implies these bits, so they are left out. Buckets are sorted one at a
//! time, and each is freed as soon as its seeds are in the index. So most of the seeds are
//! gone when the index takes the most memory.

use super::low;
use core::mem;

/// A key, scrambled, and its place with the strand in the low two bits.
pub(super) type Seed = (u64, u64);

/// Seeds that are packed together. An index with fewer never packs any.
pub(super) const CHUNK: usize = 1 << 18;

/// Seeds that are sorted together, at most on average.
const PART: usize = 1 << 8;

/// Bits of a code that choose its bucket. A shorter code has one for each value.
const TOP: u32 = 8;

/// Bits of a place and a strand.
const PLACE: u32 = 34;

/// Bytes in the first block of a bucket. Each further one is as long as those before it
/// together, up to `BLOCK`.
const FIRST: usize = 1 << 14;

/// Bytes in the longest blocks. They are this long because macOS keeps the memory of smaller
/// ones when they are freed. glibc can do so too, if the program has freed longer ones before.
pub(super) const BLOCK: usize = 1 << 22;

/// Seeds as they come.
pub(super) struct Seeds {
    packing: Packing,
    buckets: Vec<Bucket>,
    /// The last ones, up to `CHUNK`.
    recent: Vec<Seed>,
}

impl Seeds {
    /// For codes of `bits` bits.
    pub(super) fn new(bits: u32) -> Self {
        Self {
            packing: Packing::new(bits),
            buckets: Vec::new(),
            recent: Vec::new(),
        }
    }

    #[inline]
    pub(super) fn push(&mut self, seed: Seed) {
        if self.recent.len() == CHUNK {
            self.pack();
        }
        self.recent.push(seed);
    }

    #[inline(never)]
    pub(super) fn pack(&mut self) {
        let packing = self.packing;
        let buckets = 1 << (packing.bits - packing.rest);
        self.buckets.resize_with(buckets, Bucket::default);
        for &seed in &self.recent {
            self.buckets[(seed.0 >> packing.rest) as usize].push(packing, seed);
        }
        self.recent.clear();
    }

    /// Sort by code, and visit the seeds of each key together. Seeds with equal codes stay in
    /// the order in which they came.
    pub(super) fn sort(mut self, mut visit: impl FnMut(&[Seed])) -> Sorted {
        let packing = self.packing;
        let mut sorted = Vec::new();
        if self.buckets.is_empty() {
            sort(&self.recent[..], packing.bits, &mut sorted);
            visit_keys(&sorted, visit);
            self.recent = sorted;
        } else {
            self.pack();
            self.recent = Vec::new();
            for (top, bucket) in self.buckets.iter_mut().enumerate() {
                sort(&bucket.unpack(packing, top), packing.rest, &mut sorted);
                visit_keys(&sorted, &mut visit);
                bucket.replace(packing, &sorted);
            }
        }
        Sorted(self)
    }
}

/// Seeds in the order of their codes.
pub(super) struct Sorted(Seeds);

impl Sorted {
    /// Visit every code once.
    pub(super) fn for_each_code(&self, mut visit: impl FnMut(u64)) {
        let mut last = None;
        let mut visit = |(code, _)| {
            if last != Some(code) {
                last = Some(code);
                visit(code);
            }
        };
        self.0.recent[..].for_each(&mut visit);
        for (top, bucket) in self.0.buckets.iter().enumerate() {
            bucket.unpack(self.0.packing, top).for_each(&mut visit);
        }
    }

    /// Visit the seeds of each key together. Every bucket is freed before its seeds are
    /// visited.
    pub(super) fn into_each_key(self, mut visit: impl FnMut(&[Seed])) {
        visit_keys(&self.0.recent, &mut visit);
        let mut seeds = Vec::new();
        for (top, bucket) in self.0.buckets.into_iter().enumerate() {
            seeds.resize(bucket.len, (0, 0));
            let mut free = seeds.iter_mut();
            bucket.unpack(self.0.packing, top).for_each(|seed| {
                // `extend` would be slower, since it cannot know how many come.
                if let Some(to) = free.next() {
                    *to = seed;
                }
            });
            drop(bucket);
            visit_keys(&seeds, &mut visit);
        }
    }
}

fn visit_keys(seeds: &[Seed], visit: impl FnMut(&[Seed])) {
    seeds.chunk_by(|a, b| a.0 == b.0).for_each(visit);
}

/// Write seeds to `sorted` in the order of their codes, which differ only in the low `bits`
/// bits.
fn sort(seeds: &(impl Each + ?Sized), bits: u32, sorted: &mut Vec<Seed>) {
    let len = seeds.len();
    let split = len.div_ceil(PART).next_power_of_two().ilog2().min(bits);
    // A shift by all 64 bits does nothing. Then there is only one part, and no bit is kept.
    let part = |code: u64| code.wrapping_shr(bits - split) as usize & ((1 << split) - 1);
    let mut ends = vec![0; (1 << split) + 1];
    seeds.for_each(|seed| ends[part(seed.0) + 1] += 1);
    for i in 0..1 << split {
        ends[i + 1] += ends[i];
    }
    // `ends[i]` goes from the begin of part i to its end, the begin of the next.
    sorted.resize(len, (0, 0));
    seeds.for_each(|seed| {
        let end = &mut ends[part(seed.0)];
        sorted[*end] = seed;
        *end += 1;
    });
    let mut begin = 0;
    for &end in &ends[..1 << split] {
        sorted[begin..end].sort_by_key(|seed| seed.0);
        begin = end;
    }
}

/// Seeds that can be visited again and again.
trait Each {
    fn len(&self) -> usize;
    fn for_each(&self, visit: impl FnMut(Seed));
}

impl Each for [Seed] {
    fn len(&self) -> usize {
        self.len()
    }

    #[inline(always)]
    fn for_each(&self, visit: impl FnMut(Seed)) {
        self.iter().copied().for_each(visit);
    }
}

/// How a seed is packed: from the low end the place and strand, then the bits of its code
/// that the bucket does not imply. Only the lower `bytes` count, the next seed follows them.
#[derive(Clone, Copy)]
struct Packing {
    /// Bits of a code.
    bits: u32,
    /// Bits of a code that are packed.
    rest: u32,
    bytes: usize,
}

type Packed = [u8; size_of::<u128>()];

impl Packing {
    fn new(bits: u32) -> Self {
        let rest = bits.saturating_sub(TOP);
        let bytes = (rest + PLACE).div_ceil(8) as usize;
        Self { bits, rest, bytes }
    }

    /// The bits that the bucket implies are above the others, where `unpack` leaves them out.
    /// A place with more bits spoils the seed. `finish` gives an error then.
    #[inline(always)]
    fn pack((code, place): Seed) -> Packed {
        (u128::from(code) << PLACE | u128::from(place)).to_le_bytes()
    }

    /// The seed without the bits that the bucket implies.
    #[inline(always)]
    fn unpack(self, packed: Packed) -> Seed {
        let packed = u128::from_le_bytes(packed);
        let rest = (packed >> PLACE) as u64 & ((1 << self.rest) - 1);
        (rest, packed as u64 & low(PLACE))
    }

    /// Where the seeds of a full block end.
    #[inline(always)]
    fn end(block: &[u8]) -> usize {
        block.len() - size_of::<Packed>() + 1
    }
}

/// Packed seeds whose codes have the same top bits.
#[derive(Default)]
struct Bucket {
    full: Vec<Vec<u8>>,
    /// The last block, or nothing.
    last: Vec<u8>,
    /// Where the next seed goes in `last`, if it still fits.
    at: usize,
    len: usize,
}

impl Bucket {
    #[inline(always)]
    fn push(&mut self, packing: Packing, seed: Seed) {
        let packed = Packing::pack(seed);
        if let Some(to) = self.last.get_mut(self.at..self.at + packed.len()) {
            to.copy_from_slice(&packed);
        } else {
            self.grow()[..packed.len()].copy_from_slice(&packed);
        }
        self.at += packing.bytes;
        self.len += 1;
    }

    #[cold]
    #[inline(never)]
    fn grow(&mut self) -> &mut [u8] {
        if !self.last.is_empty() {
            self.full.push(mem::take(&mut self.last));
        }
        let size: usize = self.full.iter().map(Vec::len).sum();
        // Most systems provide memory for zeros only when they are overwritten.
        self.last = vec![0; size.clamp(FIRST, BLOCK)];
        self.at = 0;
        &mut self.last
    }

    /// Write other seeds, as many as there are.
    fn replace(&mut self, packing: Packing, seeds: &[Seed]) {
        let mut seeds = seeds.iter();
        let full = self.full.iter_mut().map(|block| {
            let end = Packing::end(block);
            (block, end)
        });
        for (block, end) in full.chain([(&mut self.last, self.at)]) {
            for (at, &seed) in (0..end).step_by(packing.bytes).zip(&mut seeds) {
                block[at..][..size_of::<Packed>()].copy_from_slice(&Packing::pack(seed));
            }
        }
    }

    fn unpack(&self, packing: Packing, top: usize) -> Unpack<'_> {
        let top = (top as u64) << packing.rest;
        Unpack {
            bucket: self,
            packing,
            top,
        }
    }
}

struct Unpack<'a> {
    bucket: &'a Bucket,
    packing: Packing,
    /// The bits of all codes that the bucket implies.
    top: u64,
}

impl Each for Unpack<'_> {
    fn len(&self) -> usize {
        self.bucket.len
    }

    #[inline(always)]
    fn for_each(&self, mut visit: impl FnMut(Seed)) {
        let full = self.bucket.full.iter();
        let full = full.map(|block| (block, Packing::end(block)));
        for (block, end) in full.chain([(&self.bucket.last, self.bucket.at)]) {
            let mut at = 0;
            while at < end {
                let packed = block[at..][..size_of::<Packed>()].try_into().unwrap();
                let (rest, place) = self.packing.unpack(packed);
                visit((self.top | rest, place));
                at += self.packing.bytes;
            }
        }
    }
}
