//! Look up where the seeds of a set of records occur.
//!
//! A [`PostingsBuilder`] collects keys with their places. It takes them from any scan
//! and does not know how they were selected. [`finish`](PostingsBuilder::finish) turns
//! them into [`Postings`], which are read-only and give the [`Hits`] of a key: the
//! record, start and strand of every seed with that key.
//!
//! ```
//! use bitloom::kmer::Strand::{Forward, Reverse};
//! use bitloom::minimizer::CanonicalMinimizerScanner;
//! use bitloom::postings::PostingsBuilder;
//!
//! let mut scanner = CanonicalMinimizerScanner::new(5, 7)?;
//! let mut builder = PostingsBuilder::new(5)?;
//! for (id, record) in ["ACGTGCTCAGAGACTCAGAGGA", "TTTCCTCTGAGTCTCTG"].into_iter().enumerate() {
//!     scanner.scan(record, |start, key, strand| builder.add(id, start, key.bits(), strand));
//! }
//! let postings = builder.finish()?;
//!
//! // Collect the seeds of a read with the same scanner, then look all of them up.
//! let (mut starts, mut keys) = (Vec::new(), Vec::new());
//! scanner.scan("CTCAGAGACTCAGAGG", |start, key, _| {
//!     starts.push(start);
//!     keys.push(key.bits());
//! });
//! let mut pairs = Vec::new();
//! postings.lookup_all(&keys, |i, hits| {
//!     // Leave out keys that occur too often.
//!     if hits.len() <= 100 {
//!         pairs.extend(hits.map(|hit| (starts[i], hit.record, hit.start, hit.strand)));
//!     }
//! });
//! let expected = [(4, 0, 9, Forward), (4, 1, 10, Reverse), (10, 0, 15, Forward), (10, 1, 4, Reverse)];
//! assert_eq!(pairs, expected);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! To build and query with the same scanner, also after loading a file, see
//! [`seed_index`](crate::seed_index).
//!
//! # Keys
//!
//! A key is the code of `k` bases, such as [`DnaKmer::bits`](crate::kmer::DnaKmer::bits)
//! or what a [`CodeScanner`](crate::kmer::CodeScanner) visits. For a spaced mask, `k` is
//! its [`weight`](crate::spaced::Mask::weight). Each mask needs postings of its own, since
//! codes of two masks can be equal.
//!
//! The keys that are looked up must come from the same method as those that were added:
//! the same scanner, lengths or mask, strands and [`format`](mod@crate::format). The
//! postings know only `k` and cannot check the rest.
//!
//! # Strands
//!
//! A canonical scan gives the strand of every seed, and the hit returns it. If the seed
//! that is looked up has the same strand as the hit, the two sequences run in the same
//! direction, and if it has the other one, in opposite directions. If either
//! is a [`Tie`](Strand::Tie), both directions fit. Pass [`Strand::Forward`]
//! for scans of one strand.
//!
//! # Memory and speed
//!
//! Every key has a place in a line of 64 bytes, next to its seed if it has only one. So
//! most lookups read one line. Each distinct key takes about 13 bytes, or 21 if `k` is large
//! for the number of keys. A key with several seeds takes 8 bytes more for each of them,
//! and 8 for their number.
//!
//! In a builder with more than 262,144 seeds, each takes up to 12 bytes, in a smaller one 16.
//! `finish` frees them while it fills the postings. So building needs less than the sum of
//! both, if the system takes the memory back at once.
//!
//! [`lookup_all`](Postings::lookup_all) is faster than single lookups in postings that do
//! not fit the caches of the processor, because it waits for many lines at the same time.
//!
//! Keys are spread by a fixed function. Keys that are chosen to collide make lookups
//! slow, but not wrong.
//!
//! # Files
//!
//! [`write_to`](Postings::write_to) saves postings and [`read_from`](Postings::read_from)
//! loads them, on any machine. The file also holds bytes of your own. Use them for what the
//! postings do not know, above all the method that the keys come from.
//!
//! ```
//! use bitloom::minimizer::CanonicalMinimizerScanner;
//! use bitloom::postings::{Postings, PostingsBuilder};
//! use std::fs::{self, File};
//!
//! let mut scanner = CanonicalMinimizerScanner::new(5, 7)?;
//! let mut builder = PostingsBuilder::new(5)?;
//! scanner.scan("ACGTGCTCAGAGACTCAGAGGA", |start, key, strand| builder.add(0, start, key.bits(), strand));
//! let postings = builder.finish()?;
//!
//! // Write to a new file first, so that a failure leaves an older index as it is.
//! let path = std::env::temp_dir().join(format!("bitloom-{}.bli", std::process::id()));
//! let new = path.with_extension("new");
//! let mut file = File::create(&new)?;
//! postings.write_to(&mut file, b"canonical minimizers, k=5, w=7")?;
//! file.sync_all()?;
//! fs::rename(&new, &path)?;
//!
//! let (loaded, metadata) = Postings::read_from(File::open(&path)?)?;
//! assert_eq!(metadata, b"canonical minimizers, k=5, w=7");
//! scanner.scan("CTCAGAGACTCAGAGG", |_, key, _| {
//!     assert!(loaded.lookup(key.bits()).eq(postings.lookup(key.bits())));
//! });
//! # fs::remove_file(&path)?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Temporary files and renaming are left to you, as the example shows. A file can be read
//! only by versions of this crate with the same version of the format. Others give an error,
//! and the index has to be built again.

pub use crate::file::ReadError;
use crate::kmer::{DnaKmer, Strand};
use crate::records::{Records, RecordsBuilder};
use core::fmt;
use core::hint::black_box;
use core::iter::FusedIterator;
use core::slice;
use lines::{Extent, Line, Narrow, Plan, Value, Wide};
use seeds::{Seed, Seeds, Sorted};

mod file;
mod lines;
mod seeds;
#[cfg(test)]
mod tests;

/// Keys that are looked up together. The reads of many keys overlap more, but their arrays
/// take time to set up, which a call with few keys does not make up for.
const FEW: usize = 64;
pub(crate) const MANY: usize = 256;

/// A length that is not supported, or too much for one index.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The number of bases in a key is outside `1..=32`.
    InvalidLength { k: usize },
    /// The records span more than 2^32 positions together, or there are too many seeds
    /// whose key occurs again. Up to 2^31 seeds always fit.
    TooLarge,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength { k } => write!(f, "key length {k} is outside 1..=32"),
            Self::TooLarge => f.write_str("the records or seeds exceed 32 bits"),
        }
    }
}

impl core::error::Error for Error {}

// `add` stores a strand as its number, and files contain it. A change to these numbers
// needs a new version of the format, as a change to `scramble` does.
pub(crate) const STRANDS: [Strand; 4] =
    [Strand::Forward, Strand::Reverse, Strand::Tie, Strand::Tie];

/// Collects seeds for [`Postings`].
pub struct PostingsBuilder {
    bits: u32,
    seeds: Seeds,
    records: RecordsBuilder,
}

impl fmt::Debug for PostingsBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PostingsBuilder")
            .field("k", &(self.bits / 2))
            .finish_non_exhaustive()
    }
}

impl PostingsBuilder {
    /// Prepare for keys of `k` bases. For a spaced mask, `k` is its weight.
    ///
    /// # Errors
    /// Returns [`Error::InvalidLength`] if `k` is outside `1..=32`.
    pub fn new(k: usize) -> Result<Self, Error> {
        if !(1..=DnaKmer::MAX_K).contains(&k) {
            return Err(Error::InvalidLength { k });
        }
        Ok(Self {
            bits: 2 * k as u32,
            seeds: Seeds::new(2 * k as u32),
            records: RecordsBuilder::default(),
        })
    }

    /// Add a seed: `key` occurs at `start` in the record with the number `record`.
    ///
    /// Add one record after the other. Their numbers must increase, but some can be
    /// missing. Starts can come in any order, and also more than once.
    ///
    /// # Panics
    /// Panics if `key` has more than `k` bases or if `record` is less than in the call
    /// before.
    #[inline]
    pub fn add(&mut self, record: usize, start: usize, key: u64, strand: Strand) {
        assert!(key <= low(self.bits), "the key has more than k bases");
        let place = self.records.place(record, start);
        let seed = place << 2 | strand as u64;
        self.seeds.push((scramble(key, self.bits), seed));
    }

    /// Sort the seeds, so that they can be looked up.
    ///
    /// # Errors
    /// Returns [`Error::TooLarge`] if the records span more than 2^32 positions, each
    /// counted up to its last seed, or if there are too many seeds.
    pub fn finish(self) -> Result<Postings, Error> {
        let bits = self.bits;
        let records = self.records.finish().ok_or(Error::TooLarge)?;
        let (mut len, mut keys, mut words) = (0, 0, 0);
        let seeds = self.seeds.sort(|seeds| {
            len += seeds.len();
            keys += 1;
            words += list_words(seeds);
        });
        // A line holds the start of a list in 32 bits.
        if words > 1 << 32 {
            return Err(Error::TooLarge);
        }
        let mut lists = Vec::with_capacity(words as usize);
        let narrow = Plan::for_keys::<Narrow>(keys, bits);
        // Long codes do not fit even in their homes, so the seeds need not be visited for it.
        let extent = narrow
            .fits_narrow(0)
            .then(|| narrow.extent::<Narrow>(&seeds))
            .filter(|extent| narrow.fits_narrow(extent.away));
        let (plan, lines) = if let Some(extent) = extent {
            let lines = fill(&narrow, &extent, seeds, &mut lists);
            (narrow, Lines::Narrow(lines))
        } else {
            let wide = Plan::for_keys::<Wide>(keys, bits);
            let extent = wide.extent::<Wide>(&seeds);
            let lines = fill(&wide, &extent, seeds, &mut lists);
            (wide, Lines::Wide(lines))
        };
        Ok(Postings {
            plan,
            lines,
            lists,
            records,
            len,
        })
    }
}

/// What the seeds of a key take in `lists`: nothing for one, else their number and each.
fn list_words(seeds: &[Seed]) -> u64 {
    if seeds.len() == 1 {
        0
    } else {
        seeds.len() as u64 + 1
    }
}

/// Fill the lines and lists, and free the seeds on the way. Files are refused if their lists
/// are not in this order.
fn fill<L: Line>(plan: &Plan, extent: &Extent, seeds: Sorted, lists: &mut Vec<u64>) -> Vec<L> {
    let mut writer = plan.writer(extent);
    seeds.into_each_key(|seeds| {
        let value = if let [(_, seed)] = seeds {
            Value::single(*seed)
        } else {
            let value = Value::list(lists.len());
            lists.push(seeds.len() as u64);
            lists.extend(seeds.iter().map(|seed| seed.1));
            value
        };
        writer.put(seeds[0].0, value);
    });
    writer.finish()
}

#[derive(Clone)]
enum Lines {
    Narrow(Vec<Narrow>),
    Wide(Vec<Wide>),
}

/// Where the seeds of a set of records occur, from a [`PostingsBuilder`] or a file.
///
/// See the [module](self) for what a key is. Threads can share postings.
#[derive(Clone)]
pub struct Postings {
    plan: Plan,
    lines: Lines,
    /// For every key with several seeds their number, then the seeds.
    lists: Vec<u64>,
    records: Records,
    len: usize,
}

const _: () = {
    const fn shared<T: Send + Sync>() {}
    shared::<Postings>();
};

impl fmt::Debug for Postings {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Postings")
            .field("k", &self.k())
            .field("len", &self.len)
            .finish_non_exhaustive()
    }
}

impl Postings {
    /// Number of bases in each key.
    pub fn k(&self) -> usize {
        self.plan.bits as usize / 2
    }

    /// Number of seeds.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether there are no seeds.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The hits of one key, in the order in which they were added. A key that was not
    /// added has none, and neither has one with more than `k` bases.
    ///
    /// Use [`lookup_all`](Self::lookup_all) for many keys.
    // Without `always` it stays a call, which makes single lookups 1.6 times as slow.
    #[inline(always)]
    pub fn lookup(&self, key: u64) -> Hits<'_> {
        // A longer key would lose its first bases and could match another one.
        let value = if key > low(self.plan.bits) {
            Value::NONE
        } else {
            let code = scramble(key, self.plan.bits);
            let home = self.plan.home(code);
            match &self.lines {
                Lines::Narrow(lines) => self.plan.find(lines, code, home),
                Lines::Wide(lines) => self.plan.find(lines, code, home),
            }
        };
        self.hits(value)
    }

    /// Call `visit(i, hits)` for each of `keys` in turn, where `hits` are those of
    /// [`lookup`](Self::lookup) for `keys[i]`. There is a call for keys without hits too.
    ///
    /// Collect the keys of at least one whole read. Calls with several hundred keys are
    /// fastest, so put short reads together. A few keys are not looked up faster than one by
    /// one.
    #[inline]
    pub fn lookup_all<'a>(&'a self, keys: &[u64], visit: impl FnMut(usize, Hits<'a>)) {
        if keys.len() <= FEW {
            self.blocks::<FEW>(keys, visit);
        } else {
            self.blocks::<MANY>(keys, visit);
        }
    }

    #[inline(always)]
    fn blocks<'a, const N: usize>(&'a self, keys: &[u64], mut visit: impl FnMut(usize, Hits<'a>)) {
        let mut block = Block::<N>::new();
        for (i, keys) in keys.chunks(N).enumerate() {
            match &self.lines {
                Lines::Narrow(lines) => block.find(self, lines, keys),
                Lines::Wide(lines) => block.find(self, lines, keys),
            }
            for (j, &value) in block.values[..keys.len()].iter().enumerate() {
                visit(N * i + j, self.hits(value));
            }
        }
    }

    #[inline(always)]
    fn hits(&self, value: Value) -> Hits<'_> {
        let (single, list) = if value == Value::NONE {
            (None, &[][..])
        } else if value.is_list() {
            let start = value.start();
            let count = self.lists[start] as usize;
            (None, &self.lists[start + 1..][..count])
        } else {
            (Some(value.seed()), &[][..])
        };
        Hits {
            records: &self.records,
            single,
            list: list.iter(),
        }
    }
}

/// What is known about the keys of a block.
struct Block<const N: usize> {
    codes: [u64; N],
    homes: [usize; N],
    values: [Value; N],
    /// Keys whose search goes on, or starts of lists.
    left: [u32; N],
    read: [u64; N],
}

impl<const N: usize> Block<N> {
    fn new() -> Self {
        Self {
            codes: [0; N],
            homes: [0; N],
            values: [Value::NONE; N],
            left: [0; N],
            read: [0; N],
        }
    }

    /// Find the values of up to `N` keys, and read the first word of their lists.
    ///
    /// Each step reads one thing for all keys that need it. The processor then waits for all
    /// of them together, which it cannot do if each read is followed by its evaluation.
    #[inline(never)]
    fn find<L: Line>(&mut self, postings: &Postings, lines: &[L], keys: &[u64]) {
        let plan = &postings.plan;
        for (i, &key) in keys.iter().enumerate() {
            self.codes[i] = scramble(key, plan.bits);
            self.homes[i] = plan.home(self.codes[i]);
        }
        for (read, &home) in self.read.iter_mut().zip(&self.homes[..keys.len()]) {
            *read = lines[home].touch();
        }
        // Without a use, the compiler could drop these reads.
        black_box(&self.read);
        if N <= FEW {
            for (i, &key) in keys.iter().enumerate() {
                self.values[i] = if key <= low(plan.bits) {
                    plan.find(lines, self.codes[i], self.homes[i])
                } else {
                    Value::NONE
                };
            }
            // Few keys have only a few lists, so noting them first does not pay.
            for (read, value) in self.read.iter_mut().zip(&self.values[..keys.len()]) {
                *read = if value.is_list() {
                    postings.lists[value.start()]
                } else {
                    0
                };
            }
        } else {
            self.find_in_rounds(plan, lines, keys);
            let mut count = 0;
            for &value in &self.values[..keys.len()] {
                self.left[count] = value.start() as u32;
                count += usize::from(value.is_list());
            }
            for (read, &start) in self.read.iter_mut().zip(&self.left[..count]) {
                *read = postings.lists[start as usize];
            }
        }
        black_box(&self.read);
    }

    /// Compare all keys with their homes, then those whose search goes on with the next
    /// lines, and so on. Which these are is noted without a branch: a wrong guess of the
    /// processor would undo the reads that it has begun for the keys behind. With few keys,
    /// it takes longer to wait for all of them.
    #[inline(always)]
    fn find_in_rounds<L: Line>(&mut self, plan: &Plan, lines: &[L], keys: &[u64]) {
        let mut count = 0;
        for (i, &key) in keys.iter().enumerate() {
            let (value, on) = plan.step(lines, self.codes[i], self.homes[i], 0);
            let fits = key <= low(plan.bits);
            self.values[i] = if fits { value } else { Value::NONE };
            self.left[count] = i as u32;
            count += usize::from(on & fits);
        }
        let mut away = 0;
        while count > 0 {
            away += 1;
            for (read, &i) in self.read.iter_mut().zip(&self.left[..count]) {
                *read = lines[self.homes[i as usize] + away].touch();
            }
            black_box(&self.read);
            let mut next = 0;
            for at in 0..count {
                let i = self.left[at] as usize;
                let (value, on) = plan.step(lines, self.codes[i], self.homes[i], away);
                self.values[i] = value;
                self.left[next] = i as u32;
                next += usize::from(on);
            }
            count = next;
        }
    }
}

/// Place of a seed in the records.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Hit {
    /// Number of the record, as it was added.
    pub record: usize,
    /// Start of the seed in the record.
    pub start: usize,
    /// Strand of the seed, as it was added.
    pub strand: Strand,
}

/// The hits of one key, from [`Postings`].
///
/// [`len`](ExactSizeIterator::len) does not go through the hits. So it can decide whether
/// a key occurs too often to be of use.
#[derive(Clone)]
pub struct Hits<'a> {
    records: &'a Records,
    /// The seed of a key that has only one.
    single: Option<u64>,
    list: slice::Iter<'a, u64>,
}

impl fmt::Debug for Hits<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.clone()).finish()
    }
}

impl Iterator for Hits<'_> {
    type Item = Hit;

    #[inline]
    fn next(&mut self) -> Option<Hit> {
        let seed = self.single.take().or_else(|| self.list.next().copied())?;
        let (record, start) = self.records.locate((seed >> 2) as u32);
        Some(Hit {
            record,
            start,
            strand: STRANDS[seed as usize & 3],
        })
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = usize::from(self.single.is_some()) + self.list.len();
        (len, Some(len))
    }
}

impl ExactSizeIterator for Hits<'_> {}
impl FusedIterator for Hits<'_> {}

/// Ones in the low `bits`, of which there is at least one.
#[inline(always)]
const fn low(bits: u32) -> u64 {
    u64::MAX >> (64 - bits)
}

/// Spread a key of `bits` bits over all numbers of as many bits, so that no two keys meet.
/// Each step can be undone: a product with an odd number modulo a power of two, and an
/// exclusive or with the upper half.
///
/// Files contain scrambled keys. A change needs a new [`VERSION`](file::VERSION).
#[inline(always)]
const fn scramble(key: u64, bits: u32) -> u64 {
    let x = key.wrapping_mul(0xbf58_476d_1ce4_e5b9) & low(bits);
    let x = x ^ (x >> bits.div_ceil(2));
    x.wrapping_mul(0x94d0_49bb_1331_11eb) & low(bits)
}
