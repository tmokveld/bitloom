//! Variants of the lookups of `bitloom::postings`, timed by `main.rs`.
//!
//! `lines`, `records` and `seeds` are copies of the library at `9882298`. A [`Table`] is a
//! layout, and the methods of [`Index`] are ways to look up many keys with it.

pub mod lines;
pub mod records;
pub mod seeds;
pub mod seven;

use bitloom::kmer::Strand;
use core::hint::black_box;
use lines::{Line, Plan};
use records::{Records, RecordsBuilder};
use seeds::{Seeds, Sorted};

pub const fn low(bits: u32) -> u64 {
    u64::MAX >> (64 - bits)
}

#[inline(always)]
pub const fn scramble(key: u64, bits: u32) -> u64 {
    let x = key.wrapping_mul(0xbf58_476d_1ce4_e5b9) & low(bits);
    let x = x ^ (x >> bits.div_ceil(2));
    x.wrapping_mul(0x94d0_49bb_1331_11eb) & low(bits)
}

/// Where the seeds of a key are.
pub trait Place: Copy {
    fn start(self) -> Option<usize>;
    fn seed(self) -> u64;
}

impl Place for lines::Value {
    #[inline(always)]
    fn start(self) -> Option<usize> {
        self.start()
    }
    #[inline(always)]
    fn seed(self) -> u64 {
        self.seed()
    }
}

pub trait Table {
    type Line;
    type Place: Place;
    fn home(&self, code: u64) -> usize;
    fn line(&self, line: usize) -> &Self::Line;
    fn touch(line: &Self::Line) -> u64;
    /// What the line `home + away` has for a code, and whether the search goes on.
    fn probe(&self, code: u64, home: usize, away: usize) -> (Option<Self::Place>, bool);
    /// The same without a branch: the place, or `NONE`.
    fn raw(&self, code: u64, home: usize, away: usize) -> (u64, bool);
    /// Of a place that is not `NONE`.
    fn is_list(raw: u64) -> bool;
    fn start(raw: u64) -> usize;
    fn seed(raw: u64) -> u64;

    #[inline(always)]
    fn find(&self, code: u64, home: usize) -> Option<Self::Place> {
        let mut away = 0;
        loop {
            let (found, on) = self.probe(code, home, away);
            if found.is_some() || !on {
                return found;
            }
            away += 1;
        }
    }
}

/// No place.
pub const NONE: u64 = u64::MAX;

/// The layouts of the library.
pub struct Library<L> {
    pub plan: Plan,
    pub lines: Vec<L>,
}

impl<L: Line> Table for Library<L> {
    type Line = L;
    type Place = lines::Value;
    #[inline(always)]
    fn home(&self, code: u64) -> usize {
        self.plan.home(code)
    }
    #[inline(always)]
    fn line(&self, line: usize) -> &L {
        &self.lines[line]
    }
    #[inline(always)]
    fn touch(line: &L) -> u64 {
        line.touch()
    }
    #[inline(always)]
    fn probe(&self, code: u64, home: usize, away: usize) -> (Option<lines::Value>, bool) {
        let line = &self.lines[home + away];
        (
            line.find(L::part(code, self.plan.rest, away)),
            line.spilled(),
        )
    }
    #[inline(always)]
    fn raw(&self, code: u64, home: usize, away: usize) -> (u64, bool) {
        let line = &self.lines[home + away];
        (
            line.raw(L::part(code, self.plan.rest, away)),
            line.spilled(),
        )
    }
    #[inline(always)]
    fn is_list(raw: u64) -> bool {
        raw >> 32 == 3
    }
    #[inline(always)]
    fn start(raw: u64) -> usize {
        raw as u32 as usize
    }
    #[inline(always)]
    fn seed(raw: u64) -> u64 {
        (raw & low(32)) << 2 | raw >> 32
    }
}

pub struct Builder {
    bits: u32,
    seeds: Seeds,
    records: RecordsBuilder,
}

/// Sorted seeds, from which every layout can be made.
pub struct Input {
    pub bits: u32,
    pub sorted: Sorted,
    pub records: Records,
    pub keys: u64,
    pub words: u64,
    /// One more than the last place.
    pub places: u64,
}

impl Builder {
    pub fn new(k: usize) -> Self {
        Self {
            bits: 2 * k as u32,
            seeds: Seeds::default(),
            records: RecordsBuilder::default(),
        }
    }

    #[inline]
    pub fn add(&mut self, record: usize, start: usize, key: u64, strand: Strand) {
        let place = self.records.place(record, start);
        self.seeds
            .push((scramble(key, self.bits), place << 2 | strand as u64));
    }

    pub fn finish(self) -> Input {
        let places = self.records.end();
        let sorted = self.seeds.sort(self.bits);
        let (mut keys, mut words) = (0, 0);
        sorted.for_each_key(|seeds| {
            keys += 1;
            words += if seeds.len() == 1 {
                0
            } else {
                seeds.len() as u64 + 1
            };
        });
        Input {
            bits: self.bits,
            sorted,
            records: self.records.finish().unwrap(),
            keys,
            words,
            places,
        }
    }
}

pub struct Index<T> {
    pub table: T,
    pub lists: Vec<u64>,
    pub records: Records,
    pub bits: u32,
}

/// The layout that the library chooses for keys of this size, if it is `L`.
pub fn library<L: Line>(input: &Input) -> Index<Library<L>> {
    let plan = Plan::new::<L>(input.keys, &input.sorted, input.bits);
    let mut lists = Vec::with_capacity(input.words as usize);
    let mut writer = plan.writer();
    input.sorted.for_each_key(|seeds| {
        let value = if let [(_, seed)] = seeds {
            lines::Value::single(*seed)
        } else {
            let value = lines::Value::list(lists.len());
            lists.push(seeds.len() as u64);
            lists.extend(seeds.iter().map(|seed| seed.1));
            value
        };
        writer.put(seeds[0].0, value);
    });
    let lines = writer.finish();
    Index {
        table: Library { plan, lines },
        lists,
        records: input.records.clone(),
        bits: input.bits,
    }
}

const STRANDS: [Strand; 4] = [
    Strand::Forward,
    Strand::Reverse,
    Strand::Palindrome,
    Strand::Palindrome,
];

impl<T: Table> Index<T> {
    #[inline(always)]
    fn digest(&self, seed: u64) -> u64 {
        let (record, start) = self.records.locate((seed >> 2) as u32);
        (record as u64) << 40 ^ (start as u64) << 2 ^ STRANDS[seed as usize & 3] as u64
    }

    #[inline(always)]
    fn sum(&self, place: Option<T::Place>) -> u64 {
        let (single, list) = match place.map(|place| (place, place.start())) {
            None => (None, &[][..]),
            Some((place, None)) => (Some(place.seed()), &[][..]),
            Some((_, Some(start))) => {
                let count = self.lists[start] as usize;
                (None, &self.lists[start + 1..][..count])
            }
        };
        single
            .into_iter()
            .chain(list.iter().copied())
            .fold(0, |sum, seed| sum.wrapping_add(self.digest(seed)))
    }

    #[inline(always)]
    fn code(&self, key: u64) -> (u64, usize) {
        let code = scramble(key, self.bits);
        (code, self.table.home(code))
    }

    /// Whether the search for a key goes past its home, and whether it has a list.
    pub fn path(&self, key: u64) -> (bool, bool) {
        let (code, home) = self.code(key);
        let (found, on) = self.table.probe(code, home, 0);
        let list = self
            .table
            .find(code, home)
            .is_some_and(|place| place.start().is_some());
        (found.is_none() && on, list)
    }

    #[inline(never)]
    pub fn single(&self, keys: &[u64]) -> u64 {
        keys.iter().fold(0, |sum, &key| {
            let (code, home) = self.code(key);
            sum.wrapping_add(self.sum(self.table.find(code, home)))
        })
    }

    /// As in the library before the change, for any size of a block.
    #[inline(never)]
    pub fn blocks<const B: usize>(&self, keys: &[u64]) -> u64 {
        let (mut codes, mut homes) = ([0; B], [0; B]);
        let (mut read, mut places) = ([0; B], [None; B]);
        let mut sum = 0u64;
        for keys in keys.chunks(B) {
            for (i, &key) in keys.iter().enumerate() {
                (codes[i], homes[i]) = self.code(key);
            }
            for (read, &home) in read.iter_mut().zip(&homes[..keys.len()]) {
                *read = T::touch(self.table.line(home));
            }
            black_box(&read);
            for (i, &key) in keys.iter().enumerate() {
                places[i] = if key > low(self.bits) {
                    None
                } else {
                    self.table.find(codes[i], homes[i])
                };
            }
            black_box(&places);
            for (read, place) in read.iter_mut().zip(&places[..keys.len()]) {
                *read = place
                    .and_then(Place::start)
                    .map_or(0, |start| self.lists[start]);
            }
            black_box(&read);
            for &place in &places[..keys.len()] {
                sum = sum.wrapping_add(self.sum(place));
            }
        }
        sum
    }

    #[inline(always)]
    fn add(&self, raw: u64) -> u64 {
        if raw == NONE {
            0
        } else if T::is_list(raw) {
            let start = T::start(raw);
            let count = self.lists[start] as usize;
            self.lists[start + 1..][..count]
                .iter()
                .fold(0, |sum, &seed| sum.wrapping_add(self.digest(seed)))
        } else {
            self.digest(T::seed(raw))
        }
    }

    /// As `rounds`, but what is not known in advance decides no branch before the visits.
    #[inline(never)]
    pub fn smooth<const B: usize>(&self, keys: &[u64]) -> u64 {
        let (mut codes, mut homes) = ([0; B], [0; B]);
        let (mut read, mut places, mut left) = ([0; B], [NONE; B], [0u32; B]);
        let mut sum = 0u64;
        for keys in keys.chunks(B) {
            for (i, &key) in keys.iter().enumerate() {
                (codes[i], homes[i]) = self.code(key);
            }
            for (read, &home) in read.iter_mut().zip(&homes[..keys.len()]) {
                *read = T::touch(self.table.line(home));
            }
            black_box(&read);
            let mut count = 0;
            for i in 0..keys.len() {
                let (place, on) = self.table.raw(codes[i], homes[i], 0);
                places[i] = place;
                left[count] = i as u32;
                count += usize::from((place == NONE) & on);
            }
            let mut away = 1;
            while count > 0 {
                for (read, &i) in read.iter_mut().zip(&left[..count]) {
                    *read = T::touch(self.table.line(homes[i as usize] + away));
                }
                black_box(&read);
                let mut next = 0;
                for at in 0..count {
                    let i = left[at] as usize;
                    let (place, on) = self.table.raw(codes[i], homes[i], away);
                    places[i] = place;
                    left[next] = i as u32;
                    next += usize::from((place == NONE) & on);
                }
                (count, away) = (next, away + 1);
            }
            let mut lists = 0;
            for &place in &places[..keys.len()] {
                left[lists] = T::start(place) as u32;
                lists += usize::from((place != NONE) & T::is_list(place));
            }
            for (read, &start) in read.iter_mut().zip(&left[..lists]) {
                *read = self.lists[start as usize];
            }
            black_box(&read);
            for &place in &places[..keys.len()] {
                sum = sum.wrapping_add(self.add(place));
            }
        }
        sum
    }

    /// As `smooth`, with prefetches instead of reads.
    #[inline(never)]
    pub fn smooth_fetch<const B: usize>(&self, keys: &[u64]) -> u64 {
        let (mut codes, mut homes) = ([0; B], [0; B]);
        let (mut places, mut left) = ([NONE; B], [0u32; B]);
        let mut sum = 0u64;
        for keys in keys.chunks(B) {
            for (i, &key) in keys.iter().enumerate() {
                (codes[i], homes[i]) = self.code(key);
            }
            for &home in &homes[..keys.len()] {
                prefetch(self.table.line(home));
            }
            let mut count = 0;
            for i in 0..keys.len() {
                let (place, on) = self.table.raw(codes[i], homes[i], 0);
                places[i] = place;
                left[count] = i as u32;
                count += usize::from((place == NONE) & on);
            }
            let mut away = 1;
            while count > 0 {
                for &i in &left[..count] {
                    prefetch(self.table.line(homes[i as usize] + away));
                }
                let mut next = 0;
                for at in 0..count {
                    let i = left[at] as usize;
                    let (place, on) = self.table.raw(codes[i], homes[i], away);
                    places[i] = place;
                    left[next] = i as u32;
                    next += usize::from((place == NONE) & on);
                }
                (count, away) = (next, away + 1);
            }
            let mut lists = 0;
            for &place in &places[..keys.len()] {
                left[lists] = T::start(place) as u32;
                lists += usize::from((place != NONE) & T::is_list(place));
            }
            for &start in &left[..lists] {
                prefetch(&self.lists[start as usize]);
            }
            for &place in &places[..keys.len()] {
                sum = sum.wrapping_add(self.add(place));
            }
        }
        sum
    }

    /// Prefetches in a window that moves by one key: key i is prefetched, key i - W is
    /// compared and key i - 2W is visited. `W` is a power of two.
    #[inline(never)]
    pub fn window<const W: usize>(&self, keys: &[u64]) -> u64 {
        let (mut codes, mut homes, mut places) = ([0; W], [0; W], [None; W]);
        let mut sum = 0u64;
        for i in 0..keys.len() + 2 * W {
            let at = i % W;
            if i >= 2 * W {
                sum = sum.wrapping_add(self.sum(places[at]));
            }
            if (W..keys.len() + W).contains(&i) {
                places[at] = self.table.find(codes[at], homes[at]);
                if let Some(start) = places[at].and_then(Place::start) {
                    prefetch(&self.lists[start]);
                }
            }
            if let Some(&key) = keys.get(i) {
                (codes[at], homes[at]) = self.code(key);
                prefetch(self.table.line(homes[at]));
            }
        }
        sum
    }
}

/// The library forbids unsafe code. This shows what it costs.
#[allow(unsafe_code)]
#[inline(always)]
fn prefetch<T>(place: &T) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: a prefetch changes no memory or register.
    unsafe {
        core::arch::asm!("prfm pldl1keep, [{}]", in(reg) place, options(nostack, readonly, preserves_flags));
    }
    #[cfg(target_arch = "x86_64")]
    // SAFETY: as above.
    unsafe {
        use core::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
        _mm_prefetch::<_MM_HINT_T0>(core::ptr::from_ref(place).cast());
    }
}
