//! A hash table of lines that are as long as a cache line.
//!
//! The position of a code among all codes gives its line, its home. If that is full, the
//! code goes to the next one with a free slot. Codes are written in increasing order. So
//! a line is filled from its first slot, and a line that a code has to pass is full.

use super::low;
use super::seeds::Sorted;

/// Where the seeds of a key are, in 34 bits: the strand and place of a single one, or
/// `LIST` and the start of a list.
#[derive(Clone, Copy)]
pub(super) struct Value(u64);

const LIST: u64 = 3;

impl Value {
    pub(super) fn single(seed: u64) -> Self {
        Self((seed & 3) << 32 | seed >> 2)
    }

    pub(super) fn list(start: usize) -> Self {
        Self(LIST << 32 | start as u64)
    }

    #[inline(always)]
    pub(super) fn start(self) -> Option<usize> {
        (self.0 >> 32 == LIST).then_some(self.0 as u32 as usize)
    }

    #[inline(always)]
    pub(super) fn seed(self) -> u64 {
        (self.0 & low(32)) << 2 | self.0 >> 32
    }
}

pub(super) trait Line: Copy {
    const SLOTS: usize;
    const EMPTY: Self;
    fn put(&mut self, slot: usize, part: u64, value: Value);
    /// What a slot stores for a code, if it is `away` lines behind its home.
    fn part(code: u64, rest: u32, away: usize) -> u64;
    fn find(&self, part: u64) -> Option<Value>;
    /// Note that a code whose home is this line or an earlier one is in the next line.
    fn spill(&mut self);
    fn spilled(&self) -> bool;
    /// Read something from the line.
    fn touch(&self) -> u64;
}

/// Eight slots. From the low end, each has 34 bits for the value, one that says in the
/// last slot whether the line has spilled, and `PART` bits for the part of the code that
/// the line does not imply. That part is never zero, but it is in an empty slot.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Narrow([u64; 8]);

const PART: u32 = 29;

impl Line for Narrow {
    const SLOTS: usize = 8;
    const EMPTY: Self = Self([0; 8]);

    fn put(&mut self, slot: usize, part: u64, value: Value) {
        self.0[slot] = part << 35 | value.0;
    }

    #[inline(always)]
    fn part(code: u64, rest: u32, away: usize) -> u64 {
        (code & ((1 << rest) - 1) | (away as u64) << rest) + 1
    }

    #[inline(always)]
    fn find(&self, part: u64) -> Option<Value> {
        let mut found = 0;
        for (i, slot) in self.0.iter().enumerate() {
            found |= u32::from(slot >> 35 == part) << i;
        }
        (found != 0).then(|| Value(self.0[found.trailing_zeros() as usize & 7] & low(34)))
    }

    fn spill(&mut self) {
        self.0[7] |= 1 << 34;
    }

    #[inline(always)]
    fn spilled(&self) -> bool {
        self.0[7] >> 34 & 1 != 0
    }

    #[inline(always)]
    fn touch(&self) -> u64 {
        self.0[0]
    }
}

/// Five slots with whole codes, for all other cases.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Wide {
    codes: [u64; 5],
    values: [u32; 5],
    /// The upper two bits of each value, from bit `USED` one bit per slot in use, and in
    /// the top bit whether the line has spilled.
    state: u32,
}

const USED: u32 = 16;

impl Line for Wide {
    const SLOTS: usize = 5;
    const EMPTY: Self = Self {
        codes: [0; 5],
        values: [0; 5],
        state: 0,
    };

    fn put(&mut self, slot: usize, part: u64, value: Value) {
        self.codes[slot] = part;
        self.values[slot] = value.0 as u32;
        self.state |= ((value.0 >> 32) as u32) << (2 * slot) | 1 << (USED as usize + slot);
    }

    #[inline(always)]
    fn part(code: u64, _: u32, _: usize) -> u64 {
        code
    }

    #[inline(always)]
    fn find(&self, part: u64) -> Option<Value> {
        let mut found = 0;
        for (i, &code) in self.codes.iter().enumerate() {
            found |= u32::from(code == part) << i;
        }
        found &= self.state >> USED;
        (found != 0).then(|| {
            let i = (found.trailing_zeros() as usize).min(4);
            let kind = self.state >> (2 * i) & 3;
            Value(u64::from(kind) << 32 | u64::from(self.values[i]))
        })
    }

    fn spill(&mut self) {
        self.state |= 1 << 31;
    }

    #[inline(always)]
    fn spilled(&self) -> bool {
        self.state >> 31 != 0
    }

    #[inline(always)]
    fn touch(&self) -> u64 {
        self.codes[0]
    }
}

/// The home of a code of `bits` bits, one of `homes` lines. It increases with the code.
#[inline(always)]
pub(super) fn home(code: u64, bits: u32, homes: u64) -> usize {
    ((u128::from(code << (64 - bits)) * u128::from(homes)) >> 64) as usize
}

/// Size of a table for given codes.
#[derive(Clone)]
pub(super) struct Plan {
    /// Bits of a code.
    pub(super) bits: u32,
    homes: u64,
    /// Bits in which codes with the same home differ.
    rest: u32,
    /// The homes and what is spilled behind the last one.
    lines: usize,
    /// The most lines between a code and its home.
    away: usize,
}

impl Plan {
    /// `keys` is the number of different ones in `seeds`. Three in five slots are used.
    /// With more, more lines spill, and a search for a missing key often reads two.
    pub(super) fn new<L: Line>(keys: u64, seeds: &Sorted, bits: u32) -> Self {
        let homes = (keys * 5).div_ceil(3 * L::SLOTS as u64).max(1);
        // The codes of a home follow each other, and there are at most this many.
        let span = (1u128 << bits).div_ceil(u128::from(homes));
        let mut plan = Self {
            bits,
            homes,
            rest: span.next_power_of_two().ilog2(),
            lines: homes as usize,
            away: 0,
        };
        let mut next = 0;
        seeds.for_each_key(|seeds| {
            let home = plan.home(seeds[0].0);
            let line = plan.slot::<L>(&mut next, home) / L::SLOTS;
            plan.lines = plan.lines.max(line + 1);
            plan.away = plan.away.max(line - home);
        });
        plan
    }

    /// Whether `Narrow` has enough bits for the parts of all codes. A search can go further
    /// from its home than any code is. Its part then has more bits than a slot stores, so it
    /// matches none.
    pub(super) fn fits_narrow(&self) -> bool {
        (self.away as u128 + 1) << self.rest < 1 << PART
    }

    #[inline(always)]
    pub(super) fn home(&self, code: u64) -> usize {
        home(code, self.bits, self.homes)
    }

    /// The slot of the next code, counted over all lines. `next` is behind the last one.
    fn slot<L: Line>(&self, next: &mut usize, home: usize) -> usize {
        let slot = (home * L::SLOTS).max(*next);
        *next = slot + 1;
        slot
    }

    #[inline(always)]
    pub(super) fn find<L: Line>(&self, lines: &[L], code: u64, home: usize) -> Option<Value> {
        let mut away = 0;
        loop {
            let line = &lines[home + away];
            let found = line.find(L::part(code, self.rest, away));
            if found.is_some() || !line.spilled() {
                return found;
            }
            away += 1;
        }
    }

    /// A writer that takes the codes in the same order.
    pub(super) fn writer<L: Line>(&self) -> Writer<'_, L> {
        Writer {
            plan: self,
            lines: Vec::with_capacity(self.lines),
            next: 0,
        }
    }
}

pub(super) struct Writer<'a, L> {
    plan: &'a Plan,
    /// Grows with the codes, so that memory is only used when it is needed.
    lines: Vec<L>,
    next: usize,
}

impl<L: Line> Writer<'_, L> {
    pub(super) fn put(&mut self, code: u64, value: Value) {
        let home = self.plan.home(code);
        let slot = self.plan.slot::<L>(&mut self.next, home);
        let line = slot / L::SLOTS;
        if line >= self.lines.len() {
            self.lines.resize(line + 1, L::EMPTY);
        }
        let away = line - home;
        if away > 0 {
            // Lines before this one have it from the codes that filled them.
            self.lines[line - 1].spill();
        }
        self.lines[line].put(slot % L::SLOTS, L::part(code, self.plan.rest, away), value);
    }

    pub(super) fn finish(mut self) -> Vec<L> {
        self.lines.resize(self.plan.lines, L::EMPTY);
        self.lines
    }
}
