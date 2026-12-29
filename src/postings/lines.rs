//! A hash table of lines that are as long as a cache line.
//!
//! The position of a code among all codes gives its line, its home. If that is full, the
//! code goes to the next one with a free slot. Codes are written in increasing order. So
//! a line is filled from its first slot, and a line that a code has to pass is full.
//!
//! **Files contain these lines.** How `Value`, `Narrow` and `Wide` use their bits, `part`,
//! `home`, `Plan::new` and the meaning of a spilled line are part of the format. After a
//! change to any of them, old files would give wrong hits. So it needs a new
//! [`VERSION`](super::file::VERSION). How many lines `Plan::for_keys` takes is free.

use super::low;
use super::seeds::Sorted;
use core::array;

/// Where the seeds of a key are, in 34 bits: the strand and place of a single one, or
/// `LIST` and the start of a list. `NONE` has more bits.
///
/// Files contain it, so a change needs a new version of the format, see above.
#[derive(Clone, Copy, PartialEq)]
pub(super) struct Value(u64);

const LIST: u64 = 3;

impl Value {
    /// For a key without seeds.
    pub(super) const NONE: Self = Self(u64::MAX);

    pub(super) fn single(seed: u64) -> Self {
        Self((seed & 3) << 32 | seed >> 2)
    }

    pub(super) fn list(start: usize) -> Self {
        Self(LIST << 32 | start as u64)
    }

    #[inline(always)]
    pub(super) fn is_list(self) -> bool {
        self.0 >> 32 == LIST
    }

    /// Start of the list, if it is one.
    #[inline(always)]
    pub(super) fn start(self) -> usize {
        self.0 as u32 as usize
    }

    /// Place of the seed, if it is a single one.
    #[inline(always)]
    pub(super) fn place(self) -> u64 {
        self.0 & low(32)
    }

    /// The seed, if it is a single one.
    #[inline(always)]
    pub(super) fn seed(self) -> u64 {
        self.place() << 2 | self.0 >> 32
    }
}

pub(super) trait Line: Copy {
    const SLOTS: usize;
    const EMPTY: Self;
    fn put(&mut self, slot: usize, part: u64, value: Value);
    /// What a slot stores for a code, if it is `away` lines behind its home. Files contain it,
    /// so a change needs a new version of the format, see above.
    fn part(code: u64, rest: u32, away: usize) -> u64;
    /// The slot that stores a part, as a bit, or 0.
    fn find(&self, part: u64) -> u32;
    /// The value in a slot that `find` gave. For 0, that of any slot.
    fn value(&self, found: u32) -> Value;
    /// Note that a code whose home is this line or an earlier one is in the next line.
    fn spill(&mut self);
    fn spilled(&self) -> bool;
    /// Read something from the line.
    fn touch(&self) -> u64;
    /// The line in a file.
    fn to_bytes(self) -> [u8; 64];
    fn from_bytes(bytes: &[u8; 64]) -> Self;
    /// Whether a slot is in use, and its value.
    fn slot(&self, slot: usize) -> (bool, Value);
    /// Whether all bits without a meaning are zero, also those of empty slots.
    fn is_clean(&self) -> bool;
}

/// Eight slots. From the low end, each has 34 bits for the value, one that says in the
/// last slot whether the line has spilled, and `PART` bits for the part of the code that
/// the line does not imply. That part is never zero, but it is in an empty slot.
///
/// Files contain these bits, so a change needs a new version of the format, see above.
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
    fn find(&self, part: u64) -> u32 {
        let mut found = 0;
        for (i, slot) in self.0.iter().enumerate() {
            found |= u32::from(slot >> 35 == part) << i;
        }
        found
    }

    #[inline(always)]
    fn value(&self, found: u32) -> Value {
        Value(self.0[found.trailing_zeros() as usize & 7] & low(34))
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

    #[inline]
    fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        for (to, slot) in bytes.as_chunks_mut().0.iter_mut().zip(self.0) {
            *to = slot.to_le_bytes();
        }
        bytes
    }

    #[inline]
    fn from_bytes(bytes: &[u8; 64]) -> Self {
        let words = bytes.as_chunks().0;
        Self(array::from_fn(|i| u64::from_le_bytes(words[i])))
    }

    #[inline]
    fn slot(&self, slot: usize) -> (bool, Value) {
        (self.0[slot] >> 35 != 0, self.value(1 << slot))
    }

    #[inline]
    fn is_clean(&self) -> bool {
        let mut clean = true;
        for (i, slot) in self.0.iter().enumerate() {
            clean &= (slot >> 35 != 0) | (slot & low(34) == 0);
            clean &= (slot >> 34 & 1 == 0) | (i == 7);
        }
        clean
    }
}

/// Five slots with whole codes, for all other cases.
///
/// Files contain the fields in this order, so a change to them or to their bits needs a new
/// version of the format, see above.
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
    fn find(&self, part: u64) -> u32 {
        let mut found = 0;
        for (i, &code) in self.codes.iter().enumerate() {
            found |= u32::from(code == part) << i;
        }
        found & self.state >> USED
    }

    #[inline(always)]
    fn value(&self, found: u32) -> Value {
        let i = (found.trailing_zeros() as usize).min(4);
        let kind = self.state >> (2 * i) & 3;
        Value(u64::from(kind) << 32 | u64::from(self.values[i]))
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

    #[inline]
    fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        let (codes, rest) = bytes.split_at_mut(40);
        for (to, code) in codes.as_chunks_mut().0.iter_mut().zip(self.codes) {
            *to = code.to_le_bytes();
        }
        let values = self.values.into_iter().chain([self.state]);
        for (to, value) in rest.as_chunks_mut().0.iter_mut().zip(values) {
            *to = value.to_le_bytes();
        }
        bytes
    }

    #[inline]
    fn from_bytes(bytes: &[u8; 64]) -> Self {
        let (codes, values) = (bytes.as_chunks().0, bytes.as_chunks().0);
        Self {
            codes: array::from_fn(|i| u64::from_le_bytes(codes[i])),
            values: array::from_fn(|i| u32::from_le_bytes(values[10 + i])),
            state: u32::from_le_bytes(values[15]),
        }
    }

    #[inline]
    fn slot(&self, slot: usize) -> (bool, Value) {
        let used = self.state >> (USED as usize + slot) & 1 != 0;
        (used, self.value(1 << slot))
    }

    #[inline]
    fn is_clean(&self) -> bool {
        let mut clean = self.state & !(1 << 31 | 31 << USED | 0x3ff) == 0;
        for i in 0..5 {
            let zero =
                (self.codes[i] == 0) & (self.values[i] == 0) & (self.state >> (2 * i) & 3 == 0);
            clean &= (self.state >> (USED as usize + i) & 1 != 0) | zero;
        }
        clean
    }
}

/// The home of a code of `bits` bits, one of `homes` lines. It increases with the code.
/// Files depend on it, so a change needs a new version of the format, see above.
#[inline(always)]
pub(super) fn home(code: u64, bits: u32, homes: u64) -> usize {
    ((u128::from(code << (64 - bits)) * u128::from(homes)) >> 64) as usize
}

/// How a code is found.
#[derive(Clone)]
pub(super) struct Plan {
    /// Bits of a code.
    pub(super) bits: u32,
    pub(super) homes: u64,
    /// Bits in which codes with the same home differ.
    rest: u32,
}

/// Space for given codes.
pub(super) struct Extent {
    /// The homes and what is spilled behind the last one.
    lines: usize,
    /// The most lines between a code and its home.
    pub(super) away: usize,
}

impl Plan {
    /// For codes of `bits` bits and at least one home. Files depend on `rest`, so a change
    /// needs a new version of the format, see above.
    pub(super) fn new(bits: u32, homes: u64) -> Self {
        // The codes of a home follow each other, and there are at most this many.
        let span = (1u128 << bits).div_ceil(u128::from(homes));
        let rest = span.next_power_of_two().ilog2();
        Self { bits, homes, rest }
    }

    /// For `keys` different codes. Three in five slots are used. With more, more lines spill,
    /// and a search for a missing key often reads two.
    pub(super) fn for_keys<L: Line>(keys: u64, bits: u32) -> Self {
        Self::new(bits, (keys * 5).div_ceil(3 * L::SLOTS as u64).max(1))
    }

    /// The space that the codes of `seeds` take, as many as the plan is for.
    pub(super) fn extent<L: Line>(&self, seeds: &Sorted) -> Extent {
        let mut extent = Extent {
            lines: self.homes as usize,
            away: 0,
        };
        let mut next = 0;
        seeds.for_each_code(|code| {
            let home = self.home(code);
            let line = self.slot::<L>(&mut next, home) / L::SLOTS;
            extent.lines = extent.lines.max(line + 1);
            extent.away = extent.away.max(line - home);
        });
        extent
    }

    /// Whether `Narrow` has enough bits for the parts of all codes, if they are at most
    /// `away` lines from their homes. A search can go further than any code is. Its part then
    /// has more bits than a slot stores, so it matches none.
    pub(super) fn fits_narrow(&self, away: usize) -> bool {
        (away as u128 + 1) << self.rest < 1 << PART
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

    /// The value of a code, or `NONE`.
    #[inline(always)]
    pub(super) fn find<L: Line>(&self, lines: &[L], code: u64, home: usize) -> Value {
        let mut away = 0;
        loop {
            let line = &lines[home + away];
            let found = line.find(L::part(code, self.rest, away));
            if found != 0 {
                return line.value(found);
            }
            if !line.spilled() {
                return Value::NONE;
            }
            away += 1;
        }
    }

    /// One turn of `find`: the value in the line that is `away` behind the home, and whether
    /// the search goes on. It takes no branch.
    #[inline(always)]
    pub(super) fn step<L: Line>(
        &self,
        lines: &[L],
        code: u64,
        home: usize,
        away: usize,
    ) -> (Value, bool) {
        let line = &lines[home + away];
        let found = line.find(L::part(code, self.rest, away));
        let value = line.value(found);
        let value = if found == 0 { Value::NONE } else { value };
        (value, (found == 0) & line.spilled())
    }

    /// A writer that takes the codes in the same order.
    pub(super) fn writer<L: Line>(&self, extent: &Extent) -> Writer<'_, L> {
        Writer {
            plan: self,
            count: extent.lines,
            lines: Vec::with_capacity(extent.lines),
            next: 0,
        }
    }
}

pub(super) struct Writer<'a, L> {
    plan: &'a Plan,
    count: usize,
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
        self.lines.resize(self.count, L::EMPTY);
        self.lines
    }
}
