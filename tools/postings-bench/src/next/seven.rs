//! Seven slots of 73 bits for the part of a code that its line does not imply, and for the
//! place. Each index chooses how many bits go to which, since both depend on its size.

use super::lines::home;
use super::low;
use super::{Index, Input, Place, Table};

const SLOTS: usize = 7;
/// Bits of a slot, 64 in its own word and the low ones of the place in the last word.
const SLOT: u32 = 73;
const LOW: u32 = SLOT - 64;

/// `place << 2 | strand`, or the start of a list and 3 in the low bits.
#[derive(Clone, Copy)]
pub struct Value(u64);

impl Place for Value {
    #[inline(always)]
    fn start(self) -> Option<usize> {
        (self.0 & 3 == 3).then_some((self.0 >> 2) as usize)
    }
    #[inline(always)]
    fn seed(self) -> u64 {
        self.0
    }
}

/// Seven words with the part of the code on top and the upper bits of the place below it. The
/// last one has nine more bits for each, and the top bit is set if the line has spilled.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub struct Line([u64; 8]);

pub struct Seven {
    lines: Vec<Line>,
    bits: u32,
    homes: u64,
    rest: u32,
    /// 64 less the bits of a part.
    shift: u32,
}

impl Seven {
    /// `load` is the share of slots in use, in percent. `None` if the bits do not suffice.
    pub fn index(input: &Input, load: u64) -> Option<Index<Self>> {
        let homes = (input.keys * 100).div_ceil(load * SLOTS as u64).max(1);
        let span = (1u128 << input.bits).div_ceil(u128::from(homes));
        let rest = span.next_power_of_two().ilog2();
        let slot = |next: &mut usize, code| {
            let home = home(code, input.bits, homes);
            let slot = (home * SLOTS).max(*next);
            *next = slot + 1;
            (slot, slot / SLOTS - home)
        };
        let (mut next, mut most) = (0, 0);
        input
            .sorted
            .for_each_key(|seeds| most = slot(&mut next, seeds[0].0).1.max(most));
        let lines = next.div_ceil(SLOTS).max(homes as usize);
        // A part is at least 1 and at most this.
        let part = 128 - ((most as u128 + 1) << rest).leading_zeros();
        let value = 64 - (input.places.max(input.words).max(1) << 2 | 3).leading_zeros();
        println!(
            "#\tseven: part {part} bits, place {value}, sum {} of {SLOT}, farthest {most}",
            part + value
        );
        if part + value > SLOT || part > 63 {
            return None;
        }
        // The parts get all that the places leave, so that a search that goes too far has a
        // part that no slot stores.
        let shift = 64 - (SLOT - value).min(63);
        let mut lines = vec![Line([0; 8]); lines];
        let mut lists = Vec::with_capacity(input.words as usize);
        let mut next = 0;
        input.sorted.for_each_key(|seeds| {
            let value = if let [(_, seed)] = seeds {
                *seed
            } else {
                let value = (lists.len() as u64) << 2 | 3;
                lists.push(seeds.len() as u64);
                lists.extend(seeds.iter().map(|seed| seed.1));
                value
            };
            let (slot, away) = slot(&mut next, seeds[0].0);
            let (line, slot) = (slot / SLOTS, slot % SLOTS);
            if away > 0 {
                lines[line - 1].0[7] |= 1 << 63;
            }
            lines[line].0[slot] = Self::part(seeds[0].0, rest, away) << shift | value >> LOW;
            lines[line].0[7] |= (value & low(LOW)) << (LOW * slot as u32);
        });
        Some(Index {
            table: Self {
                lines,
                bits: input.bits,
                homes,
                rest,
                shift,
            },
            lists,
            records: input.records.clone(),
            bits: input.bits,
        })
    }

    #[inline(always)]
    fn part(code: u64, rest: u32, away: usize) -> u64 {
        (code & ((1 << rest) - 1) | (away as u64) << rest) + 1
    }
}

impl Table for Seven {
    type Line = Line;
    type Place = Value;
    #[inline(always)]
    fn home(&self, code: u64) -> usize {
        home(code, self.bits, self.homes)
    }
    #[inline(always)]
    fn line(&self, line: usize) -> &Line {
        &self.lines[line]
    }
    #[inline(always)]
    fn touch(line: &Line) -> u64 {
        line.0[0]
    }
    #[inline(always)]
    fn probe(&self, code: u64, home: usize, away: usize) -> (Option<Value>, bool) {
        let Line(words) = &self.lines[home + away];
        let part = Self::part(code, self.rest, away);
        let mut found = 0;
        for (i, word) in words[..SLOTS].iter().enumerate() {
            found |= u32::from(word >> self.shift == part) << i;
        }
        let place = (found != 0).then(|| {
            let slot = found.trailing_zeros() & 7;
            let high = words[slot as usize] & low(self.shift);
            Value(high << LOW | words[7] >> (LOW * slot) & low(LOW))
        });
        (place, words[7] >> 63 != 0)
    }
    #[inline(always)]
    fn raw(&self, code: u64, home: usize, away: usize) -> (u64, bool) {
        let Line(words) = &self.lines[home + away];
        let part = Self::part(code, self.rest, away);
        let mut found = 0;
        for (i, word) in words[..SLOTS].iter().enumerate() {
            found |= u32::from(word >> self.shift == part) << i;
        }
        let slot = found.trailing_zeros() & 7;
        let place =
            (words[slot as usize] & low(self.shift)) << LOW | words[7] >> (LOW * slot) & low(LOW);
        (
            if found == 0 { u64::MAX } else { place },
            words[7] >> 63 != 0,
        )
    }
    #[inline(always)]
    fn is_list(raw: u64) -> bool {
        raw & 3 == 3
    }
    #[inline(always)]
    fn start(raw: u64) -> usize {
        (raw >> 2) as usize
    }
    #[inline(always)]
    fn seed(raw: u64) -> u64 {
        raw
    }
}
