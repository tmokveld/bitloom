//! Where the starts of some rows are. Those of the others are found from these.
//!
//! Files contain all of it. A change needs a new version of the format.

use super::rows::{Edges, Rows};
use crate::fm::places::{Places, STEP};

/// The starts of a row.
pub(super) enum Starts<'a> {
    One(u32),
    Several(&'a [u32]),
}

#[derive(Clone)]
pub(super) struct Stored {
    /// For some rows a number. One less than `end` is the only start. Others, less `end`, are
    /// where the starts are in `lists`.
    pub(super) places: Places,
    /// For each of these rows how many starts it has, then these.
    pub(super) lists: Vec<u32>,
    /// The number of places.
    pub(super) end: u32,
}

impl Stored {
    /// Store the starts of a row unless they follow from those of another one. `None` if the
    /// numbers exceed 32 bits.
    pub(super) fn new(rows: &Rows, edges: &Edges, end: u32) -> Option<Self> {
        let mut lists = Vec::new();
        let mut fits = true;
        // For each base the starts of the source of the last edge. That of the next one is the
        // same or the next row.
        let mut sources = edges.at.map(|at| rows.ranges(at));
        let mut source = [const { 0..0 }; 4];
        let mut ranges = rows.ranges(0);
        let numbers = edges.edges.iter().enumerate().map(|(row, &edge)| {
            let mut firsts = edge & edge >> 4 & 15;
            while firsts != 0 {
                let base = firsts.trailing_zeros() as usize;
                firsts &= firsts - 1;
                source[base] = sources[base].next().unwrap_or_default();
            }
            if row == 0 {
                // The end, which no pattern reaches.
                return None;
            }
            let range = ranges.next().unwrap_or_default();
            let starts = || range.clone().map(|at| rows.start(at));
            let follows = (edge & 15).is_power_of_two() && {
                let source = &source[(edge & 15).trailing_zeros() as usize];
                // No start is 0 here.
                source.len() == range.len()
                    && starts().zip(source.clone()).all(|(start, at)| {
                        !start.is_multiple_of(STEP) && rows.start(at) == start - 1
                    })
            };
            if follows {
                return None;
            }
            if range.len() == 1 {
                return Some(rows.start(range.start));
            }
            let number = u64::from(end) + lists.len() as u64;
            fits &= number <= u32::MAX.into();
            lists.push(range.len() as u32);
            lists.extend(starts());
            Some(number as u32)
        });
        let places = Places::store(numbers);
        lists.shrink_to_fit();
        fits.then_some(Self { places, lists, end })
    }

    /// Whether every number that can be asked for has a meaning, and every start is before the
    /// end. Whether they are the right ones is not checked.
    pub(super) fn is_sound(&self, rows: usize) -> bool {
        let (mut at, mut sound) = (0, self.places.marks_are_sound(rows));
        for &number in &self.places.places {
            let Some(list) = number.checked_sub(self.end) else {
                continue;
            };
            // The lists are in the order of the rows, without anything between them.
            let list = list as usize;
            let Some((&len, rest)) = self.lists.get(list..).and_then(<[u32]>::split_first) else {
                return false;
            };
            let Some(starts) = rest.get(..len as usize) else {
                return false;
            };
            sound &= list == at && starts.len() > 1 && starts.is_sorted_by(|a, b| a < b);
            sound &= starts.last().is_some_and(|&last| last < self.end);
            at = list + 1 + starts.len();
        }
        sound && at == self.lists.len()
    }

    /// The starts of a row if they are stored.
    #[inline(always)]
    pub(super) fn get(&self, row: usize) -> Option<u32> {
        self.places.get(row)
    }

    /// What a stored number means.
    #[inline(always)]
    pub(super) fn starts(&self, number: u32) -> Starts<'_> {
        match number.checked_sub(self.end) {
            None => Starts::One(number),
            Some(at) => {
                let list = &self.lists[at as usize..];
                Starts::Several(&list[1..=list[0] as usize])
            }
        }
    }
}
