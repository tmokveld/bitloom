//! Where the starts of some rows are. Those of the others are found from these.
//!
//! Files contain all of it. A change needs a new version of the format.

use super::keys::Rows;
use super::lines::Lines;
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
    /// Store the starts of a row unless they follow from those of another one. `fronts` has the
    /// bases in front of each row, a bit for each. `None` if the numbers exceed 32 bits.
    pub(super) fn new(rows: &Rows, fronts: &[u8], lines: &Lines, end: u32) -> Option<Self> {
        let mut lists = Vec::new();
        let mut fits = true;
        let numbers = (0..rows.len()).map(|row| {
            let starts = rows.of(row);
            let follows = (fronts[row] & 15).is_power_of_two() && {
                let source = rows.of(lines.source(row));
                let free = starts.iter().all(|&start| !start.is_multiple_of(STEP));
                // No start is 0 here.
                free && source
                    .iter()
                    .copied()
                    .eq(starts.iter().map(|start| start - 1))
            };
            match starts {
                // The end, which no pattern reaches.
                [] => None,
                _ if follows => None,
                &[start] => Some(start),
                _ => {
                    let number = u64::from(end) + lists.len() as u64;
                    fits &= number <= u32::MAX.into();
                    lists.push(starts.len() as u32);
                    lists.extend_from_slice(starts);
                    Some(number as u32)
                }
            }
        });
        let places = Places::store(numbers);
        lists.shrink_to_fit();
        fits.then_some(Self { places, lists, end })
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
