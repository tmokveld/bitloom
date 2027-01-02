//! Where some of the rows are. The others are found from these.
//!
//! Files contain all of it. A change needs a new version of the format.

use super::fronts::below;
use core::array;

/// Every place that is a multiple of this is stored.
pub(super) const STEP: u32 = 32;
/// Rows in each line of marks.
pub(super) const ROWS: usize = 64 * 8 - COUNT;
/// Bits for the number of marks before a line.
const COUNT: usize = 32;

/// First how many rows before this line are marked, then a bit for each row.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Marks([u64; 8]);

const _: () = assert!(size_of::<Marks>() == 64);

impl Marks {
    pub(super) fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        for (to, word) in bytes.as_chunks_mut().0.iter_mut().zip(self.0) {
            *to = word.to_le_bytes();
        }
        bytes
    }

    pub(super) fn from_bytes(bytes: &[u8; 64]) -> Self {
        let words = bytes.as_chunks().0;
        Self(array::from_fn(|i| u64::from_le_bytes(words[i])))
    }
}

#[derive(Clone)]
pub(super) struct Places {
    pub(super) marks: Vec<Marks>,
    /// The places of the marked rows in order.
    pub(super) places: Vec<u32>,
}

impl Places {
    /// From the place of each row, `None` if its suffix does not begin with a base.
    pub(super) fn new(rows: impl ExactSizeIterator<Item = Option<u32>>) -> Self {
        Self::store(rows.map(|place| place.filter(|place| place.is_multiple_of(STEP))))
    }

    /// From what to store for each row.
    pub(super) fn store(rows: impl ExactSizeIterator<Item = Option<u32>>) -> Self {
        let lines = rows.len().div_ceil(ROWS);
        let mut rows = rows;
        let mut places = Vec::with_capacity(rows.len() / STEP as usize + 1);
        let marks = (0..lines).map(|_| {
            let mut marks = [places.len() as u64, 0, 0, 0, 0, 0, 0, 0];
            for (i, place) in (COUNT..).zip(rows.by_ref().take(ROWS)) {
                if let Some(place) = place {
                    places.push(place);
                    marks[i / 64] |= 1 << (i % 64);
                }
            }
            Marks(marks)
        });
        let marks = marks.collect();
        places.shrink_to_fit();
        Self { marks, places }
    }

    /// Whether the numbers in all marks agree with their bits, so that every marked row has a
    /// place, and whether places are before `end`.
    pub(super) fn is_sound(&self, rows: usize, end: u64) -> bool {
        let place =
            |sound, &place: &u32| sound & (u64::from(place) < end) & place.is_multiple_of(STEP);
        self.marks_are_sound(rows) && self.places.iter().fold(true, place)
    }

    /// Whether the numbers in all marks agree with their bits, so that every marked row has a
    /// place.
    pub(super) fn marks_are_sound(&self, rows: usize) -> bool {
        let (mut before, mut sound) = (0u64, true);
        for (Marks(marks), begin) in self.marks.iter().zip((0..).step_by(ROWS)) {
            sound &= marks[0] & below(COUNT) == before & below(COUNT);
            let used = COUNT + ROWS.min(rows - begin);
            for (word, &marks) in marks.iter().enumerate() {
                sound &= marks & !below(used.saturating_sub(64 * word)) == 0;
                before += u64::from(marks.count_ones());
            }
            before -= u64::from((marks[0] & below(COUNT)).count_ones());
        }
        sound && before == self.places.len() as u64
    }

    /// Whether a row is marked.
    pub(super) fn has(&self, row: usize) -> bool {
        let i = COUNT + row % ROWS;
        self.marks[row / ROWS].0[i / 64] >> (i % 64) & 1 == 1
    }

    /// The place of a row if it is stored.
    #[inline(always)]
    pub(super) fn get(&self, row: usize) -> Option<u32> {
        let (Marks(marks), i) = (&self.marks[row / ROWS], COUNT + row % ROWS);
        if marks[i / 64] >> (i % 64) & 1 == 0 {
            return None;
        }
        let before = marks[0] & below(COUNT);
        let mut index = before as usize;
        index += (marks[0] >> COUNT & below(i.min(64) - COUNT)).count_ones() as usize;
        for (word, marks) in marks.iter().enumerate().skip(1) {
            index += (marks & below(i.saturating_sub(64 * word))).count_ones() as usize;
        }
        Some(self.places[index])
    }
}
