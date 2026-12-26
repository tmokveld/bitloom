//! Where some of the rows are. The others are found from these.

use super::fronts::below;

/// Every place that is a multiple of this is stored.
pub(super) const STEP: u32 = 32;
/// Rows in each line of marks.
pub(super) const ROWS: usize = 64 * 8 - COUNT;
/// Bits for the number of marks before a line.
const COUNT: usize = 32;

/// First how many rows before this line are marked, then a bit for each row.
#[derive(Clone, Copy)]
#[repr(align(64))]
struct Marks([u64; 8]);

const _: () = assert!(size_of::<Marks>() == 64);

#[derive(Clone)]
pub(super) struct Places {
    marks: Vec<Marks>,
    /// The places of the marked rows in order.
    places: Vec<u32>,
}

impl Places {
    /// From the place of each row, `None` if its suffix does not begin with a base.
    pub(super) fn new(rows: impl ExactSizeIterator<Item = Option<u32>>) -> Self {
        let lines = rows.len().div_ceil(ROWS);
        let mut rows = rows;
        let mut places = Vec::with_capacity(rows.len() / STEP as usize + 1);
        let marks = (0..lines).map(|_| {
            let mut marks = [places.len() as u64, 0, 0, 0, 0, 0, 0, 0];
            for (i, place) in (COUNT..).zip(rows.by_ref().take(ROWS)) {
                if let Some(place) = place
                    && place.is_multiple_of(STEP)
                {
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
