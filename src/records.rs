//! Places of all records in one range of 32 bits, for every index.
//!
//! Records lie one behind the other. Each begins behind the last place in use of the one
//! before.

/// Records with something in them, as they come.
#[derive(Default)]
pub(crate) struct RecordsBuilder {
    begins: Vec<u32>,
    ids: Vec<usize>,
    /// Begin of the last record and the end of what is in it. In 64 bits, to notice if there
    /// are too many places.
    begin: u64,
    end: u64,
}

impl RecordsBuilder {
    /// The place of a position in a record. It fits 32 bits unless [`finish`](Self::finish)
    /// fails.
    #[inline]
    pub(crate) fn place(&mut self, record: usize, start: usize) -> u64 {
        if self.ids.last() != Some(&record) {
            self.next(record);
        }
        let place = self.begin.saturating_add(start as u64);
        self.end = self.end.max(place.saturating_add(1));
        place
    }

    #[cold]
    fn next(&mut self, record: usize) {
        assert!(
            self.ids.last().is_none_or(|&last| last < record),
            "the records are not in order"
        );
        self.begin = self.end;
        self.begins.push(self.begin as u32);
        self.ids.push(record);
    }

    /// `None` if there are more than 2^32 places.
    pub(crate) fn finish(self) -> Option<Records> {
        if self.end > 1 << 32 {
            return None;
        }
        // Few stretches have more than one record, also if all are short.
        let stretches = (2 * self.ids.len() as u64).max(1 << 12);
        let shift = self.end.div_ceil(stretches).next_power_of_two().ilog2();
        let mut record = 0;
        let mut first: Vec<_> = (0..=self.end >> shift)
            .map(|stretch| {
                while let Some(&begin) = self.begins.get(record + 1)
                    && u64::from(begin) <= stretch << shift
                {
                    record += 1;
                }
                record as u32
            })
            .collect();
        // Also for records that begin within the last stretch.
        first.push(self.ids.len().saturating_sub(1) as u32);
        Some(Records {
            begins: self.begins,
            ids: self.ids,
            end: self.end,
            first,
            shift,
        })
    }
}

/// Finds the record of a place.
#[derive(Clone)]
pub(crate) struct Records {
    pub(crate) begins: Vec<u32>,
    pub(crate) ids: Vec<usize>,
    /// Where the last record ends. All places are before it.
    pub(crate) end: u64,
    /// The record that a stretch of `1 << shift` places begins in.
    first: Vec<u32>,
    shift: u32,
}

impl Records {
    /// Records from a file, with a begin and a number for each. `None` if [`RecordsBuilder`]
    /// could not have made them.
    pub(crate) fn new(begins: Vec<u32>, ids: Vec<usize>, end: u64) -> Option<Self> {
        let begin = u64::from(begins.last().copied().unwrap_or(0));
        // Every record has a place in use, so it is not empty.
        debug_assert_eq!(begins.len(), ids.len());
        let sound = begins.first().is_none_or(|&first| first == 0)
            && begins.is_sorted_by(|a, b| a < b)
            && ids.is_sorted_by(|a, b| a < b)
            && if ids.is_empty() {
                end == 0
            } else {
                begin < end
            };
        let builder = RecordsBuilder {
            begins,
            ids,
            begin,
            end,
        };
        if sound { builder.finish() } else { None }
    }

    /// Number of the record and start in it.
    #[inline]
    pub(crate) fn locate(&self, place: u32) -> (usize, usize) {
        let stretch = (place >> self.shift) as usize;
        let (low, high) = (
            self.first[stretch] as usize,
            self.first[stretch + 1] as usize,
        );
        let record = if low == high {
            low
        } else {
            low + self.begins[low + 1..=high].partition_point(|&begin| begin <= place)
        };
        (self.ids[record], (place - self.begins[record]) as usize)
    }
}
