//! Places of all records in one range of 32 bits, for every index.
//!
//! Records lie one behind the other. Each begins behind the last place in use of the one
//! before.

/// Where a record begins, and the low half of its number. They are side by side because
/// whoever finds the record of a place needs both. So the number takes no further read from
/// memory, which would be the slowest part if there are many short records.
#[derive(Clone, Copy)]
pub(crate) struct Entry {
    pub(crate) begin: u32,
    id: u32,
}

/// The entries of all records, in order.
#[derive(Clone, Default)]
pub(crate) struct Entries {
    low: Vec<Entry>,
    /// The high halves of the numbers. All behind the end are zero, so it is empty for numbers
    /// that fit 32 bits.
    high: Vec<u32>,
}

impl Entries {
    /// Entries without numbers, from a file that has these separately.
    pub(crate) fn from_begins(low: Vec<Entry>) -> Self {
        let high = Vec::new();
        Self { low, high }
    }

    pub(crate) fn len(&self) -> usize {
        self.low.len()
    }

    /// To write the begins.
    pub(crate) fn low(&self) -> &[Entry] {
        &self.low
    }

    pub(crate) fn push(&mut self, begin: u32, id: u64) {
        self.low.push(Entry { begin, id: 0 });
        self.set_id(self.len() - 1, id);
    }

    pub(crate) fn set_id(&mut self, index: usize, id: u64) {
        self.low[index].id = id as u32;
        let high = (id >> 32) as u32;
        if high != 0 {
            self.high.resize(self.low.len(), 0);
            self.high[index] = high;
        }
    }

    #[inline]
    pub(crate) fn id(&self, index: usize) -> u64 {
        let high = self
            .high
            .get(index)
            .map_or(0, |&high| u64::from(high) << 32);
        high | u64::from(self.low[index].id)
    }

    pub(crate) fn ids(&self) -> impl Iterator<Item = u64> {
        (0..self.len()).map(|index| self.id(index))
    }
}

impl From<u32> for Entry {
    fn from(begin: u32) -> Self {
        Self { begin, id: 0 }
    }
}

/// Records with something in them, as they come.
#[derive(Default)]
pub(crate) struct RecordsBuilder {
    entries: Entries,
    last: Option<usize>,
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
        if self.last != Some(record) {
            self.next(record);
        }
        let place = self.begin.saturating_add(start as u64);
        self.end = self.end.max(place.saturating_add(1));
        place
    }

    #[cold]
    fn next(&mut self, record: usize) {
        assert!(
            self.last.is_none_or(|last| last < record),
            "the records are not in order"
        );
        self.begin = self.end;
        self.entries.push(self.begin as u32, record as u64);
        self.last = Some(record);
    }

    /// `None` if there are more than 2^32 places.
    pub(crate) fn finish(self) -> Option<Records> {
        Records::find(self.entries, self.end)
    }
}

/// Finds the record of a place.
#[derive(Clone)]
pub(crate) struct Records {
    pub(crate) entries: Entries,
    /// Where the last record ends. All places are before it.
    pub(crate) end: u64,
    /// The record that a stretch of `1 << shift` places begins in.
    first: Vec<u32>,
    shift: u32,
}

impl Records {
    /// Records from a file. `None` if [`RecordsBuilder`] could not have made them.
    pub(crate) fn new(entries: Entries, end: u64) -> Option<Self> {
        let low = &entries.low;
        // Every record has a place in use, so it is not empty.
        let sound = low.first().is_none_or(|first| first.begin == 0)
            && low.is_sorted_by(|a, b| a.begin < b.begin)
            && entries.ids().is_sorted_by(|a, b| a < b)
            && low
                .last()
                .map_or(end == 0, |last| u64::from(last.begin) < end);
        if sound {
            Self::find(entries, end)
        } else {
            None
        }
    }

    fn find(entries: Entries, end: u64) -> Option<Self> {
        if end > 1 << 32 {
            return None;
        }
        // Few stretches have more than one record, also if all are short.
        let stretches = (2 * entries.len() as u64).max(1 << 12);
        let shift = end.div_ceil(stretches).next_power_of_two().ilog2();
        let mut record = 0;
        let mut first: Vec<_> = (0..=end >> shift)
            .map(|stretch| {
                while let Some(next) = entries.low.get(record + 1)
                    && u64::from(next.begin) <= stretch << shift
                {
                    record += 1;
                }
                record as u32
            })
            .collect();
        // Also for records that begin within the last stretch.
        first.push(entries.len().saturating_sub(1) as u32);
        Some(Self {
            entries,
            end,
            first,
            shift,
        })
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
            let others = &self.entries.low[low + 1..=high];
            low + others.partition_point(|entry| entry.begin <= place)
        };
        let begin = self.entries.low[record].begin;
        (self.entries.id(record) as usize, (place - begin) as usize)
    }
}
