//! Places of all records in one range of 32 bits.
//!
//! Records lie one behind the other. Each begins behind the last seed of the one before.

/// Records with seeds, as they come.
#[derive(Default)]
pub struct RecordsBuilder {
    begins: Vec<u32>,
    ids: Vec<usize>,
    /// Begin of the last record and end of its seeds. In 64 bits, to notice if there are too
    /// many places.
    begin: u64,
    end: u64,
}

impl RecordsBuilder {
    /// The place of a seed. It fits 32 bits unless [`finish`](Self::finish) fails.
    #[inline]
    pub fn place(&mut self, record: usize, start: usize) -> u64 {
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

    pub fn end(&self) -> u64 {
        self.end
    }

    /// `None` if there are more than 2^32 places.
    pub fn finish(self) -> Option<Records> {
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
            first,
            shift,
        })
    }
}

/// Finds the record of a place.
#[derive(Clone)]
pub struct Records {
    begins: Vec<u32>,
    ids: Vec<usize>,
    /// The record that a stretch of `1 << shift` places begins in.
    first: Vec<u32>,
    shift: u32,
}

impl Records {
    /// Number of the record and start in it.
    #[inline]
    pub fn locate(&self, place: u32) -> (usize, usize) {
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
