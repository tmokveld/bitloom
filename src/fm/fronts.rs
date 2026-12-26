//! Which base is in front of each row, and how often each base is in front of earlier rows.
//!
//! The rows are the suffixes of the text in order, with the empty one as row 0. The first
//! rows are those that do not begin with a base: the empty suffix, then one for each
//! separator. Rows that begin with A, C, G and T follow.
//!
//! No base is in front of a row whose suffix begins with a run. There are as many of these
//! as runs. They are stored as A, and `runs` lists them, so that they can be taken off again.
//!
//! Files contain the lines. A change to them needs a new version of the format.

use core::array;

const WORDS: usize = 3;
/// Rows in each line.
pub(super) const ROWS: usize = 64 * WORDS;

/// The least alignment with which each lies in one cache line.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Line {
    /// The row that the next suffix with each base in front leads to: the first row that
    /// begins with the base, and one more for each time it is in front before this line.
    next: [u32; 4],
    /// The low and the high bit of the base in front of each row.
    low: [u64; WORDS],
    high: [u64; WORDS],
}

const _: () = assert!(size_of::<Line>() == 64);

impl Line {
    pub(super) fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        let (next, planes) = bytes.split_at_mut(16);
        for (to, row) in next.as_chunks_mut().0.iter_mut().zip(self.next) {
            *to = row.to_le_bytes();
        }
        let words = self.low.iter().chain(&self.high);
        for (to, word) in planes.as_chunks_mut().0.iter_mut().zip(words) {
            *to = word.to_le_bytes();
        }
        bytes
    }

    pub(super) fn from_bytes(bytes: &[u8; 64]) -> Self {
        let (rows, words) = (bytes.as_chunks().0, bytes.as_chunks().0);
        let word = |i: usize| u64::from_le_bytes(words[i]);
        Self {
            next: array::from_fn(|i| u32::from_le_bytes(rows[i])),
            low: array::from_fn(|i| word(2 + i)),
            high: array::from_fn(|i| word(2 + WORDS + i)),
        }
    }

    /// How often each base is stored in the first `rows` rows. `None` if another one has a bit.
    fn counts(&self, rows: usize) -> Option<[u32; 4]> {
        let (mut counts, mut unused) = ([0; 4], 0);
        for (word, (&low, &high)) in self.low.iter().zip(&self.high).enumerate() {
            let used = below(rows.saturating_sub(64 * word));
            unused |= (low | high) & !used;
            let bases = [used & !low & !high, low & !high, !low & high, low & high];
            for (count, base) in counts.iter_mut().zip(bases) {
                *count += base.count_ones();
            }
        }
        (unused == 0).then_some(counts)
    }
}

#[derive(Clone)]
pub(super) struct Fronts {
    pub(super) lines: Vec<Line>,
    /// The first row that begins with each base, and the number of rows.
    first: [u32; 5],
    /// The first four of these together.
    sum: usize,
    /// The rows without a base in front in order, then one behind the last row.
    pub(super) runs: Vec<u32>,
}

/// What is in front of a row.
pub(super) enum Front {
    /// A base. With it, the suffix is this row.
    Row(usize),
    /// Nothing. A run begins here, with this number in the order of the rows.
    Run(usize),
}

impl Fronts {
    /// From the symbol in front of each row: 0 for none, 1 to 4 for A, C, G and T.
    pub(super) fn new(fronts: impl ExactSizeIterator<Item = u8>) -> Self {
        let rows = fronts.len();
        let mut fronts = fronts.enumerate();
        let mut runs = Vec::new();
        let mut counts = [0; 4];
        // The last line can be empty. It is there for the end of all rows.
        let lines = (0..=rows / ROWS).map(|_| {
            let mut line = Line {
                next: counts,
                low: [0; WORDS],
                high: [0; WORDS],
            };
            for (i, (row, front)) in fronts.by_ref().take(ROWS).enumerate() {
                if let Some(base) = front.checked_sub(1) {
                    counts[usize::from(base)] += 1;
                    line.low[i / 64] |= u64::from(base & 1) << (i % 64);
                    line.high[i / 64] |= u64::from(base >> 1) << (i % 64);
                } else {
                    runs.push(row as u32);
                }
            }
            line
        });
        let mut lines: Vec<_> = lines.collect();
        let mut first = [runs.len() as u32; 5];
        for base in 0..4 {
            first[base + 1] = first[base] + counts[base];
        }
        debug_assert_eq!(first[4] as usize, rows);
        for line in &mut lines {
            for (next, first) in line.next.iter_mut().zip(first) {
                *next += first;
            }
        }
        runs.push(rows as u32);
        runs.shrink_to_fit();
        Self::with(lines, runs, first)
    }

    /// With `first` as the first row that begins with each base, and the number of rows.
    fn with(lines: Vec<Line>, runs: Vec<u32>, first: [u32; 5]) -> Self {
        let sum = first[..4]
            .iter()
            .fold(0, |sum: usize, &first| sum.wrapping_add(first as usize));
        Self {
            lines,
            first,
            sum,
            runs,
        }
    }

    /// From a file, with the row of each run. Then ask [`is_sound`](Self::is_sound).
    pub(super) fn from_file(lines: Vec<Line>, mut runs: Vec<u32>, rows: usize) -> Self {
        runs.reserve_exact(2);
        if runs.is_empty() {
            // There is no base, but still the row of the empty suffix.
            runs.push(0);
        }
        runs.push(rows as u32);
        let [a, c, g, t] = lines[0].next;
        Self::with(lines, runs, [a, c, g, t, rows as u32])
    }

    pub(super) fn rows(&self) -> usize {
        self.first[4] as usize
    }

    /// Whether the numbers in all lines agree with their bits and with `runs`. Then every row
    /// that can be asked for leads to another one, or to a run.
    pub(super) fn is_sound(&self) -> bool {
        let [a, c, g, t, rows] = self.first;
        if !self.runs.is_sorted_by(|a, b| a < b) {
            return false;
        }
        let mut next = [a, c, g, t];
        let (mut runs, mut sound) = (&self.runs[..], true);
        for (line, begin) in self.lines.iter().zip((0..).step_by(ROWS)) {
            sound &= line.next == next;
            let Some(counts) = line.counts(ROWS.min(rows as usize - begin)) else {
                return false;
            };
            for (next, count) in next.iter_mut().zip(counts) {
                *next = next.wrapping_add(count);
            }
            // Earlier lines have taken all runs before this one.
            while runs[0] < rows && runs[0] as usize - begin < ROWS {
                let i = runs[0] as usize - begin;
                // It has to be stored as A, and is none.
                sound &= (line.low[i / 64] | line.high[i / 64]) >> (i % 64) & 1 == 0;
                next[0] = next[0].wrapping_sub(1);
                runs = &runs[1..];
            }
        }
        // The rows of each base end where those of the next one begin. All but the runs have a
        // base in front, so this also means that A begins behind as many rows as there are runs.
        sound && next == [c, g, t, rows]
    }

    /// The rows that begin with `base`.
    #[inline(always)]
    pub(super) fn one(&self, base: usize) -> (usize, usize) {
        (self.first[base] as usize, self.first[base + 1] as usize)
    }

    /// The rows that begin with `base` and go on as `rows` do. From the first and the end.
    #[inline(always)]
    pub(super) fn extend(&self, base: usize, rows: (usize, usize)) -> (usize, usize) {
        (self.longer(base, rows.0), self.longer(base, rows.1))
    }

    /// The row whose suffix is one base longer than that of `row`.
    #[inline(always)]
    pub(super) fn front(&self, row: usize) -> Front {
        let (line, i) = (&self.lines[row / ROWS], row % ROWS);
        let bit = |plane: &[u64; WORDS]| (plane[i / 64] >> (i % 64) & 1) as usize;
        let base = bit(&line.low) | bit(&line.high) << 1;
        if base == 0 {
            let run = self.runs_before(line, row - i) + self.runs_in(line, row - i, row);
            if self.runs[run] as usize == row {
                return Front::Run(run);
            }
        }
        Front::Row(self.longer(base, row))
    }

    /// The first row that begins with `base`, and one more for each row before `row` with it in
    /// front. If it is in front of `row` too, this is the row of that longer suffix.
    #[inline(always)]
    fn longer(&self, base: usize, row: usize) -> usize {
        let (line, i) = (&self.lines[row / ROWS], row % ROWS);
        // Flip the bits that are zero in the base.
        let low = (base as u64 & 1).wrapping_sub(1);
        let high = (base as u64 >> 1).wrapping_sub(1);
        let mut longer = line.next[base] as usize;
        for word in 0..WORDS {
            let same = (line.low[word] ^ low) & (line.high[word] ^ high);
            longer += (same & below(i.saturating_sub(64 * word))).count_ones() as usize;
        }
        if base == 0 {
            longer -= self.runs_in(line, row - i, row);
        }
        longer
    }

    /// Rows without a base in front before the line, which begins with row `begin`. That is
    /// what its counts leave over.
    #[inline(always)]
    fn runs_before(&self, line: &Line, begin: usize) -> usize {
        // The sums can wrap in 32 bits, but their difference is right.
        let rows = begin.wrapping_add(self.sum);
        line.next
            .iter()
            .fold(rows, |rows, &next| rows.wrapping_sub(next as usize))
    }

    /// Rows without a base in front from `begin`, where the line begins, to before `row`.
    #[inline(always)]
    fn runs_in(&self, line: &Line, begin: usize, row: usize) -> usize {
        let runs = &self.runs[self.runs_before(line, begin)..];
        // Nearly always there is none. The last entry ends the search.
        let mut count = 0;
        while (runs[count] as usize) < row {
            count += 1;
        }
        count
    }
}

/// Ones in the low `bits`, all if there are 64 or more.
#[inline(always)]
pub(super) fn below(bits: usize) -> u64 {
    if bits < 64 { (1 << bits) - 1 } else { u64::MAX }
}
