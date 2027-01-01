//! The edges into every row, 128 rows in a cache line, and the rows that were cut.
//!
//! An edge goes from a row to one whose key begins with what follows the first base of its own.
//! In the order of the targets, the edges of one base come from rows in order. Several targets
//! can have the same source, so each edge can be the first one of its source, the last one, or
//! both. Most rows have one base in front, by an edge that is both.
//!
//! A search goes from rows `low..high` to the sources of their edges with a base. The first
//! source has as many before it as there are last edges before `low`, and the end is found from
//! the first edges before `high`. Both are counted from the middle of a line.
//!
//! Files contain the lines. A change to them needs a new version of the format.

use super::keys::Edges;
use core::array;

/// Rows in each line.
pub(super) const ROWS: usize = 128;
const HALF: usize = ROWS / 2;

/// Entries in a line, without the flags.
const ENTRIES: usize = 7;
/// Instead of an entry. No row has the number that it seems to have.
const NONE: u16 = 511 << 7;

/// Flags: a bit for each base, if the source of its last edge before the middle goes on
/// behind it, then these.
const DENSE: u16 = 1 << 4;
const CUT: u16 = 1 << 5;

/// What to count: bits of an entry to skip.
const FIRST: u32 = 0;
const LAST: u32 = 2;

/// The edges into 128 rows.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Line {
    /// For each base the row behind the sources of edges before the middle of the line.
    middle: [u32; 4],
    /// The low and the high bit of one base for each row, as if it had one edge, which is the
    /// first and the last one of its source. Rows behind the last one have A. A row without an
    /// edge has a base whose next edge is the first one of its source.
    low: [u64; 2],
    high: [u64; 2],
    /// What the bits get wrong, except in the last row, which no count includes. From the
    /// highest bit down: base, row, then one more than how many last edges and how many first
    /// ones to add. A dense line has the position of its [`Bits`] here instead. The flags are
    /// the last one. They look like [`NONE`].
    entries: [u16; ENTRIES + 1],
}

/// For each base of a dense line the rows that have a first edge, or a last one.
#[derive(Clone, Copy)]
#[repr(align(64))]
pub(super) struct Bits([[u64; 2]; 4]);

const _: () = assert!(size_of::<Line>() == 64 && size_of::<Bits>() == 64);

impl Line {
    pub(super) fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        let (middle, rest) = bytes.split_at_mut(16);
        let (bits, entries) = rest.split_at_mut(32);
        for (to, row) in middle.as_chunks_mut().0.iter_mut().zip(self.middle) {
            *to = row.to_le_bytes();
        }
        let words = self.low.iter().chain(&self.high);
        for (to, word) in bits.as_chunks_mut().0.iter_mut().zip(words) {
            *to = word.to_le_bytes();
        }
        for (to, entry) in entries.as_chunks_mut().0.iter_mut().zip(self.entries) {
            *to = entry.to_le_bytes();
        }
        bytes
    }

    pub(super) fn from_bytes(bytes: &[u8; 64]) -> Self {
        let (rows, words) = (bytes.as_chunks().0, bytes.as_chunks().0);
        let entries = bytes.as_chunks().0;
        Self {
            middle: array::from_fn(|i| u32::from_le_bytes(rows[i])),
            low: array::from_fn(|i| u64::from_le_bytes(words[2 + i])),
            high: array::from_fn(|i| u64::from_le_bytes(words[4 + i])),
            entries: array::from_fn(|i| u16::from_le_bytes(entries[24 + i])),
        }
    }

    #[inline(always)]
    fn flags(&self) -> u16 {
        self.entries[ENTRIES]
    }

    fn bits(&self) -> usize {
        self.entries[0] as usize | (self.entries[1] as usize) << 16
    }
}

impl Bits {
    pub(super) fn to_bytes(self) -> [u8; 64] {
        let mut bytes = [0; 64];
        for (to, word) in bytes
            .as_chunks_mut()
            .0
            .iter_mut()
            .zip(self.0.as_flattened())
        {
            *to = word.to_le_bytes();
        }
        bytes
    }

    pub(super) fn from_bytes(bytes: &[u8; 64]) -> Self {
        let words = bytes.as_chunks().0;
        let word = |base, half| u64::from_le_bytes(words[2 * base + half]);
        Self(array::from_fn(|base| {
            array::from_fn(|half| word(base, half))
        }))
    }
}

#[derive(Clone)]
pub(super) struct Lines {
    /// One for every 128 rows, and one that can be empty for the end of all rows.
    pub(super) lines: Vec<Line>,
    /// For each dense line the first edges, then the last ones.
    pub(super) dense: Vec<Bits>,
    /// For each base the rows with an edge that is not the first one of its source.
    pub(super) later: [Vec<u32>; 4],
    /// The first row that begins with each base, and the number of rows.
    first: [u32; 5],
    /// The cut rows in order, and the length of the key of each.
    pub(super) cuts: Vec<u32>,
    pub(super) lens: Vec<u32>,
}

impl Lines {
    /// From the edges and the cut rows with the lengths of their keys.
    pub(super) fn new(edges: &Edges, cuts: Vec<u32>, lens: Vec<u32>) -> Self {
        let rows = edges.edges.len();
        let first = edges.begin;
        let mut behind: [u32; 4] = array::from_fn(|base| first[base]);
        let (mut dense, mut later) = (Vec::new(), <[Vec<u32>; 4]>::default());
        let mut entries = Vec::new();
        let lines = (0..=rows / ROWS).map(|number| {
            let mut line = Line {
                middle: [0; 4],
                low: [0; 2],
                high: [0; 2],
                entries: [NONE; ENTRIES + 1],
            };
            let mut bits = [Bits([[0; 2]; 4]); 2];
            entries.clear();
            for i in 0..ROWS {
                let row = ROWS * number + i;
                let (half, bit) = (i / HALF, 1 << (i % HALF));
                let at = edges.edges.get(row);
                if i == HALF {
                    line.middle = behind;
                    let goes_on = at.map_or(0, |at| !at >> 4);
                    line.entries[ENTRIES] |= u16::from(goes_on);
                }
                let Some(at) = at else {
                    // The bits of this row say that it has an edge with A. It counts, or
                    // counting down from the middle would take it off.
                    behind[0] += 1;
                    bits.iter_mut().for_each(|bits| bits.0[0][half] |= bit);
                    continue;
                };
                // Whether the next edge with each base is the first one of its source, from
                // this row on and from the next one on.
                let (edge, new) = (at & 15, at >> 4);
                let next = edges.edges.get(row + 1).map_or(15, |at| at >> 4);
                let (firsts, lasts) = (edge & new, edge & next);
                let base = if edge != 0 { edge } else { new }.trailing_zeros();
                if base > 3 {
                    line.entries[ENTRIES] |= DENSE;
                }
                line.low[half] |= bit * u64::from(base & 1);
                line.high[half] |= bit * u64::from(base >> 1 & 1);
                for other in 0..4u8 {
                    let (is_first, is_last) = (firsts >> other & 1, lasts >> other & 1);
                    let c = usize::from(other);
                    behind[c] += u32::from(is_first);
                    bits[0].0[c][half] |= bit * u64::from(is_first);
                    bits[1].0[c][half] |= bit * u64::from(is_last);
                    if edge & !new & 1 << other != 0 {
                        later[c].push(row as u32);
                    }
                    let counted = u8::from(u32::from(other) == base);
                    let (first, last) = (is_first + 1 - counted, is_last + 1 - counted);
                    if (first, last) != (1, 1) && i < ROWS - 1 {
                        let place = (c << 7 | i) as u16;
                        entries.push(place << 7 | u16::from(last << 2 | first));
                    }
                }
            }
            if entries.len() > ENTRIES {
                line.entries[ENTRIES] |= DENSE;
            }
            if line.flags() & DENSE != 0 {
                (line.entries[0], line.entries[1]) =
                    (dense.len() as u16, (dense.len() >> 16) as u16);
                dense.extend(bits);
            } else {
                line.entries[..entries.len()].copy_from_slice(&entries);
            }
            line
        });
        let mut lines: Vec<_> = lines.collect();
        for &row in &cuts {
            lines[row as usize / ROWS].entries[ENTRIES] |= CUT;
        }
        dense.shrink_to_fit();
        later.iter_mut().for_each(Vec::shrink_to_fit);
        Self {
            lines,
            dense,
            later,
            first,
            cuts,
            lens,
        }
    }

    pub(super) fn rows(&self) -> usize {
        self.first[4] as usize
    }

    /// The rows that begin with `base`.
    #[inline(always)]
    pub(super) fn one(&self, base: usize) -> (usize, usize) {
        (self.first[base] as usize, self.first[base + 1] as usize)
    }

    /// The first row of `base`, and one more for each first or last edge before `row`. Also
    /// whether the row surely has an edge with that base, and the flags of its line.
    #[inline(always)]
    fn count<const EDGE: u32>(&self, base: usize, row: usize) -> (u32, bool, u16) {
        let (line, i) = (&self.lines[row / ROWS], row % ROWS);
        let (half, bit) = (i / HALF, i % HALF);
        let flags = line.flags();
        // All ones before the middle, where what comes from the row on is taken off.
        let down = (half as u64).wrapping_sub(1);
        let mask = ((1 << bit) - 1) ^ down;
        // Flip the bits that are zero in the base.
        let low = (base as u64 & 1).wrapping_sub(1);
        let high = (base as u64 >> 1).wrapping_sub(1);
        let same = (line.low[half] ^ low) & (line.high[half] ^ high);
        let (begin, len) = if half == 0 {
            (i, HALF - i)
        } else {
            (HALF, bit)
        };
        let begin = (base << 7 | begin) as u16;
        let mut more = 0u16;
        for entry in line.entries {
            let counted = (entry >> 7).wrapping_sub(begin) < len as u16;
            more = more.wrapping_add((entry >> EDGE & 3).wrapping_sub(1) * u16::from(counted));
        }
        let mut count = (same & mask)
            .count_ones()
            .wrapping_add(more.cast_signed() as u32);
        let mut has = same >> bit & 1 == 1;
        // The rest is always done, so that other lines need no jump.
        if flags & DENSE != 0 {
            let bits = self.dense_bits::<EDGE>(line, base, half);
            (count, has) = ((bits & mask).count_ones(), bits >> bit & 1 == 1);
        }
        let middle = line.middle[base] - u32::from(EDGE == LAST && flags >> base & 1 == 1);
        // Less the count before the middle, plus the count behind it.
        let count = (count ^ down as u32).wrapping_sub(down as u32);
        (middle.wrapping_add(count), has, flags)
    }

    #[cold]
    #[inline(never)]
    fn dense_bits<const EDGE: u32>(&self, line: &Line, base: usize, half: usize) -> u64 {
        self.dense[line.bits() + (EDGE / LAST) as usize].0[base][half]
    }

    /// Read from the lines of some rows, so that they are in the cache soon.
    #[inline(always)]
    pub(super) fn touch(&self, rows: (usize, usize)) -> u32 {
        self.lines[rows.0 / ROWS].middle[0] ^ self.lines[rows.1 / ROWS].middle[0]
    }

    /// The sources of edges with `base` into the rows from `low` to before `high`, of which
    /// there is one. Also whether a row in the line of the first one was cut.
    #[inline(always)]
    pub(super) fn step(&self, base: usize, low: usize, high: usize) -> ((usize, usize), bool) {
        let (from, has, flags) = self.count::<LAST>(base, low);
        let (to, ..) = self.count::<FIRST>(base, high);
        let cut = flags & CUT != 0;
        // Without an edge, both belong to the same next one. So it is none or the source of
        // that, if this is not its first edge.
        if to == from + 1 && !has && !self.has_edge(base, low, high, to) {
            return ((0, 0), cut);
        }
        ((from as usize, to as usize), cut)
    }

    /// Whether there is an edge, if there is one source at most. `to` is the row behind it.
    #[inline(never)]
    fn has_edge(&self, base: usize, low: usize, high: usize, to: u32) -> bool {
        if self.count::<FIRST>(base, low).0 < to {
            return true;
        }
        let later = &self.later[base];
        let next = later.partition_point(|&row| (row as usize) < low);
        later.get(next).is_some_and(|&row| (row as usize) < high)
    }

    /// The source of the only edge into a row.
    #[inline(always)]
    pub(super) fn source(&self, row: usize) -> usize {
        let (line, half, bit) = (&self.lines[row / ROWS], row % ROWS / HALF, row % HALF);
        let base = (line.low[half] >> bit & 1) | (line.high[half] >> bit & 1) << 1;
        self.count::<LAST>(base as usize, row).0 as usize
    }

    /// Whether the line of a row says that one in it was cut.
    #[inline(always)]
    pub(super) fn may_be_cut(&self, row: usize) -> bool {
        self.lines[row / ROWS].flags() & CUT != 0
    }

    /// Whether a row was cut and its key has fewer bases than were `read`.
    #[cold]
    #[inline(never)]
    pub(super) fn is_short(&self, row: usize, read: usize) -> bool {
        let found = self.cuts.binary_search(&(row as u32));
        found.is_ok_and(|i| (self.lens[i] as usize) < read)
    }

    pub(super) fn bytes(&self) -> usize {
        let later: usize = self.later.iter().map(Vec::len).sum();
        64 * (self.lines.len() + self.dense.len()) + 4 * (later + 2 * self.cuts.len())
    }
}
