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
#[derive(Clone, Copy, Eq, PartialEq)]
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
#[derive(Clone, Copy, Default, Eq, PartialEq)]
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

    /// A line with the edges into some rows, which are as [`Edges`] has them. `next` says what
    /// is new behind these rows, and `behind` has for each base the row behind the sources so
    /// far, which are counted on. If the line is dense, its bits are to be at `dense`.
    fn new(
        edges: &[u8],
        next: u8,
        behind: &mut [u32; 4],
        dense: usize,
    ) -> (Self, Option<[Bits; 2]>) {
        let mut line = Self {
            middle: [0; 4],
            low: [0; 2],
            high: [0; 2],
            entries: [NONE; ENTRIES + 1],
        };
        let mut bits = [Bits::default(); 2];
        let mut count = 0;
        for i in 0..ROWS {
            let (half, bit) = (i / HALF, 1 << (i % HALF));
            let at = edges.get(i);
            if i == HALF {
                line.middle = *behind;
                let goes_on = at.map_or(0, |at| !at >> 4);
                line.entries[ENTRIES] |= u16::from(goes_on);
            }
            let Some(at) = at else {
                // The bits of this row say that it has an edge with A. It counts, or counting
                // down from the middle would take it off.
                behind[0] = behind[0].wrapping_add(1);
                bits.iter_mut().for_each(|bits| bits.0[0][half] |= bit);
                continue;
            };
            // Whether the next edge with each base is the first one of its source, from this
            // row on and from the next one on.
            let (edge, new) = (at & 15, at >> 4);
            let next = edges.get(i + 1).map_or(next, |at| at >> 4);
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
                behind[c] = behind[c].wrapping_add(u32::from(is_first));
                bits[0].0[c][half] |= bit * u64::from(is_first);
                bits[1].0[c][half] |= bit * u64::from(is_last);
                let counted = u8::from(u32::from(other) == base);
                let (first, last) = (is_first + 1 - counted, is_last + 1 - counted);
                if (first, last) != (1, 1) && i < ROWS - 1 {
                    if count < ENTRIES {
                        let place = (c << 7 | i) as u16;
                        line.entries[count] = place << 7 | u16::from(last << 2 | first);
                    }
                    count += 1;
                }
            }
        }
        if count > ENTRIES {
            line.entries[ENTRIES] |= DENSE;
        }
        if line.flags() & DENSE == 0 {
            return (line, None);
        }
        line.entries[..ENTRIES].fill(NONE);
        (line.entries[0], line.entries[1]) = (dense as u16, (dense >> 16) as u16);
        (line, Some(bits))
    }

    /// For each base the rows that have a first edge, where nothing is known about the last
    /// row. `dense` has the bits of dense lines.
    fn firsts(&self, dense: &[Bits]) -> Option<[[u64; 2]; 4]> {
        if self.flags() & DENSE != 0 {
            return dense.get(self.bits()).map(|bits| bits.0);
        }
        let mut firsts = array::from_fn(|base: usize| {
            let flip = |bit: usize| (base as u64 >> bit & 1).wrapping_sub(1);
            array::from_fn(|half| (self.low[half] ^ flip(0)) & (self.high[half] ^ flip(1)))
        });
        for entry in self.entries.iter().filter(|&entry| entry >> 7 != NONE >> 7) {
            let (base, row) = (usize::from(entry >> 14), usize::from(entry >> 7 & 127));
            let word: &mut u64 = &mut firsts[base][row / HALF];
            match entry >> FIRST & 3 {
                0 => *word &= !(1 << (row % HALF)),
                1 => (),
                _ => *word |= 1 << (row % HALF),
            }
        }
        Some(firsts)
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

/// What a file has of [`Lines`].
pub(super) struct Parts {
    pub(super) lines: Vec<Line>,
    pub(super) dense: Vec<Bits>,
    pub(super) later: [Vec<u32>; 4],
    pub(super) cuts: Vec<u32>,
    pub(super) lens: Vec<u32>,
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
        let (edges, first) = (&edges.edges, edges.begin);
        let mut behind: [u32; 4] = array::from_fn(|base| first[base]);
        let mut dense = Vec::new();
        let lines = (0..=edges.len() / ROWS).map(|number| {
            let begin = number * ROWS;
            let end = edges.len().min(begin + ROWS);
            let next = edges.get(end).map_or(15, |at| at >> 4);
            let (line, bits) = Line::new(&edges[begin..end], next, &mut behind, dense.len());
            dense.extend(bits.into_iter().flatten());
            line
        });
        let mut lines: Vec<_> = lines.collect();
        for &row in &cuts {
            lines[row as usize / ROWS].entries[ENTRIES] |= CUT;
        }
        dense.shrink_to_fit();
        let later = array::from_fn(|base| {
            let rows = edges.iter().zip(0..);
            let later = rows.filter(|(at, _)| (*at & !(*at >> 4)) >> base & 1 == 1);
            let mut later: Vec<_> = later.map(|(_, row)| row).collect();
            later.shrink_to_fit();
            later
        });
        Self {
            lines,
            dense,
            later,
            first,
            cuts,
            lens,
        }
    }

    /// From a file with the edges into `rows` rows. Calls `visit` with each row, the last one
    /// first, and the bases in front of it, a bit for each.
    ///
    /// `None` unless all parts are as [`new`](Self::new) makes them from edges that lead to
    /// every row but the first one. Then every search stays within the rows.
    pub(super) fn from_file(
        parts: Parts,
        rows: usize,
        mut visit: impl FnMut(usize, u8),
    ) -> Option<Self> {
        let Parts {
            lines,
            dense,
            later,
            cuts,
            lens,
        } = parts;
        let inside = cuts.iter().all(|&cut| 0 < cut && (cut as usize) < rows);
        if !inside || !cuts.is_sorted_by(|a, b| a < b) || lines.len() != rows / ROWS + 1 {
            return None;
        }
        // Every line is made again from what it says, from the last one to the first, since a
        // row without an edge depends on the next edges. What is left of each list:
        let mut later_left: [&[u32]; 4] = array::from_fn(|base| &later[base][..]);
        let (mut cuts_left, mut dense_left) = (&cuts[..], dense.len());
        // What is new behind the rows so far, and for each base the row behind the sources of
        // all edges before them.
        let mut next = 15;
        let mut behind = None;
        let mut last = [0; 4];
        for (number, line) in lines.iter().enumerate().rev() {
            let begin = number * ROWS;
            let used = (rows - begin).min(ROWS);
            let mut firsts = line.firsts(&dense)?;
            let to_last =
                |base: usize, half: u64| line.middle[base].wrapping_add(half.count_ones());
            let end = match behind {
                // The last row of the last line is not in use.
                None => {
                    last = array::from_fn(|base| to_last(base, firsts[base][1]));
                    last
                }
                // The last row has what the count of the next line has more.
                Some(end) => {
                    let end: [u32; 4] = end;
                    for (base, [_, half]) in firsts.iter_mut().enumerate() {
                        *half &= u64::MAX >> 1;
                        let more = end[base].wrapping_sub(to_last(base, *half));
                        if more > 1 {
                            return None;
                        }
                        *half |= u64::from(more) << (HALF - 1);
                    }
                    end
                }
            };
            let mut edges = [0; ROWS];
            let after = next;
            for i in (0..used).rev() {
                let first = |base: usize| (firsts[base][i / HALF] >> (i % HALF) & 1) as u8;
                let new = (0..4).fold(0, |new, base| new | first(base) << base);
                let mut edge = new;
                for (base, left) in later_left.iter_mut().enumerate() {
                    if let Some((&row, rest)) = left.split_last()
                        && row as usize == begin + i
                    {
                        // One that is also the first edge makes a difference below.
                        edge |= 1 << base;
                        *left = rest;
                        if new >> base & 1 == 1 {
                            return None;
                        }
                    }
                }
                next = new | next & !edge;
                edges[i] = edge | next << 4;
                visit(begin + i, edge);
            }
            let start = array::from_fn(|base| {
                let [low, high] = firsts[base].map(u64::count_ones);
                end[base].wrapping_sub(low + high)
            });
            let mut again = start;
            let (mut made, bits) = Line::new(
                &edges[..used],
                after,
                &mut again,
                dense_left.wrapping_sub(2),
            );
            if let Some(bits) = bits {
                dense_left = dense_left.checked_sub(2)?;
                if dense[dense_left..dense_left + 2] != bits {
                    return None;
                }
            }
            while let Some((&row, rest)) = cuts_left.split_last()
                && row as usize >= begin
            {
                made.entries[ENTRIES] |= CUT;
                cuts_left = rest;
            }
            if made != *line || again != end {
                return None;
            }
            behind = Some(start);
        }
        let [a, c, g, t] = behind?;
        let first = [a, c, g, t, rows as u32];
        // Rows that are not in use count as A.
        last[0] = last[0].wrapping_sub((lines.len() * ROWS - rows) as u32);
        // The first edge with each base is new, and the rows of each base end where those of
        // the next one begin.
        let sound = next == 15
            && a == 1
            && last == first[1..]
            && first.is_sorted()
            && dense_left == 0
            && later_left.iter().all(|left| left.is_empty());
        sound.then_some(Self {
            lines,
            dense,
            later,
            first,
            cuts,
            lens,
        })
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
