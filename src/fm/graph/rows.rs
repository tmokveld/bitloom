//! The rows while an index is built: what the key of each shares with the one before, and where
//! it begins. No key is ever spelled.
//!
//! Every row without a mark has the shortest key that tells it from others: one base more than
//! it shares with the row before or behind it, whichever is more. So only marked rows have the
//! length of their key stored.

use super::list::{List, Pool};
use super::text::Text;
use core::ops::Range;
use std::collections::VecDeque;

/// Numbers less than the order, in as few bytes as that takes.
pub(super) enum Shared {
    Bytes(Vec<u8>),
    Halves(Vec<u16>),
    Words(Vec<u32>),
}

impl Shared {
    fn new(order: u32) -> Self {
        match order {
            0..=0x100 => Self::Bytes(Vec::new()),
            0x101..=0x1_0000 => Self::Halves(Vec::new()),
            _ => Self::Words(Vec::new()),
        }
    }

    #[inline(always)]
    fn push(&mut self, shared: u32) {
        match self {
            Self::Bytes(all) => all.push(shared as u8),
            Self::Halves(all) => all.push(shared as u16),
            Self::Words(all) => all.push(shared),
        }
    }

    /// 0 behind the last row.
    #[inline(always)]
    pub(super) fn get(&self, row: usize) -> u32 {
        match self {
            Self::Bytes(all) => all.get(row).copied().unwrap_or(0).into(),
            Self::Halves(all) => all.get(row).copied().unwrap_or(0).into(),
            Self::Words(all) => all.get(row).copied().unwrap_or(0),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Bytes(all) => all.len(),
            Self::Halves(all) => all.len(),
            Self::Words(all) => all.len(),
        }
    }
}

/// Rows in order, each with its starts. The first one is that of the end, which has none.
pub(super) struct Rows {
    /// What each key shares with the one before.
    pub(super) shared: Shared,
    /// The starts of all rows, those of one in order. Each is there once, but in an open row as
    /// often as it has last places.
    starts: List,
    /// A bit for each start, if it is the first one of its row, and one behind the last.
    firsts: Vec<u64>,
    /// The marked rows and the length of the key of each.
    pub(super) cuts: Vec<(u32, u32)>,
    /// The open rows and the length of the key of each, one after the other.
    open: List,
    /// The last place for each start of an open row.
    lasts: List,
}

/// What a row is.
#[derive(Clone)]
pub(super) enum Kind {
    /// Its key needs no more bases.
    Settled,
    /// Its key has so many, and will not get more.
    Cut(u32),
    /// Its key has so many, and still gets more.
    Open {
        len: u32,
        /// Where the last places are, one for each start.
        lasts: Range<usize>,
    },
}

/// A row, but not that of the end.
#[derive(Clone)]
pub(super) struct Row {
    pub(super) number: u32,
    pub(super) shared: u32,
    /// Where its starts are.
    pub(super) starts: Range<usize>,
    pub(super) kind: Kind,
}

impl Rows {
    fn new(order: u32) -> Self {
        let mut shared = Shared::new(order);
        shared.push(0);
        Self {
            shared,
            starts: List::default(),
            firsts: Vec::new(),
            cuts: Vec::new(),
            open: List::default(),
            lasts: List::default(),
        }
    }

    /// The starts of all rows, and the last places of those that are open.
    pub(super) fn lists(&self) -> [&List; 2] {
        [&self.starts, &self.lasts]
    }

    /// How many pairs of a row and a start there are, and in open rows for each last place.
    pub(super) fn pairs(&self) -> usize {
        self.starts.len()
    }

    /// Whether any row is open.
    pub(super) fn are_open(&self) -> bool {
        self.open.len() > 0
    }

    /// All rows but that of the end.
    pub(super) fn all(&self) -> All<'_> {
        All {
            rows: self,
            ranges: self.ranges(0),
            row: 1,
            cut: 0,
            open: 0,
            last: 0,
        }
    }

    pub(super) fn give(self, pool: &mut Pool) {
        for list in [self.starts, self.open, self.lasts] {
            list.give(pool);
        }
    }

    pub(super) fn len(&self) -> usize {
        self.shared.len()
    }

    #[inline(always)]
    fn push(&mut self, shared: u32, starts: &[u32], cut: Option<u32>, pool: &mut Pool) {
        if let Some(len) = cut {
            self.cuts.push((self.len() as u32, len));
        }
        self.shared.push(shared);
        self.mark();
        for &start in starts {
            self.starts.push(start, pool);
        }
    }

    /// The next start is the first one of a row.
    fn mark(&mut self) {
        let at = self.starts.len();
        if self.firsts.len() <= at / 64 {
            self.firsts.resize(at / 64 + 1, 0);
        }
        self.firsts[at / 64] |= 1 << (at % 64);
    }

    /// Where the starts of the next row begin, if those of one begin at `at`.
    #[inline(always)]
    fn next(&self, at: usize) -> usize {
        let mut word = at / 64;
        let mut bits = self.firsts[word] & u64::MAX << 1 << (at % 64);
        while bits == 0 {
            word += 1;
            bits = self.firsts[word];
        }
        64 * word + bits.trailing_zeros() as usize
    }

    #[inline(always)]
    pub(super) fn start(&self, at: usize) -> u32 {
        self.starts.get(at)
    }

    #[inline(always)]
    pub(super) fn last(&self, at: usize) -> u32 {
        self.lasts.get(at)
    }

    /// Where the starts of each row are, from a row on whose starts begin at `at`.
    pub(super) fn ranges(&self, at: usize) -> Ranges<'_> {
        Ranges { rows: self, at }
    }

    /// The length of the key of a row that has no mark.
    #[inline(always)]
    pub(super) fn least(&self, row: usize) -> u32 {
        self.shared.get(row).max(self.shared.get(row + 1)) + 1
    }

    /// The length of the key of any row that is not open.
    #[inline(always)]
    fn key(&self, row: usize) -> u32 {
        if self.cuts.is_empty() {
            return self.least(row);
        }
        let at = self.cuts.binary_search_by_key(&(row as u32), |cut| cut.0);
        at.map_or_else(|_| self.least(row), |at| self.cuts[at].1)
    }
}

#[derive(Clone)]
pub(super) struct Ranges<'a> {
    rows: &'a Rows,
    at: usize,
}

impl Iterator for Ranges<'_> {
    type Item = Range<usize>;

    #[inline(always)]
    fn next(&mut self) -> Option<Range<usize>> {
        if self.at == self.rows.starts.len() {
            return None;
        }
        let begin = self.at;
        self.at = self.rows.next(begin);
        Some(begin..self.at)
    }
}

/// Goes through rows in order.
#[derive(Clone)]
pub(super) struct All<'a> {
    rows: &'a Rows,
    ranges: Ranges<'a>,
    row: u32,
    /// How many cut and open rows are done, and how many last places.
    cut: usize,
    open: usize,
    last: usize,
}

impl Iterator for All<'_> {
    type Item = Row;

    #[inline(always)]
    fn next(&mut self) -> Option<Row> {
        let rows = self.rows;
        let starts = self.ranges.next()?;
        let number = self.row;
        self.row += 1;
        let kind = if self.open < rows.open.len() && rows.open.get(self.open) == number {
            let len = rows.open.get(self.open + 1);
            self.open += 2;
            self.last += starts.len();
            let lasts = self.last - starts.len()..self.last;
            Kind::Open { len, lasts }
        } else if let Some(&(_, len)) = rows.cuts.get(self.cut).filter(|cut| cut.0 == number) {
            self.cut += 1;
            Kind::Cut(len)
        } else {
            Kind::Settled
        };
        Some(Row {
            number,
            shared: rows.shared.get(number as usize),
            starts,
            kind,
        })
    }
}

/// Takes rows in order, and makes one of those that are settled, have equal starts and share
/// what no other row does.
pub(super) struct Collector {
    rows: Rows,
    /// The starts of the last settled rows, which are the same, and what each shares with the
    /// one before.
    starts: Vec<u32>,
    last: Vec<u32>,
    /// For each of these rows the first one from it on that shares least.
    least: Vec<u32>,
    /// The starts of a row to copy.
    copied: Vec<u32>,
}

impl Collector {
    pub(super) fn new(order: u32) -> Self {
        Self {
            rows: Rows::new(order),
            starts: Vec::new(),
            last: Vec::new(),
            least: Vec::new(),
            copied: Vec::new(),
        }
    }

    /// How many open rows there are.
    pub(super) fn opened(&self) -> usize {
        self.rows.open.len() / 2
    }

    /// Add a row of others as it is.
    pub(super) fn copy(&mut self, rows: &Rows, row: Row, pool: &mut Pool) {
        if let Kind::Open { len, lasts } = row.kind {
            let paths = row.starts.zip(lasts);
            let paths = paths.map(|(start, last)| (rows.start(start), rows.last(last)));
            return self.open(row.shared, len, paths, pool);
        }
        let mut starts = core::mem::take(&mut self.copied);
        starts.clear();
        starts.extend(row.starts.map(|at| rows.start(at)));
        match row.kind {
            Kind::Cut(len) => self.cut(row.shared, len, &starts, pool),
            _ => self.push(row.shared, &starts, pool),
        }
        self.copied = starts;
    }

    /// Add a settled row.
    #[inline]
    pub(super) fn push(&mut self, shared: u32, starts: &[u32], pool: &mut Pool) {
        if self.starts != starts {
            self.flush(shared, pool);
            self.starts.clear();
            self.starts.extend_from_slice(starts);
        }
        self.last.push(shared);
    }

    /// Add a row that was cut, with the length of its key.
    pub(super) fn cut(&mut self, shared: u32, len: u32, starts: &[u32], pool: &mut Pool) {
        self.flush(shared, pool);
        self.rows.push(shared, starts, Some(len), pool);
    }

    /// Add an open row with the length of its key and the start and last place of each path, in
    /// order.
    pub(super) fn open(
        &mut self,
        shared: u32,
        len: u32,
        paths: impl IntoIterator<Item = (u32, u32)>,
        pool: &mut Pool,
    ) {
        self.flush(shared, pool);
        self.rows.open.push(self.rows.len() as u32, pool);
        self.rows.open.push(len, pool);
        self.rows.push(shared, &[], None, pool);
        for (start, last) in paths {
            self.rows.starts.push(start, pool);
            self.rows.lasts.push(last, pool);
        }
    }

    /// The last rows are followed by one that is not the same, and shares `behind`.
    #[inline]
    fn flush(&mut self, behind: u32, pool: &mut Pool) {
        match self.last[..] {
            [] => (),
            [shared] => self.rows.push(shared, &self.starts, None, pool),
            _ => self.group(behind, pool),
        }
        self.last.clear();
    }

    fn group(&mut self, behind: u32, pool: &mut Pool) {
        let rows = self.last.len();
        self.least.clear();
        self.least.resize(rows, 0);
        for row in (0..rows).rev() {
            let next = self.least.get(row + 1).copied();
            let next = next.filter(|&next| self.last[next as usize] < self.last[row]);
            self.least[row] = next.unwrap_or(row as u32);
        }
        let mut row = 0;
        while row < rows {
            let shared = self.last[row];
            self.rows.push(shared, &self.starts, None, pool);
            // As far as all share more than this one with the row before.
            let mut end = row + 1;
            while end < rows && self.last[end] > shared {
                end += 1;
            }
            if end == rows && behind > shared {
                // And more than the last one with the row behind it.
                let least = self.least.get(row + 1);
                end = least
                    .map(|&least| least as usize)
                    .filter(|&least| self.last[least] <= behind)
                    .unwrap_or(rows);
            }
            row = end;
        }
    }

    pub(super) fn finish(mut self, pool: &mut Pool) -> Rows {
        self.flush(0, pool);
        self.rows.mark();
        self.rows
    }
}

/// The first row, the one behind the last, and how long their common key gets.
type Group = (u32, u32, u32);

/// Counts are kept for every so many rows.
const APART: usize = 128;

/// The edges into every row.
pub(super) struct Edges {
    /// For each row in the lower bits the bases in front of it, and in the higher ones whether
    /// the next edge with each base, from this row on, is the first one of its source.
    pub(super) edges: Vec<u8>,
    /// The first row that begins with each base, then the number of rows.
    pub(super) begin: [u32; 5],
    /// Where the starts of these rows begin.
    pub(super) at: [usize; 4],
}

impl Rows {
    /// The bases in front of each row, a bit for each. Their sources are not known yet.
    fn fronts(&self, text: &Text) -> Edges {
        let mut edges = Vec::with_capacity(self.len());
        edges.push(text.stops);
        let (mut begin, mut at) = ([0; 5], [0; 4]);
        let mut next = 0;
        for (row, range) in (1..).zip(self.ranges(0)) {
            let base = usize::from(text.base(self.start(range.start)));
            while next <= base {
                (begin[next], at[next]) = (row, range.start);
                next += 1;
            }
            edges.push(range.fold(0, |front, i| front | text.front(self.start(i))));
        }
        for base in next..4 {
            (begin[base], at[base]) = (self.len() as u32, self.starts.len());
        }
        begin[4] = self.len() as u32;
        Edges { edges, begin, at }
    }

    /// Shorten keys until none is longer than one base in front of the key of its target, and
    /// return the [`Edges`]. Also how many passes that took.
    pub(super) fn close(&mut self, text: &Text, pool: &mut Pool) -> (Edges, usize) {
        for passes in 0.. {
            let mut edges = self.fronts(text);
            let groups = self.scan(&mut edges);
            if groups.is_empty() {
                return (edges, passes);
            }
            let groups = self.all_in_front(&edges, groups);
            self.shorten(&groups, pool);
        }
        unreachable!("every pass makes keys shorter")
    }

    /// Add all groups that are too long once the others are shorter: those in front of them, then
    /// those in front of these, and so on. Without this every pass would only get one base ahead.
    fn all_in_front(&self, edges: &Edges, mut groups: Vec<Group>) -> Vec<Group> {
        // For each base the edges that are the first of their source.
        let firsts = |row: usize| edges.edges[row] & edges.edges[row] >> 4;
        let mut counts = Vec::with_capacity(self.len().div_ceil(APART));
        let mut count = [0; 4];
        for row in 0..self.len() {
            if row.is_multiple_of(APART) {
                counts.push(count);
            }
            let first = firsts(row);
            for (base, count) in count.iter_mut().enumerate() {
                *count += u32::from(first >> base & 1);
            }
        }
        // All rows of a group have the same edge, so they count as one. For each group its number
        // if rows are counted like that, and how many more there are up to its end.
        let mut as_one = Vec::with_capacity(groups.len());
        let mut more = 0;
        for &(begin, end, _) in &groups {
            as_one.push((begin - more, more + end - begin - 1));
            more += end - begin - 1;
        }
        let more = |before: usize| before.checked_sub(1).map_or(0, |last| as_one[last].1);
        let begin: [u32; 4] = core::array::from_fn(|base| {
            let begin = edges.begin[base];
            begin - more(groups.partition_point(|group| group.0 < begin))
        });
        let source = |row: usize, base: usize| {
            let rows = row / APART * APART..=row;
            let count = rows.filter(|&row| firsts(row) >> base & 1 == 1).count();
            let at = begin[base] + counts[row / APART][base] + count as u32 - 1;
            (at + more(as_one.partition_point(|group| group.0 < at))) as usize
        };
        // The shortest ones first. Then a group that has a row of an earlier one is within it.
        groups.sort_unstable_by_key(|group| core::cmp::Reverse(group.2));
        let mut done = vec![0_u64; self.len().div_ceil(64)];
        let mut found = VecDeque::<Group>::new();
        let mut all = Vec::new();
        loop {
            let first = match (groups.last(), found.front()) {
                (Some(group), Some(other)) if group.2 > other.2 => found.pop_front(),
                (None, _) => found.pop_front(),
                _ => groups.pop(),
            };
            let Some(group @ (begin, end, len)) = first else {
                break;
            };
            if done[begin as usize / 64] >> (begin % 64) & 1 == 1 {
                continue;
            }
            all.push(group);
            let most = len + 1;
            let mut left = 15;
            for row in begin as usize..end as usize {
                done[row / 64] |= 1 << (row % 64);
                // The first source with each base has all others next to it.
                let mut new = edges.edges[row] & left;
                left &= !new;
                while new != 0 {
                    let base = new.trailing_zeros() as usize;
                    new &= new - 1;
                    let at = source(row, base);
                    if self.key(at) > most {
                        let rows = at + 1..edges.begin[base + 1] as usize;
                        let same = rows.take_while(|&row| self.shared.get(row) >= most);
                        found.push_back((at as u32, (at + 1 + same.count()) as u32, most));
                    }
                }
            }
        }
        all.sort_unstable();
        all
    }

    /// Make one marked row of every group, each with the length of its new key.
    fn shorten(&mut self, mut groups: &[Group], pool: &mut Pool) {
        let order = match self.shared {
            Shared::Bytes(_) => 1,
            Shared::Halves(_) => 1 << 16,
            Shared::Words(_) => u32::MAX,
        };
        let old = core::mem::replace(self, Self::new(order));
        let mut cuts = old.cuts.iter().peekable();
        let mut ranges = old.ranges(0);
        let mut starts = Vec::new();
        let mut row = 1;
        while row < old.len() {
            let (mut end, mut len) = (row + 1, None);
            if let Some(group) = groups.first()
                && group.0 as usize == row
            {
                groups = &groups[1..];
                (end, len) = (group.1 as usize, Some(group.2));
            }
            starts.clear();
            for range in ranges.by_ref().take(end - row) {
                starts.extend(range.map(|at| old.start(at)));
            }
            if end > row + 1 {
                starts.sort_unstable();
                starts.dedup();
            }
            while let Some(cut) = cuts.next_if(|cut| (cut.0 as usize) < end) {
                len = len.or(Some(cut.1));
            }
            self.push(old.shared.get(row), &starts, len, pool);
            row = end;
        }
        self.mark();
        old.give(pool);
    }

    /// Find the source of every edge in one pass, and the groups of rows that have a key that
    /// is too long.
    fn scan(&self, edges: &mut Edges) -> Vec<Group> {
        let begin = edges.begin.map(|row| row as usize);
        let rows = self.len();
        let mut groups: [Vec<_>; 4] = Default::default();
        // For each base the row behind the source of the last target, and what that target
        // shares with the present one.
        let mut next = [begin[0], begin[1], begin[2], begin[3]];
        // The longest key that is still that source.
        let mut longest = [0; 4];
        let mut common = [u32::MAX; 4];
        for (row, edges) in edges.edges.iter_mut().enumerate() {
            let shared = self.shared.get(row);
            common = common.map(|common| common.min(shared));
            let mut left = *edges & 15;
            while left != 0 {
                let base = left.trailing_zeros() as usize;
                left &= left - 1;
                let at = next[base];
                let new = at == begin[base] || longest[base] > common[base].saturating_add(1);
                common[base] = u32::MAX;
                if !new {
                    continue;
                }
                *edges |= 16 << base;
                next[base] += 1;
                longest[base] = self.key(at);
                if self.cuts.is_empty() {
                    debug_assert!(longest[base] <= self.key(row) + 1, "a key is too long");
                    continue;
                }
                let most = self.key(row) + 1;
                if longest[base] > most {
                    while self.shared.get(next[base]) >= most {
                        next[base] += 1;
                    }
                    groups[base].push((at as u32, next[base] as u32, most));
                    longest[base] = self.key(next[base] - 1);
                }
            }
        }
        debug_assert_eq!(next, begin[1..], "a row is the source of no edge");
        // Where no edge is, the bit is that of the next row.
        let mut new = 0xf0;
        for edges in edges.edges.iter_mut().rev() {
            new = *edges & 0xf0 | new & !(*edges << 4);
            *edges = *edges & 15 | new;
        }
        debug_assert!(rows == edges.edges.len());
        groups.concat()
    }
}
