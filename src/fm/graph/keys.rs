//! The rows while an index is built: how long the key of each is, and what it shares with the
//! one before. No key is ever spelled.
//!
//! A row is open if all of its keys have the present length and it has several starts. Each
//! round makes open keys twice as long. A row with one start is settled, since whatever
//! follows, there is no other start to tell it from. So is a cut one, which is marked.

use super::text::{END, Text};
use core::ops::Range;

/// Instead of the last place of a path whose row is not open.
pub(super) const SETTLED: u32 = u32::MAX - 1;

const OPEN: u8 = 1;
const CUT: u8 = 2;

/// Rows in order. The first is that of the end.
pub(super) struct Keys {
    /// The length of each key.
    pub(super) len: Vec<u32>,
    /// What each key shares with the one before.
    pub(super) shared: Vec<u32>,
    state: Vec<u8>,
    /// The length of open keys.
    k: u32,
}

impl Keys {
    /// With the row of the end, which has as many symbols as others.
    pub(super) fn new(k: u32) -> Self {
        let mut keys = Self {
            len: Vec::new(),
            shared: Vec::new(),
            state: Vec::new(),
            k,
        };
        keys.open(k, 0);
        keys
    }

    fn push(&mut self, len: u32, shared: u32, state: u8) -> u32 {
        self.len.push(len);
        self.shared.push(shared);
        self.state.push(state);
        self.len.len() as u32 - 1
    }

    pub(super) fn open(&mut self, len: u32, shared: u32) -> u32 {
        self.push(len, shared, OPEN)
    }

    pub(super) fn settled(&mut self, len: u32, shared: u32, cut: bool) -> u32 {
        self.push(len, shared, if cut { CUT } else { 0 })
    }

    fn is_open(&self, row: u32) -> bool {
        self.state[row as usize] & OPEN != 0
    }

    pub(super) fn is_cut(&self, row: usize) -> bool {
        self.state[row] & CUT != 0
    }

    pub(super) fn rows(&self) -> usize {
        self.len.len()
    }

    /// Groups of rows that are the `same` and share what no other row does, as the first one,
    /// the one behind them and the length of their new key. A row can be alone. Only rows with
    /// `may` are in one.
    fn groups(
        &self,
        may: impl Fn(usize) -> bool,
        same: impl Fn(usize, usize) -> bool,
    ) -> Vec<(u32, u32, u32)> {
        let rows = self.rows();
        let shared = |row: usize| self.shared.get(row).copied().unwrap_or(0);
        let mut groups = Vec::new();
        let mut todo = Vec::new();
        let mut begin = 0;
        while begin < rows {
            let mut end = begin + 1;
            if may(begin) {
                while end < rows && may(end) && same(begin, end) {
                    end += 1;
                }
                todo.push((begin, end));
            }
            while let Some((begin, end)) = todo.pop() {
                let around = shared(begin).max(shared(end));
                let inside = (begin + 1..end).map(shared).min();
                if inside.is_none_or(|inside| inside > around) {
                    groups.push((begin as u32, end as u32, around + 1));
                    continue;
                }
                // None of the groups goes across one of these.
                let mut last = end;
                for row in (begin + 1..end).rev() {
                    if Some(shared(row)) == inside {
                        todo.push((row, last));
                        last = row;
                    }
                }
                todo.push((begin, last));
            }
            begin = end;
        }
        groups
    }
}

/// From every place to its rows.
pub(super) struct Paths {
    /// The row of each place that has only one, which is settled. Of others where they are in
    /// `many`.
    at: Vec<u32>,
    /// A bit for each place, if `at` is a position in `many`.
    listed: Vec<u64>,
    /// Start, row and last place of all other paths, in order.
    many: Vec<(u32, u32, u32)>,
}

const NONE: u32 = u32::MAX;

impl Paths {
    pub(super) fn new(places: usize) -> Self {
        Self {
            at: vec![NONE; places],
            listed: vec![0; places.div_ceil(64)],
            many: Vec::new(),
        }
    }

    fn is_listed(&self, place: u32) -> bool {
        self.listed[place as usize / 64] >> (place % 64) & 1 == 1
    }

    /// Add a path. [`arrange`](Self::arrange) has to follow.
    pub(super) fn add(&mut self, start: u32, row: u32, last: u32) {
        let at = &mut self.at[start as usize];
        let old = *at;
        if self.listed[start as usize / 64] >> (start % 64) & 1 == 1 {
            self.many.push((start, row, last));
        } else if old == NONE && last == SETTLED {
            *at = row;
        } else {
            self.listed[start as usize / 64] |= 1 << (start % 64);
            if old != NONE {
                self.many.push((start, old, SETTLED));
            }
            self.many.push((start, row, last));
        }
    }

    /// Sort the paths and note where those of each place begin.
    pub(super) fn arrange(&mut self) {
        self.many.sort_unstable();
        for (i, path) in self.many.iter().enumerate().rev() {
            self.at[path.0 as usize] = i as u32;
        }
    }

    /// The paths of a place that are listed.
    fn list(&self, place: u32) -> &[(u32, u32, u32)] {
        let list = &self.many[self.at[place as usize] as usize..];
        let len = list.iter().take_while(|path| path.0 == place).count();
        &list[..len]
    }

    /// Call `visit` with the row and the last place of each path.
    fn of(&self, place: u32, mut visit: impl FnMut(u32, u32)) {
        if place == END {
            visit(0, END);
        } else if self.is_listed(place) {
            self.list(place)
                .iter()
                .for_each(|path| visit(path.1, path.2));
        } else {
            visit(self.at[place as usize], SETTLED);
        }
    }

    /// Row, start and last place of all open paths, in order.
    fn open(&self) -> Vec<(u32, u32, u32)> {
        let open = self.many.iter().filter(|path| path.2 != SETTLED);
        let mut open: Vec<_> = open.map(|path| (path.1, path.0, path.2)).collect();
        open.sort_unstable();
        open
    }

    /// Replace the paths that are listed by `many`, and the row of each other place by `new`.
    fn renumber(&mut self, mut many: Vec<(u32, u32, u32)>, new: &[u32]) {
        many.sort_unstable();
        many.dedup();
        for (place, at) in self.at.iter_mut().enumerate() {
            let listed = self.listed[place / 64] >> (place % 64) & 1 == 1;
            if !listed && *at != NONE {
                *at = new[*at as usize];
            }
        }
        // A place that has one settled row left needs no list.
        let mut kept = 0;
        let mut from = 0;
        while from < many.len() {
            let start = many[from].0;
            let count = many[from..]
                .iter()
                .take_while(|path| path.0 == start)
                .count();
            if count == 1 && many[from].2 == SETTLED {
                self.at[start as usize] = many[from].1;
                self.listed[start as usize / 64] &= !(1 << (start % 64));
            } else {
                self.at[start as usize] = kept as u32;
                many.copy_within(from..from + count, kept);
                kept += count;
            }
            from += count;
        }
        many.truncate(kept);
        self.many = many;
    }

    fn count(&self, place: u32) -> u64 {
        if place == END || !self.is_listed(place) {
            1
        } else {
            self.list(place).len() as u64
        }
    }
}

/// The least number in any range of a list.
struct Least {
    /// The list, then the least of every 32 numbers of the one before.
    levels: Vec<Vec<u32>>,
}

impl Least {
    const STEP: usize = 32;

    fn new(list: Vec<u32>) -> Self {
        let mut levels = vec![list];
        while let Some(last) = levels.last()
            && last.len() > Self::STEP
        {
            let least = last
                .chunks(Self::STEP)
                .map(|part| part.iter().copied().min());
            let least = least.map(|least| least.unwrap_or(u32::MAX)).collect();
            levels.push(least);
        }
        Self { levels }
    }

    fn of(&self, range: Range<usize>) -> u32 {
        let (mut begin, mut end) = (range.start, range.end);
        let mut least = u32::MAX;
        let part = |list: &[u32]| list.iter().copied().min().unwrap_or(u32::MAX);
        for level in &self.levels {
            let (first, last) = (begin.div_ceil(Self::STEP), end / Self::STEP);
            if first >= last {
                return least.min(part(&level[begin..end]));
            }
            least = least.min(part(&level[begin..first * Self::STEP]));
            least = least.min(part(&level[last * Self::STEP..end]));
            (begin, end) = (first, last);
        }
        least
    }
}

/// Make open keys twice as long, with at most `limit` paths. Returns `false` if nothing but the
/// row of the end is open, and `None` if some keys have to be cut but `may_cut` is not set.
pub(super) fn double(
    keys: &mut Keys,
    paths: &mut Paths,
    text: &Text,
    limit: u32,
    may_cut: bool,
) -> Option<bool> {
    let mut open = paths.open();
    if open.is_empty() {
        return Some(false);
    }
    let mut cut = cuts(paths, text, &open, limit);
    if !cut.is_empty() && join(keys, paths) {
        open = paths.open();
        cut = cuts(paths, text, &open, limit);
    }
    if !cut.is_empty() && !may_cut {
        return None;
    }
    let old = core::mem::replace(
        keys,
        Keys {
            len: Vec::with_capacity(keys.rows()),
            shared: Vec::with_capacity(keys.rows()),
            state: Vec::with_capacity(keys.rows()),
            k: 2 * keys.k,
        },
    );
    let shared = Least::new(old.shared);
    let first = &shared.levels[0];
    // The new rows of those that are not open.
    let mut new = vec![0; old.len.len()];
    let mut many = Vec::with_capacity(paths.many.len());
    let (mut open, mut cut) = (&open[..], &cut[..]);
    let mut joined = Vec::new();
    for row in 0..old.len.len() as u32 {
        let at = row as usize;
        let (len, before) = (old.len[at], first[at]);
        let state = old.state[at];
        if state & OPEN == 0 {
            new[at] = keys.push(len, before, state);
            continue;
        }
        if row == 0 {
            keys.open(2 * len, 0);
            continue;
        }
        let (now, rest) = open.split_at(open.iter().take_while(|path| path.0 == row).count());
        open = rest;
        if cut.first() == Some(&row) {
            cut = &cut[1..];
            let new = keys.settled(len, before, true);
            let mut last = None;
            for path in now {
                if last != Some(path.1) {
                    many.push((path.1, new, SETTLED));
                    last = Some(path.1);
                }
            }
            continue;
        }
        joined.clear();
        for &(_, start, last) in now {
            for place in text.after(last) {
                paths.of(place, |row, last| joined.push((row, start, last)));
            }
        }
        joined.sort_unstable();
        joined.dedup();
        let mut last = None;
        for paths in joined.chunk_by(|a, b| a.0 == b.0) {
            let next = paths[0].0;
            let (more, state) = (old.len[next as usize], old.state[next as usize]);
            let before = last.map_or(before, |last: u32| {
                len + shared.of(last as usize + 1..next as usize + 1)
            });
            last = Some(next);
            let one = paths[0].1 == paths[paths.len() - 1].1;
            let row = keys.push(len + more, before, if one { 0 } else { state });
            let goes_on = keys.is_open(row);
            let mut last = None;
            for &(_, start, end) in paths {
                if goes_on {
                    many.push((start, row, end));
                } else if last != Some(start) {
                    many.push((start, row, SETTLED));
                    last = Some(start);
                }
            }
        }
    }
    let settled = paths.many.iter().filter(|path| path.2 == SETTLED);
    many.extend(settled.map(|path| (path.0, new[path.1 as usize], SETTLED)));
    paths.renumber(many, &new);
    Some(true)
}

/// Make one row of settled ones that have the same only start and share what no other row does.
/// Returns whether there are any. Whatever follows the new key, there is no other start to tell
/// this one from.
fn join(keys: &mut Keys, paths: &mut Paths) -> bool {
    const SEVERAL: u32 = NONE - 1;
    let mut starts = vec![NONE; keys.rows()];
    for (place, &row) in paths.at.iter().enumerate() {
        if row != NONE && !paths.is_listed(place as u32) {
            starts[row as usize] = if starts[row as usize] == NONE {
                place as u32
            } else {
                SEVERAL
            };
        }
    }
    for &(start, row, _) in paths.many.iter().filter(|path| path.2 == SETTLED) {
        let of = &mut starts[row as usize];
        *of = if *of == NONE { start } else { SEVERAL };
    }
    let groups = keys.groups(|row| starts[row] < SEVERAL, |a, b| starts[a] == starts[b]);
    let mut groups = groups.iter().filter(|group| group.1 - group.0 > 1);
    let mut next = groups.next();
    if next.is_none() {
        return false;
    }
    let mut new = vec![0; keys.rows()];
    let (mut row, mut count) = (0, 0);
    while row < keys.rows() {
        let (mut end, mut len) = (row + 1, keys.len[row]);
        if let Some(group) = next
            && group.0 as usize == row
        {
            (end, len) = (group.1 as usize, group.2);
            next = groups.next();
        }
        new[row..end].fill(count as u32);
        (keys.len[count], keys.shared[count]) = (len, keys.shared[row]);
        keys.state[count] = keys.state[row];
        count += 1;
        row = end;
    }
    keys.len.truncate(count);
    keys.shared.truncate(count);
    keys.state.truncate(count);
    let many = paths.many.iter();
    let many = many.map(|path| (path.0, new[path.1 as usize], path.2));
    paths.renumber(many.collect(), &new);
    true
}

/// The rows to cut so that at most `limit` paths are left, in order. `open` has the row, the
/// start and the last place of every open path.
fn cuts(paths: &Paths, text: &Text, open: &[(u32, u32, u32)], limit: u32) -> Vec<u32> {
    let places = paths.at.iter().zip(0..);
    let single = places.filter(|&(&at, place)| at != NONE && !paths.is_listed(place));
    let mut total = (single.count() + paths.many.len() - open.len()) as u64;
    // For each row with more paths than before how many, and how many it has.
    let mut grows: Vec<(u64, u64, u32)> = Vec::new();
    for paths_of in open.chunk_by(|a, b| a.0 == b.0) {
        let next = paths_of.iter().flat_map(|path| text.after(path.2));
        let more = next.map(|place| paths.count(place)).sum();
        total += more;
        if more > paths_of.len() as u64 {
            grows.push((more, paths_of.len() as u64, paths_of[0].0));
        }
    }
    if total <= limit.into() {
        return Vec::new();
    }
    // Those first that grow most for each path.
    grows.sort_unstable_by(|a, b| {
        let (left, right) = (
            u128::from(a.0) * u128::from(b.1),
            u128::from(b.0) * u128::from(a.1),
        );
        right.cmp(&left).then(a.2.cmp(&b.2))
    });
    let mut cut = Vec::new();
    for (more, now, row) in grows {
        if total <= limit.into() {
            break;
        }
        // At most as many as now.
        total -= more - now;
        cut.push(row);
    }
    cut.sort_unstable();
    cut
}

/// Rows with the starts of each.
pub(super) struct Rows {
    pub(super) keys: Keys,
    /// Where the starts of each row begin, then the end.
    pub(super) begins: Vec<u32>,
    /// The starts of all rows, those of one in order.
    pub(super) starts: Vec<u32>,
}

impl Rows {
    pub(super) fn new(keys: Keys, paths: Paths) -> Self {
        let mut begins = vec![0u32; keys.rows() + 1];
        let Paths {
            at,
            listed,
            mut many,
        } = paths;
        many.dedup_by_key(|path| (path.0, path.1));
        let is_listed = |place: usize| listed[place / 64] >> (place % 64) & 1 == 1;
        let single = || {
            let places = at.iter().enumerate();
            places.filter(|&(place, &row)| row != NONE && !is_listed(place))
        };
        for (_, &row) in single() {
            begins[row as usize + 1] += 1;
        }
        for path in &many {
            begins[path.1 as usize + 1] += 1;
        }
        let mut sum = 0;
        for begin in &mut begins {
            sum += *begin;
            *begin = sum;
        }
        let mut starts = vec![0; sum as usize];
        let mut next = begins.clone();
        let mut put = |row: u32, place: u32| {
            let next = &mut next[row as usize];
            starts[*next as usize] = place;
            *next += 1;
        };
        // Both are in the order of the places.
        let mut many = many.iter().peekable();
        for (place, &row) in at.iter().enumerate() {
            if is_listed(place) {
                while let Some(path) = many.next_if(|path| path.0 as usize == place) {
                    put(path.1, path.0);
                }
            } else if row != NONE {
                put(row, place as u32);
            }
        }
        Self {
            keys,
            begins,
            starts,
        }
    }

    pub(super) fn of(&self, row: usize) -> &[u32] {
        &self.starts[self.begins[row] as usize..self.begins[row + 1] as usize]
    }

    pub(super) fn len(&self) -> usize {
        self.keys.rows()
    }

    /// Give every group of rows, each with the length of its new key, one row. They are in
    /// order, and rows without a group stay as they are. A group is cut if one of its rows is
    /// or if their starts differ.
    fn group(&mut self, mut groups: &[(u32, u32, u32)]) {
        let (mut row, mut new, mut end) = (0, 0, 0);
        let rows = self.len();
        let mut merged = Vec::new();
        while row < rows {
            let (mut last, mut len) = (row + 1, self.keys.len[row]);
            let mut state = self.keys.state[row];
            if let Some(group) = groups.first()
                && group.0 as usize == row
            {
                groups = &groups[1..];
                (last, len) = (group.1 as usize, group.2);
                let same = (row + 1..last).all(|other| self.of(row) == self.of(other));
                let cut = (row..last).any(|row| self.keys.is_cut(row));
                state = if cut || !same { CUT } else { 0 };
            }
            let (from, to) = (self.begins[row] as usize, self.begins[last] as usize);
            merged.clear();
            if last > row + 1 {
                merged.extend_from_slice(&self.starts[from..to]);
                merged.sort_unstable();
                merged.dedup();
                self.starts[end..end + merged.len()].copy_from_slice(&merged);
            } else {
                self.starts.copy_within(from..to, end);
            }
            let count = if last > row + 1 {
                merged.len()
            } else {
                to - from
            };
            self.begins[new] = end as u32;
            self.keys.len[new] = len;
            self.keys.shared[new] = self.keys.shared[row];
            self.keys.state[new] = state;
            end += count;
            new += 1;
            row = last;
        }
        self.begins[new] = end as u32;
        self.begins.truncate(new + 1);
        self.starts.truncate(end);
        self.keys.len.truncate(new);
        self.keys.shared.truncate(new);
        self.keys.state.truncate(new);
    }

    /// Make one row of those without a mark that have equal starts and share what no other row
    /// does. Every row without a mark gets the shortest key that tells it from others.
    pub(super) fn merge(&mut self) {
        let same = |row: usize, other: usize| self.of(row) == self.of(other);
        let groups = self.keys.groups(|row| !self.keys.is_cut(row), same);
        self.group(&groups);
    }

    /// The bases in front of each row, a bit for each.
    fn fronts(&self, text: &Text) -> Vec<u8> {
        let front = |row: usize| {
            let starts = self.of(row).iter();
            starts.fold(0, |front, &start| front | text.front(start))
        };
        let mut fronts: Vec<_> = (0..self.len()).map(front).collect();
        fronts[0] = text.stops;
        fronts
    }

    /// Shorten keys until none is longer than one base in front of the key of its target, and
    /// return the [`Edges`]. Also how many passes that took.
    pub(super) fn close(&mut self, text: &Text) -> (Edges, usize) {
        let mut fronts = self.fronts(text);
        for passes in 0.. {
            let (edges, groups) = self.scan(text, &fronts);
            if groups.is_empty() {
                return (edges, passes);
            }
            // Rows of a group are one from now on.
            let mut left = &groups[..];
            let (mut row, mut new) = (0, 0);
            while row < fronts.len() {
                let mut end = row + 1;
                if let Some(group) = left.first()
                    && group.0 as usize == row
                {
                    end = group.1 as usize;
                    left = &left[1..];
                }
                fronts[new] = fronts[row..end].iter().fold(0, |all, front| all | front);
                new += 1;
                row = end;
            }
            fronts.truncate(new);
            self.group(&groups);
        }
        unreachable!("every pass makes keys shorter")
    }

    /// Find the source of every edge in one pass, and the groups of rows that have a key that
    /// is too long.
    fn scan(&self, text: &Text, fronts: &[u8]) -> (Edges, Vec<(u32, u32, u32)>) {
        let (len, shared) = (&self.keys.len, &self.keys.shared);
        let rows = self.len();
        let first = |base: u8| {
            // All but the first row have a start, and begin with its base.
            let (mut low, mut high) = (1, rows);
            while low < high {
                let middle = low.midpoint(high);
                if text.base(self.of(middle)[0]) < Some(base) {
                    low = middle + 1;
                } else {
                    high = middle;
                }
            }
            low
        };
        let begin = [first(0), first(1), first(2), first(3), rows];
        let mut groups: [Vec<_>; 4] = Default::default();
        // For each base the row behind the source of the last target, and what that target
        // shares with the present one.
        let mut next = [begin[0], begin[1], begin[2], begin[3]];
        let mut common = [u32::MAX; 4];
        let mut edges: Vec<_> = (0..rows)
            .map(|row| {
                let mut edges = fronts[row];
                for base in 0..4 {
                    common[base] = common[base].min(shared[row]);
                    if edges >> base & 1 == 0 {
                        continue;
                    }
                    let most = len[row] + 1;
                    let at = next[base];
                    let new = at == begin[base] || len[at - 1] > common[base].saturating_add(1);
                    common[base] = u32::MAX;
                    if !new {
                        continue;
                    }
                    edges |= 16 << base;
                    next[base] += 1;
                    if len[at] > most {
                        let more = shared[at + 1..]
                            .iter()
                            .take_while(|&&shared| shared >= most);
                        next[base] += more.count();
                        groups[base].push((at as u32, next[base] as u32, most));
                    }
                }
                edges
            })
            .collect();
        debug_assert_eq!(next, begin[1..], "a row is the source of no edge");
        // Where no edge is, the bit is that of the next row.
        let mut new = 0xf0;
        for edges in edges.iter_mut().rev() {
            new = *edges & 0xf0 | new & !(*edges << 4);
            *edges = *edges & 15 | new;
        }
        let edges = Edges {
            edges,
            begin: begin.map(|row| row as u32),
        };
        (edges, groups.concat())
    }
}

/// The edges into every row.
pub(super) struct Edges {
    /// For each row in the lower bits the bases in front of it, and in the higher ones whether
    /// the next edge with each base, from this row on, is the first one of its source.
    pub(super) edges: Vec<u8>,
    /// The first row that begins with each base, then the number of rows.
    pub(super) begin: [u32; 5],
}
