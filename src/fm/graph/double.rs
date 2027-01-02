//! Makes all open keys twice as long, by the keys of the places behind them.
//!
//! Reading a text on takes as many steps as there are bases to read. In a long repeat that is
//! too much for a large order, but then a key of another place has read the same bases before.

use super::list::{List, Pool};
use super::rows::{Collector, Kind, Rows, Shared};
use super::sort::to_cut;
use super::text::{END, Text};
use super::walks::{Radix, key, meets, pack, start};
use core::ops::Range;

/// Instead of the last place of a path whose row is not open. No place has this number.
const SETTLED: u32 = u32::MAX - 1;

/// The least number that the rows of any range share with those before them.
struct Least<'a> {
    shared: &'a Shared,
    /// The least of every 32, then of every 32 of these, and so on.
    levels: Vec<Vec<u32>>,
}

impl<'a> Least<'a> {
    const STEP: usize = 32;

    fn new(shared: &'a Shared, rows: usize) -> Self {
        let of = |at: usize| {
            (at..rows.min(at + Self::STEP))
                .map(|row| shared.get(row))
                .min()
        };
        let first = (0..rows).step_by(Self::STEP).filter_map(of).collect();
        let mut levels: Vec<Vec<u32>> = vec![first];
        while let Some(last) = levels.last()
            && last.len() > Self::STEP
        {
            let least = last
                .chunks(Self::STEP)
                .filter_map(|part| part.iter().copied().min());
            let least = least.collect();
            levels.push(least);
        }
        Self { shared, levels }
    }

    fn of(&self, range: Range<usize>) -> u32 {
        let (mut begin, mut end) = (range.start, range.end);
        let mut least = u32::MAX;
        for level in 0.. {
            let (first, last) = (begin.div_ceil(Self::STEP), end / Self::STEP);
            let whole = first < last && level < self.levels.len();
            let (left, right) = if whole {
                (begin..first * Self::STEP, last * Self::STEP..end)
            } else {
                (begin..end, end..end)
            };
            for at in left.chain(right) {
                least = least.min(match level {
                    0 => self.shared.get(at),
                    _ => self.levels[level - 1][at],
                });
            }
            if !whole {
                break;
            }
            (begin, end) = (first, last);
        }
        least
    }
}

/// The rows of some places.
#[derive(Default)]
struct Places {
    /// A bit for each place, if it is one of them.
    wanted: Vec<u64>,
    /// Where those of each place begin in `rows`, then where the last ones end.
    at: Vec<u32>,
    /// Row and last place of each path, in order, or [`SETTLED`].
    rows: Vec<(u32, u32)>,
}

impl Places {
    /// Find the rows of the places behind open ones.
    fn fill(&mut self, rows: &Rows, text: &Text) {
        self.wanted.clear();
        self.wanted.resize(text.len().div_ceil(64), 0);
        let [starts, lasts] = rows.lists();
        for last in lasts.iter() {
            for place in text.after(last).filter(|&place| place != END) {
                self.wanted[place as usize / 64] |= 1 << (place % 64);
            }
        }
        let wanted = |place: u32| self.wanted[place as usize / 64] >> (place % 64) & 1 == 1;
        self.at.clear();
        self.at.resize(text.len() + 2, 0);
        for start in starts.iter().filter(|&start| wanted(start)) {
            self.at[start as usize + 2] += 1;
        }
        let mut sum = 0;
        for at in &mut self.at {
            sum += *at;
            *at = sum;
        }
        self.rows.clear();
        self.rows.resize(sum as usize, (0, 0));
        for row in rows.all() {
            let mut lasts = match row.kind {
                Kind::Open { lasts, .. } => lasts,
                _ => 0..0,
            };
            for at in row.starts {
                let (start, last) = (rows.start(at), lasts.next());
                if wanted(start) {
                    let at = &mut self.at[start as usize + 1];
                    self.rows[*at as usize] =
                        (row.number, last.map_or(SETTLED, |at| rows.last(at)));
                    *at += 1;
                }
            }
        }
    }

    fn of(&self, place: u32) -> &[(u32, u32)] {
        if place == END {
            return &[(0, END)];
        }
        let place = place as usize;
        &self.rows[self.at[place] as usize..self.at[place + 1] as usize]
    }
}

/// What all rounds use.
#[derive(Default)]
struct Doubler {
    places: Places,
    /// Row behind, start, and last place of what one key becomes.
    joined: Vec<u128>,
    radix: Radix,
    starts: Vec<u32>,
}

impl Doubler {
    /// Replace the open keys, which have `len` bases, by all that are twice as long, or cut
    /// some. Then there are at most `limit` pairs of a key and a start, those of open keys
    /// counted for each last place. None is open if the new length is the `order`.
    fn round(
        &mut self,
        old: Rows,
        text: &Text,
        (len, order): (u32, u32),
        limit: usize,
        pool: &mut Pool,
    ) -> Rows {
        self.places.fill(&old, text);
        let cuts = self.cuts(&old, text, limit);
        let mut cuts = cuts.iter().peekable();
        let least = Least::new(&old.shared, old.len());
        // So that the highest bits of a row count.
        let shift = (old.len() as u64).leading_zeros();
        let mut rows = Collector::new(order);
        for row in old.all() {
            let Kind::Open { lasts, .. } = row.kind.clone() else {
                rows.copy(&old, row, pool);
                continue;
            };
            if cuts.next_if_eq(&&row.number).is_some() {
                self.starts.clear();
                self.starts.extend(row.starts.map(|at| old.start(at)));
                self.starts.dedup();
                rows.cut(row.shared, len, &self.starts, pool);
                continue;
            }
            self.joined.clear();
            for (at, last) in row.starts.zip(lasts) {
                let start = old.start(at);
                for place in text.after(old.last(last)) {
                    let next = self.places.of(place).iter();
                    let next =
                        next.map(|&(row, last)| pack(u64::from(row) << shift, 0, start, last));
                    self.joined.extend(next);
                }
            }
            self.radix.sort(&mut self.joined);
            self.joined.dedup();
            let mut before = None;
            for paths in self.joined.chunk_by(|&a, &b| key(a) == key(b)) {
                let next = (key(paths[0]) >> shift) as usize;
                let shared =
                    before.map_or(row.shared, |before| len + least.of(before + 1..next + 1));
                before = Some(next);
                let one = start(paths[0]) == start(paths[paths.len() - 1]);
                let goes_on = paths[0] as u32 != SETTLED && next != 0 && 2 * len < order;
                if goes_on && !one && !meets(paths) {
                    let paths = paths.iter().map(|&path| (start(path), path as u32));
                    rows.open(shared, 2 * len, paths, pool);
                    continue;
                }
                self.starts.clear();
                self.starts.extend(paths.iter().map(|&path| start(path)));
                self.starts.dedup();
                match old.cuts.binary_search_by_key(&(next as u32), |cut| cut.0) {
                    // What is behind a key that was cut is not all known.
                    Ok(at) if !one => rows.cut(shared, len + old.cuts[at].1, &self.starts, pool),
                    _ => rows.push(shared, &self.starts, pool),
                }
            }
        }
        old.give(pool);
        rows.finish(pool)
    }

    /// The open rows to cut.
    fn cuts(&self, rows: &Rows, text: &Text, limit: usize) -> Vec<u32> {
        let [starts, lasts] = rows.lists().map(List::len);
        let grows = rows.all().filter_map(|row| {
            let Kind::Open { lasts, .. } = row.kind else {
                return None;
            };
            let next = lasts.flat_map(|last| text.after(rows.last(last)));
            let more = next.map(|place| self.places.of(place).len() as u64).sum();
            Some((more, row.starts.len(), row.number))
        });
        to_cut(grows, starts - lasts, limit)
    }
}

/// Make open keys, which all have `len` bases, longer until they have those of the `order`. There
/// are never more than `limit` pairs of a key and a start.
pub(super) fn double(
    mut rows: Rows,
    text: &Text,
    (mut len, order): (u32, u32),
    limit: usize,
    pool: &mut Pool,
) -> Rows {
    let mut doubler = Doubler::default();
    while rows.are_open() {
        rows = doubler.round(rows, text, (len, order), limit, pool);
        len *= 2;
    }
    rows
}
