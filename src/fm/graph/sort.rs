//! Sorts a block of walks as far as it takes to tell their places apart.
//!
//! Keys that several places have are read further in the text, in rounds, until each has one
//! place only, or whatever follows is the same for all of its places, or it has as many bases as
//! asked for.
//!
//! The number of walks can grow exponentially. At first a key may get some more at once. When
//! those of a block are too many, they are counted before any is followed, and a key is read
//! only as far as it gets no more, or by one base.

use super::list::Pool;
use super::rows::{Collector, Kind, Row, Rows};
use super::text::Text;
use super::walks::{MOST, Radix, Reader, common, key, meets, pack, start};

/// So many walks of a key are always few.
const FEW: usize = 64;

/// A key that is read further.
#[derive(Clone, Copy)]
struct Open {
    /// Where its paths are.
    begin: u32,
    end: u32,
    /// How many bases it has, and how many are the same in the key before.
    len: u32,
    shared: u32,
    /// Where it is among the items of its round.
    item: u32,
    /// How many bases to read at most.
    step: u32,
}

/// A key, in the order of all keys of its round.
#[derive(Clone, Copy)]
struct Item {
    /// What it shares with the one before, and from [`KIND`] up what it is.
    shared: u32,
    /// What that says.
    value: u32,
}

const KIND: u32 = 28;
/// Settled, with this start only.
const ONE: u32 = 0;
/// Settled, with a list of starts.
const SEVERAL: u32 = 1;
/// Cut, with the number of its bases and then a list of starts.
const CUT: u32 = 2;
/// Not read further, with the number of its bases and then a list that has a start and a last
/// place for each path.
const OPEN: u32 = 3;
/// Replaced by so many keys of the next round.
const LONGER: u32 = 4;

impl Item {
    fn new(shared: u32, kind: u32, value: usize) -> Self {
        Self {
            shared: shared | kind << KIND,
            value: value as u32,
        }
    }
}

/// Numbers in lists, each of which begins with its length.
#[derive(Default)]
struct Lists(Vec<u32>);

impl Lists {
    /// Add a list without what is the same as the one before. Returns where it is and how long.
    fn add<const N: usize>(&mut self, list: impl IntoIterator<Item = [u32; N]>) -> (usize, usize) {
        let at = self.0.len();
        self.0.push(0);
        let mut old = None;
        for numbers in list {
            if old != Some(numbers) {
                self.0.extend(numbers);
                old = Some(numbers);
            }
        }
        let len = self.0.len() - at - 1;
        self.0[at] = len as u32;
        (at, len / N)
    }

    /// The same with a number in front.
    fn add_with<const N: usize>(
        &mut self,
        number: u32,
        list: impl IntoIterator<Item = [u32; N]>,
    ) -> (usize, usize) {
        self.0.push(number);
        let (at, len) = self.add(list);
        (at - 1, len)
    }

    fn get(&self, at: usize) -> &[u32] {
        &self.0[at + 1..][..self.0[at] as usize]
    }

    fn get_with(&self, at: usize) -> (u32, &[u32]) {
        (self.0[at], self.get(at + 1))
    }
}

/// How much there may be in a block.
#[derive(Clone, Copy)]
pub(super) struct Share {
    /// Most pairs of a key and a start at any time, those of open keys counted for each last
    /// place.
    pub(super) most: usize,
    /// Whether to cut keys if there would be more. Else the block stops.
    pub(super) cut: bool,
}

pub(super) struct Sorter<'t> {
    text: &'t Text,
    /// How many bases a key gets here, and whether those with so many are whole.
    depth: u32,
    whole: bool,
    /// Also has what one key is read further to.
    pub(super) reader: Reader<'t>,
    /// Start and last place of the paths of open keys, now and in the next round. Those of a new
    /// block belong in the first list, in order.
    pub(super) paths: [Vec<(u32, u32)>; 2],
    open: [Vec<Open>; 2],
    /// The keys at the beginning, then those that each round made.
    rounds: Vec<Vec<Item>>,
    lists: Lists,
    /// How many pairs of a key and a start are settled, and how many were not when a block
    /// stopped.
    settled: usize,
    waiting: usize,
    radix: Radix,
    /// How many keys of each round are handed over.
    at: Vec<usize>,
    /// How many are still to come in each round before the one in front goes on.
    left: Vec<u32>,
}

impl<'t> Sorter<'t> {
    pub(super) fn new(text: &'t Text, depth: u32, whole: bool) -> Self {
        Self {
            text,
            depth,
            whole,
            reader: Reader::new(text),
            paths: Default::default(),
            open: Default::default(),
            rounds: Vec::new(),
            lists: Lists::default(),
            settled: 0,
            waiting: 0,
            radix: Radix::default(),
            at: Vec::new(),
            left: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.open[0].clear();
        self.lists.0.clear();
        self.settled = 0;
        self.waiting = 0;
        self.at.clear();
        self.at.push(0);
        self.rounds.resize_with(self.rounds.len().max(1), Vec::new);
        self.rounds[0].clear();
    }

    /// Begin with a block whose paths all have the same first `len` bases, and that shares
    /// `shared` with the key before.
    pub(super) fn begin(&mut self, len: u32, shared: u32) {
        self.clear();
        // As if it had been read to now.
        let open = Open {
            begin: 0,
            end: self.paths[0].len() as u32,
            len,
            shared,
            item: 0,
            step: MOST,
        };
        self.reader.walks.clear();
        let walks = self.paths[0].iter();
        let walks = walks.map(|&(start, last)| pack(0, 0, start, last));
        self.reader.walks.extend(walks);
        self.next_round();
        let mut items = core::mem::take(&mut self.rounds[0]);
        self.split(open, 0, &mut items);
        self.rounds[0] = items;
        self.paths.swap(0, 1);
        self.open.swap(0, 1);
    }

    /// Begin with the first `count` open ones of `block`, of which so many pairs are `settled`.
    pub(super) fn begin_again(
        &mut self,
        rows: &Rows,
        block: impl Iterator<Item = Row>,
        count: usize,
        settled: usize,
    ) {
        self.clear();
        self.settled = settled;
        self.paths[0].clear();
        let open = block.filter_map(|row| match row.kind {
            Kind::Open { len, lasts } => Some((row.shared, len, row.starts.zip(lasts))),
            _ => None,
        });
        for (shared, len, paths) in open.take(count) {
            let begin = self.paths[0].len() as u32;
            let paths = paths.map(|(start, last)| (rows.start(start), rows.last(last)));
            self.paths[0].extend(paths);
            let open = Open {
                begin,
                end: self.paths[0].len() as u32,
                len,
                shared,
                item: self.rounds[0].len() as u32,
                step: MOST,
            };
            self.rounds[0].push(Item::new(shared, LONGER, 0));
            if len == self.depth {
                self.leave(open, 0);
            } else {
                self.open[0].push(open);
            }
        }
    }

    /// How many pairs of a key and a start are settled. Those of keys with `depth` bases are.
    pub(super) fn settled(&self) -> usize {
        self.settled
    }

    /// How many others there are after the block stopped.
    pub(super) fn waiting(&self) -> usize {
        self.waiting
    }

    /// Read open keys further until none is left. Returns `false` if the block stopped, and then
    /// these are as long as they were. They are read far at once only if `fast`, and as long as
    /// there are not too many walks.
    pub(super) fn read(&mut self, share: Share, mut fast: bool) -> bool {
        for round in 1.. {
            if self.open[0].is_empty() {
                break;
            }
            self.at.push(0);
            let rounds = self.rounds.len().max(round + 1);
            self.rounds.resize_with(rounds, Vec::new);
            let mut items = core::mem::take(&mut self.rounds[round]);
            let (lists, settled) = (self.lists.0.len(), self.settled);
            fast = fast && self.round(round, &mut items, share.most, true, &[]);
            if !fast {
                self.lists.0.truncate(lists);
                self.settled = settled;
                let cuts = self.cuts(share.most);
                if !cuts.is_empty() && !share.cut {
                    for open in core::mem::take(&mut self.open[0]) {
                        self.waiting += (open.end - open.begin) as usize;
                        self.leave(open, round - 1);
                    }
                    return false;
                }
                let fits = self.round(round, &mut items, share.most, false, &cuts);
                debug_assert!(fits, "walks were counted wrong");
            }
            self.rounds[round] = items;
            self.paths.swap(0, 1);
            self.open.swap(0, 1);
        }
        true
    }

    fn next_round(&mut self) {
        self.paths[1].clear();
        self.open[1].clear();
    }

    /// Read every open key further but those to cut. Returns `false` if there are more than
    /// `most` pairs, and then not all is done.
    fn round(
        &mut self,
        round: usize,
        items: &mut Vec<Item>,
        most: usize,
        fast: bool,
        cuts: &[u32],
    ) -> bool {
        items.clear();
        self.next_round();
        let mut cuts = cuts.iter().peekable();
        let mut pairs = self.settled;
        for i in 0..self.open[0].len() {
            let open = self.open[0][i];
            let old = items.len();
            if cuts.next_if_eq(&&(i as u32)).is_some() {
                let paths = &self.paths[0][open.begin as usize..open.end as usize];
                let starts = paths.iter().map(|&(start, _)| [start]);
                let (at, count) = self.lists.add_with(open.len, starts);
                items.push(Item::new(open.shared, CUT, at));
                self.settled += count;
                pairs += count;
            } else {
                let now = (open.end - open.begin) as usize;
                let fits = if fast { FEW.max(2 * now) } else { now };
                let Some(len) = self.follow(open, fits, most - pairs) else {
                    return false;
                };
                pairs += self.reader.walks.len();
                self.radix.sort(&mut self.reader.walks);
                self.split(open, len, items);
            }
            let count = (items.len() - old) as u32;
            self.rounds[round - 1][open.item as usize].value = count;
        }
        true
    }

    /// Follow the walks of a key for as many bases as give at most `fits`, or for one. Returns
    /// how many bases, or `None` if that gives more than `most`.
    fn follow(&mut self, open: Open, fits: usize, most: usize) -> Option<u32> {
        let paths = &self.paths[0][open.begin as usize..open.end as usize];
        let mut len = (self.depth - open.len).min(open.step);
        loop {
            self.reader.walks.clear();
            let most = if len == 1 { most } else { fits.min(most) };
            let reader = &mut self.reader;
            let mut paths = paths.iter();
            if paths.all(|&(start, last)| reader.follow(start, last, len, most)) {
                return Some(len);
            }
            if len == 1 {
                return None;
            }
            len = (len.next_power_of_two() / 2).max(1);
        }
    }

    /// Put the keys of the walks that were read, which have `len` bases more, in the place of an
    /// open one.
    fn split(&mut self, open: Open, len: u32, items: &mut Vec<Item>) {
        let whole = open.len + len;
        // If many walks begin here, as many will again.
        let step = if len < open.step { 2 * len } else { MOST };
        let step = if len == 0 { MOST } else { step.min(MOST) };
        let mut before = None;
        for walks in self.reader.walks.chunk_by(|&a, &b| key(a) == key(b)) {
            let now = key(walks[0]);
            let shared = before.map_or(open.shared, |before| open.len + common(before, now));
            before = Some(now);
            let first = start(walks[0]);
            if first == start(walks[walks.len() - 1]) {
                items.push(Item::new(shared, ONE, first as usize));
                self.settled += 1;
                continue;
            }
            // A walk that ended is as long as it will ever be.
            let ended = (now & 63) as u32 != len;
            if ended || self.whole && whole == self.depth || meets(walks) {
                let (at, count) = self.lists.add(walks.iter().map(|&walk| [start(walk)]));
                items.push(Item::new(shared, SEVERAL, at));
                self.settled += count;
                continue;
            }
            let paths = walks.iter().map(|&walk| [start(walk), walk as u32]);
            if whole == self.depth {
                let (at, count) = self.lists.add_with(whole, paths);
                items.push(Item::new(shared, OPEN, at));
                self.settled += count;
                continue;
            }
            let begin = self.paths[1].len();
            for [start, last] in paths {
                if self.paths[1][begin..].last() != Some(&(start, last)) {
                    self.paths[1].push((start, last));
                }
            }
            self.open[1].push(Open {
                begin: begin as u32,
                end: self.paths[1].len() as u32,
                len: whole,
                shared,
                item: items.len() as u32,
                step,
            });
            items.push(Item::new(shared, LONGER, 0));
        }
    }

    /// Leave an open key of a round as it is.
    fn leave(&mut self, open: Open, round: usize) {
        let paths = &self.paths[0][open.begin as usize..open.end as usize];
        let paths = paths.iter().map(|&(start, last)| [start, last]);
        let (at, _) = self.lists.add_with(open.len, paths);
        self.rounds[round][open.item as usize] = Item::new(open.shared, OPEN, at);
    }

    /// The open keys to cut so that there are at most `most` pairs if each other one is read by
    /// one base.
    fn cuts(&self, most: usize) -> Vec<u32> {
        let grows = self.open[0].iter().zip(0..).map(|(open, i)| {
            let paths = &self.paths[0][open.begin as usize..open.end as usize];
            let more = paths.iter().map(|path| self.text.count(path.1) as u64);
            let more = more.sum();
            (more, paths.len(), i)
        });
        to_cut(grows, self.settled, most)
    }

    /// Hand over the next key of those at the beginning, or all that are in its place.
    pub(super) fn hand_over(&mut self, rows: &mut Collector, pool: &mut Pool) {
        self.left.push(1);
        while let Some(count) = self.left.last_mut() {
            if *count == 0 {
                self.left.pop();
                continue;
            }
            *count -= 1;
            let round = self.left.len() - 1;
            let Item { shared, value } = self.rounds[round][self.at[round]];
            self.at[round] += 1;
            let (kind, shared) = (shared >> KIND, shared & ((1 << KIND) - 1));
            let at = value as usize;
            match kind {
                ONE => rows.push(shared, &[value], pool),
                SEVERAL => rows.push(shared, self.lists.get(at), pool),
                CUT => {
                    let (len, starts) = self.lists.get_with(at);
                    rows.cut(shared, len, starts, pool);
                }
                OPEN => {
                    let (len, paths) = self.lists.get_with(at);
                    let (paths, _) = paths.as_chunks();
                    let paths = paths.iter().map(|&[start, last]| (start, last));
                    rows.open(shared, len, paths, pool);
                }
                _ => self.left.push(value),
            }
        }
    }
}

/// The keys to cut so that there are at most `most` pairs of a key and a start, in order, where
/// `settled` are there anyway. Each has how many it would get, how many it has if it is cut, and
/// its number. Those that grow most for each that they have are cut first.
pub(super) fn to_cut(
    grows: impl Iterator<Item = (u64, usize, u32)>,
    settled: usize,
    most: usize,
) -> Vec<u32> {
    let (mut total, most) = (settled as u64, most as u64);
    let grows = grows.inspect(|&(more, ..)| total += more);
    let grows = grows.map(|(more, now, number)| (more, now as u64, number));
    let mut grows: Vec<_> = grows.filter(|&(more, now, _)| more > now).collect();
    let mut cut = Vec::new();
    if total <= most {
        return cut;
    }
    grows.sort_unstable_by(|a, b| {
        let [left, right] = [(a.0, b.1), (b.0, a.1)].map(|(a, b)| u128::from(a) * u128::from(b));
        right.cmp(&left).then(a.2.cmp(&b.2))
    });
    for (more, now, number) in grows {
        if total <= most {
            break;
        }
        total -= more - now;
        cut.push(number);
    }
    cut.sort_unstable();
    cut
}
