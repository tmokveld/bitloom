//! The first keys: what the walks from each place spell, up to 32 bases.
//!
//! The number of walks can grow exponentially, so they are counted before any is followed.
//! If there are too many, some places are followed less far. What one of them spells there
//! becomes a key for all places, and a cut one.

use super::keys::{Keys, Paths, SETTLED};
use super::text::{END, Head, Text};

/// Most bases of a first key.
pub(super) const MOST: u32 = 32;

/// The bits of the first `len` bases.
fn ones(len: u32) -> u64 {
    u64::MAX.checked_shl(64 - 2 * len).unwrap_or(0)
}

/// Bases that are the same at the begin of two keys.
fn common(a: u64, b: u64) -> u32 {
    (a ^ b).leading_zeros() / 2
}

/// How many walks of each length begin at each strand. One that ends early counts too.
struct Counts {
    /// For each strand those of 0 to `k` bases, at most `u32::MAX`.
    counts: Vec<u32>,
    k: usize,
}

impl Counts {
    fn new(text: &Text, heads: &[Head], k: u32) -> Self {
        let k = k as usize;
        let mut counts = vec![1u32; heads.len() * (k + 1)];
        for len in 1..=k {
            for (strand, head) in heads.iter().enumerate() {
                let inside = head.len as usize;
                if len > inside && !head.ends {
                    let next = text.next(strand).iter();
                    let sum = next.map(|&to| counts[to * (k + 1) + len - inside]);
                    counts[strand * (k + 1) + len] = sum.fold(0, u32::saturating_add);
                }
            }
        }
        Self { counts, k }
    }

    /// The walks of `len` bases that begin `inside` bases before the end of a strand, where
    /// there is no break and a link goes on.
    fn behind(&self, text: &Text, strand: usize, inside: u32, len: u32) -> u32 {
        let Some(left) = len.checked_sub(inside) else {
            return 1;
        };
        let next = text.next(strand).iter();
        let counts = next.map(|&to| self.counts[to * (self.k + 1) + left as usize]);
        counts.fold(0, u32::saturating_add)
    }
}

/// Collects the walks of all places.
struct Walks<'t> {
    text: &'t Text,
    heads: Vec<Head>,
    k: u32,
    /// The bases, the first and the last place of walks of `k` bases, and of those to cut,
    /// whose last place is of no use.
    full: Vec<u128>,
    /// The bases, their number and the first place of walks that end early.
    ended: Vec<u128>,
    /// The bases and the length of cut keys.
    cuts: Vec<(u64, u32)>,
    /// Walks still to follow from the begin of a strand: bases, their number, and the strand.
    todo: Vec<(u64, u32, usize)>,
}

fn pack(bases: u64, start: u32, last: u32) -> u128 {
    u128::from(bases) << 64 | u128::from(start) << 32 | u128::from(last)
}

fn bases(walk: u128) -> u64 {
    (walk >> 64) as u64
}

fn start(walk: u128) -> u32 {
    (walk >> 32) as u32
}

impl<'t> Walks<'t> {
    /// Call `visit` with a strand, a place in it, the bases before the next break or the end,
    /// and how many these are, for all places. Of more than 32 these are the first ones.
    fn each(text: &Text, mut visit: impl FnMut(usize, u32, u64, u32, bool)) {
        for strand in 0..text.strands() {
            let places = text.strand(strand);
            let links = !text.next(strand).is_empty();
            let (mut bases, mut len, mut goes_on) = (0u64, 0u32, links);
            for place in places.rev() {
                let Some(base) = text.base(place) else {
                    (bases, len, goes_on) = (0, 0, false);
                    continue;
                };
                bases = u64::from(base) << 62 | bases >> 2;
                len += 1;
                visit(strand, place, bases, len, goes_on);
            }
        }
    }

    /// Follow the walks of a place, which has `len` bases up to the end of its strand, until
    /// they have `most`.
    fn follow(&mut self, strand: usize, place: u32, bases: u64, len: u32, most: u32) {
        self.todo.extend(
            self.text
                .next(strand)
                .iter()
                .map(|&to| (bases & ones(len), len, to)),
        );
        while let Some((bases, len, strand)) = self.todo.pop() {
            let head = self.heads[strand];
            let more = head.len.min(most - len);
            let bases = bases | (head.bases & ones(more)) >> (2 * len);
            let len = len + more;
            if len == most {
                if most < self.k {
                    self.cuts.push((bases, most));
                }
                let last = self.text.strand(strand).start + more - 1;
                self.full.push(pack(bases, place, last));
            } else if head.ends {
                self.ended.push(pack(bases, len, place));
            } else {
                let next = self.text.next(strand).iter();
                self.todo.extend(next.map(|&to| (bases, len, to)));
            }
        }
    }
}

/// For each power of two how many walks of `k` bases there are if no place is followed for more.
fn totals(text: &Text, counts: &Counts, k: u32) -> [u64; 33] {
    let mut totals = [0u64; 33];
    Walks::each(text, |strand, _, _, len, goes_on| {
        if len >= k || !goes_on {
            totals.iter_mut().for_each(|total| *total += 1);
            return;
        }
        // The powers from here on are done.
        let mut most = totals.len();
        for walk in (len + 1..=k).rev() {
            let count = counts.behind(text, strand, len, walk);
            let least = (count - 1)
                .checked_ilog2()
                .map_or(0, |log| log as usize + 1);
            for total in totals.iter_mut().take(most).skip(least) {
                *total += u64::from(count);
            }
            most = most.min(least);
        }
        for total in &mut totals[..most] {
            *total += 1;
        }
    });
    totals
}

/// The table of the first keys, of `k` bases. If there are more walks than `limit`, some keys
/// are cut, or there is no table without `cut`. There is none either if even the shortest walks
/// are too many.
pub(super) fn keys(text: &Text, k: u32, limit: u32, cut: bool) -> Option<(Keys, Paths)> {
    debug_assert!(0 < k && k <= MOST);
    let heads: Vec<_> = (0..text.strands()).map(|i| text.head(i)).collect();
    let counts = Counts::new(text, &heads, k);
    let totals = totals(text, &counts, k);
    let power = totals.iter().rposition(|&total| total <= limit.into())?;
    if power < totals.len() - 1 && !cut {
        return None;
    }
    let mut walks = Walks {
        text,
        heads,
        k,
        full: Vec::with_capacity(totals[power] as usize),
        ended: Vec::new(),
        cuts: Vec::new(),
        todo: Vec::new(),
    };
    Walks::each(text, |strand, place, bases, len, goes_on| {
        if len >= k {
            let walk = pack(bases & ones(k), place, place + k - 1);
            walks.full.push(walk);
        } else if !goes_on {
            walks.ended.push(pack(bases, len, place));
        } else {
            let fits = |&most: &u32| {
                let count = counts.behind(text, strand, len, most);
                power == 32 || count <= 1 << power
            };
            let most = (len + 1..=k).rev().find(fits).unwrap_or(len);
            if most == len {
                // The walk splits right behind the strand.
                walks.cuts.push((bases, len));
                walks.full.push(pack(bases, place, place));
            } else {
                walks.follow(strand, place, bases, len, most);
            }
        }
    });
    let Walks {
        mut full,
        mut ended,
        mut cuts,
        ..
    } = walks;
    full.sort_unstable();
    ended.sort_unstable();
    cuts.sort_unstable();
    cuts.dedup();
    Some(table(text, k, &full, &ended, &cuts))
}

/// Rows from walks in order. A cut key that begins with another one is part of that one.
fn table(
    text: &Text,
    k: u32,
    mut full: &[u128],
    mut ended: &[u128],
    mut cuts: &[(u64, u32)],
) -> (Keys, Paths) {
    let mut keys = Keys::new(k);
    let mut paths = Paths::new(text.len());
    let mut before = (0, 0);
    let mut starts = Vec::new();
    loop {
        // Of walks with the same bits, those that end early have fewer bases.
        let (mut key, mut len) = match (full.first(), ended.first()) {
            (Some(&a), Some(&b)) if bases(a) < bases(b) => (bases(a), k),
            (_, Some(&b)) => (bases(b), start(b)),
            (Some(&a), None) => (bases(a), k),
            (None, None) => break,
        };
        while let Some(&(cut, most)) = cuts.first()
            && cut | !ones(most) < key
        {
            cuts = &cuts[1..];
        }
        let cut = cuts.first().is_some_and(|&(cut, most)| {
            let found = len >= most && key & ones(most) == cut;
            if found {
                (key, len) = (cut, most);
            }
            found
        });
        let count = full
            .iter()
            .take_while(|&&walk| {
                if cut {
                    bases(walk) & ones(len) == key
                } else {
                    len == k && bases(walk) == key
                }
            })
            .count();
        let (now, rest) = full.split_at(count);
        full = rest;
        let count = ended
            .iter()
            .take_while(|&&walk| {
                if cut {
                    bases(walk) & ones(len) == key
                } else {
                    bases(walk) == key && start(walk) == len
                }
            })
            .count();
        let (short, rest) = ended.split_at(count);
        ended = rest;
        starts.clear();
        starts.extend(now.iter().map(|&walk| {
            let last = if cut { END } else { walk as u32 };
            (start(walk), last)
        }));
        starts.extend(short.iter().map(|&walk| (walk as u32, END)));
        starts.sort_unstable();
        starts.dedup();
        let shared = common(before.0, key).min(before.1).min(len);
        before = (key, len);
        let one = starts[0].0 == starts[starts.len() - 1].0;
        let row = if one || cut {
            starts.dedup();
            keys.settled(if cut { len } else { k }, shared, cut && !one)
        } else {
            keys.open(k, shared)
        };
        if one {
            paths.add(starts[0].0, row, SETTLED);
        } else if cut {
            starts
                .iter()
                .for_each(|walk| paths.add(walk.0, row, SETTLED));
        } else {
            starts
                .iter()
                .for_each(|walk| paths.add(walk.0, row, walk.1));
        }
    }
    paths.arrange();
    (keys, paths)
}
