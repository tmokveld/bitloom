//! Sorts the walks from all places, one block after the other.
//!
//! The places are first distributed by a few bases. Then each block needs memory for its own
//! walks only. Of all pairs of a key and a start that there may be, each block has a share, as
//! large as its part of all walks. So what becomes of it depends on no other block. Those that
//! need more stop, and divide what the others leave. Only if that is not enough, keys are cut.

use super::Error;
use super::double::double;
use super::list::{List, Pool};
use super::rows::{Collector, Kind, Rows};
use super::sort::{Share, Sorter};
use super::text::Text;
use super::walks::{Reader, common, key, start};
use core::iter::once;
use core::ops::Range;

/// Bases for each block, at least, if there are several.
const LEAST: usize = 1 << 8;
/// What part of all pairs every block can have if others leave so many.
const PART: usize = 16;
/// Most pairs of a block. Lists of their starts and last places then fit 32 bits.
const MOST: usize = 1 << 30;

/// Where the walks from all places go for the first few bases.
struct Blocks {
    /// How many bases.
    len: u32,
    /// For each key of as many bases the places that have it, in order, and how many walks.
    starts: Vec<List>,
    walks: Vec<u32>,
    /// Walks that end before, in order.
    ended: Vec<u128>,
    /// How many walks there are, at most one more than the limit.
    total: u64,
}

impl Blocks {
    /// Stops once there are more than `limit` walks.
    fn new(text: &Text, len: u32, limit: u32, pool: &mut Pool) -> Self {
        let count = 1 << (2 * len);
        let mut blocks = Self {
            len,
            starts: (0..count).map(|_| List::default()).collect(),
            walks: vec![0; count],
            ended: Vec::new(),
            total: 0,
        };
        let mut reader = Reader::new(text);
        for run in text.runs() {
            // From these places no walk meets the end of the run.
            let inside = run.end.saturating_sub(len).max(run.start);
            blocks.total += u64::from(inside - run.start);
            if blocks.total > limit.into() {
                return blocks;
            }
            for start in run.start..inside {
                let block = (text.read(start).0 >> (64 - 2 * len)) as usize;
                blocks.starts[block].push(start, pool);
                blocks.walks[block] += 1;
            }
            for start in inside..run.end {
                let most = u64::from(limit) - blocks.total;
                let fits = blocks.add(start, &mut reader, most as usize, pool);
                if !fits {
                    blocks.total = u64::from(limit) + 1;
                    return blocks;
                }
            }
        }
        blocks.ended.sort_unstable();
        blocks.ended.dedup();
        blocks
    }

    /// Add all walks from a place. Returns `false` if there are more than `most`.
    fn add(&mut self, start: u32, reader: &mut Reader<'_>, most: usize, pool: &mut Pool) -> bool {
        reader.walks.clear();
        if !reader.first(start, self.len, most) {
            return false;
        }
        self.total += reader.walks.len() as u64;
        reader.walks.sort_unstable();
        for walks in reader.walks.chunk_by(|&a, &b| key(a) == key(b)) {
            let key = key(walks[0]);
            if (key & 63) as u32 == self.len {
                let block = (key >> (64 - 2 * self.len)) as usize;
                self.starts[block].push(start, pool);
                self.walks[block] += walks.len() as u32;
            } else {
                self.ended.extend(walks);
            }
        }
        true
    }

    fn give(self, pool: &mut Pool) {
        self.starts.into_iter().for_each(|list| list.give(pool));
    }
}

/// How the work is divided. Without cuts the rows do not depend on it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sizes {
    /// Most bases that the places of a block have in common.
    pub(super) block: u32,
    /// Most bases of a key that is made longer by reading on. Longer ones are joined. A power of
    /// two, as the order is.
    pub(super) depth: u32,
    /// Every block can have so many pairs if others leave them, or a part of all.
    pub(super) enough: usize,
}

impl Sizes {
    pub(super) fn new(bases: usize) -> Self {
        // More blocks than that would have few bases each.
        let block = (bases / LEAST).max(1).ilog2() / 2;
        Self {
            block: block.clamp(1, 4),
            depth: 256,
            enough: 1 << 22,
        }
    }
}

/// A block with keys that are still open, since it needs more than its share.
struct Stopped {
    /// Which open rows are its keys.
    open: Range<usize>,
    /// How many pairs are settled, before any rows are merged, and how many are not.
    settled: usize,
    waiting: usize,
    share: usize,
    /// How many pairs it could have when it stopped.
    most: usize,
}

/// How many pairs there can be.
#[derive(Clone, Copy)]
struct Limit {
    all: usize,
    /// Most for one block, unless its share is more.
    one: usize,
}

/// Read blocks that stopped further with what the others leave, until all keys are done.
fn go_on(
    mut rows: Rows,
    mut stopped: Vec<Stopped>,
    limit: Limit,
    order: u32,
    sorter: &mut Sorter<'_>,
    pool: &mut Pool,
) -> Rows {
    while !stopped.is_empty() {
        let sum = |count: fn(&Stopped) -> usize| stopped.iter().map(count).sum::<usize>();
        let (shares, settled) = (sum(|block| block.share), sum(|block| block.settled));
        // All that other rows do not need. Those that were merged count as what they are now.
        let own = settled + sum(|block| block.waiting);
        let left = limit.all + own - rows.pairs();
        let share = |block: &Stopped| {
            let more = left as u128 * block.share as u128 / shares as u128;
            block.share.max((more as usize).min(limit.one))
        };
        // Cut once open keys can hardly have more pairs than before.
        let old = sum(|block| block.most) - settled;
        let now = stopped.iter().map(share).sum::<usize>() - settled;
        let cut = 4 * now as u128 <= 5 * old as u128;
        let mut new = Collector::new(order);
        let mut blocks = core::mem::take(&mut stopped).into_iter().peekable();
        let mut opened = 0;
        let mut all = rows.all();
        while let Some(mut row) = all.next() {
            let is_open = matches!(row.kind, Kind::Open { .. });
            let Some(block) = blocks.next_if(|block| is_open && block.open.start == opened) else {
                opened += usize::from(is_open);
                new.copy(&rows, row, pool);
                continue;
            };
            let most = share(&block);
            let count = block.open.len();
            sorter.begin_again(
                &rows,
                once(row.clone()).chain(all.clone()),
                count,
                block.settled,
            );
            let done = sorter.read(Share { most, cut }, false);
            let begin = new.opened();
            // Others of its rows are in between.
            while opened < block.open.end {
                if matches!(row.kind, Kind::Open { .. }) {
                    sorter.hand_over(&mut new, pool);
                    opened += 1;
                } else {
                    new.copy(&rows, row, pool);
                }
                if opened == block.open.end {
                    break;
                }
                row = all.next().expect("the block has more open rows");
            }
            if !done {
                stopped.push(Stopped {
                    open: begin..new.opened(),
                    settled: sorter.settled(),
                    waiting: sorter.waiting(),
                    share: block.share,
                    most,
                });
            }
        }
        rows.give(pool);
        rows = new.finish(pool);
    }
    rows
}

/// The rows of a graph, with at most `limit` pairs of a key and a start, those of keys that are
/// still read counted for each last place.
pub(super) fn rows(
    text: &Text,
    order: u32,
    limit: u32,
    sizes: Sizes,
    pool: &mut Pool,
) -> Result<Rows, Error> {
    let bases = text.bases();
    if bases > limit as usize {
        return Err(Error::Limit { bases });
    }
    let depth = sizes.depth.min(order);
    let mut len = sizes.block.min(depth);
    let blocks = loop {
        let blocks = Blocks::new(text, len, limit, pool);
        // One base always fits.
        if blocks.total <= limit.into() || len == 1 {
            break blocks;
        }
        blocks.give(pool);
        len -= 1;
    };
    let Blocks {
        starts,
        walks,
        ended,
        total,
        ..
    } = blocks;
    if walks.iter().any(|&walks| walks as usize > MOST) {
        return Err(Error::TooLarge);
    }
    let mut rows = Collector::new(order);
    let mut sorter = Sorter::new(text, depth, depth == order);
    let mut stopped = Vec::new();
    let limit = Limit {
        all: limit as usize,
        one: sizes.enough.max(limit as usize / PART).min(MOST),
    };
    let mut ended = ended.chunk_by(|&a, &b| key(a) == key(b)).peekable();
    let mut list = Vec::new();
    let mut before = None;
    let mut shared = |now: u64| before.replace(now).map_or(0, |before| common(before, now));
    for (i, (starts, walks)) in starts.into_iter().zip(walks).enumerate() {
        let now = (i as u64) << (64 - 2 * len) | u64::from(len);
        while let Some(walks) = ended.next_if(|walks| key(walks[0]) < now) {
            list.clear();
            list.extend(walks.iter().map(|&walk| start(walk)));
            rows.push(shared(key(walks[0])), &list, pool);
        }
        if walks == 0 {
            continue;
        }
        let paths = &mut sorter.paths[0];
        let reader = &mut sorter.reader;
        paths.clear();
        starts.drain(pool, |start| {
            if text.read(start).1 >= len {
                paths.push((start, start + len - 1));
                return;
            }
            reader.walks.clear();
            reader.first(start, len, usize::MAX);
            let found = &mut reader.walks;
            found.retain(|&walk| key(walk) == now);
            found.sort_unstable();
            found.dedup();
            paths.extend(found.iter().map(|&walk| (start, walk as u32)));
        });
        let most = limit.all as u128 * u128::from(walks) / u128::from(total);
        let most = (most as usize).min(MOST);
        sorter.begin(len, shared(now));
        let done = sorter.read(Share { most, cut: false }, true);
        let begin = rows.opened();
        sorter.hand_over(&mut rows, pool);
        if !done {
            stopped.push(Stopped {
                open: begin..rows.opened(),
                settled: sorter.settled(),
                waiting: sorter.waiting(),
                share: most,
                most,
            });
        }
    }
    debug_assert!(
        ended.next().is_none(),
        "no walk that ends is behind the last block"
    );
    let all = limit.all;
    let rows = go_on(rows.finish(pool), stopped, limit, order, &mut sorter, pool);
    Ok(double(rows, text, (depth, order), all, pool))
}
