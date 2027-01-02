//! Walks, and what they spell.

use super::text::{END, Text};

/// Most bases that are read at once. What a walk spells fits 58 bits, and how long it is 6.
pub(super) const MOST: u32 = 29;

/// The bits of the first `len` bases.
fn ones(len: u32) -> u64 {
    u64::MAX.checked_shl(64 - 2 * len).unwrap_or(0)
}

/// What a walk spells, with the number of its bases if it ends early, the place that it begins
/// at, and its last one, or `END`. In this order, so that walks with the same bases are side by
/// side, after shorter ones.
pub(super) fn pack(bases: u64, len: u32, start: u32, last: u32) -> u128 {
    u128::from(bases | u64::from(len)) << 64 | u128::from(start) << 32 | u128::from(last)
}

pub(super) fn key(walk: u128) -> u64 {
    (walk >> 64) as u64
}

pub(super) fn start(walk: u128) -> u32 {
    (walk >> 32) as u32
}

/// Bases that two keys have in common.
pub(super) fn common(a: u64, b: u64) -> u32 {
    let same = (a ^ b).leading_zeros() / 2;
    same.min((a & 63) as u32).min((b & 63) as u32)
}

/// Reads walks.
pub(super) struct Reader<'t> {
    pub(super) text: &'t Text,
    /// What was read, each as [`pack`] has it.
    pub(super) walks: Vec<u128>,
    /// The bases so far, how many these are, and the last place.
    todo: Vec<(u64, u32, u32)>,
}

impl<'t> Reader<'t> {
    pub(super) fn new(text: &'t Text) -> Self {
        Self {
            text,
            walks: Vec::new(),
            todo: Vec::new(),
        }
    }

    /// Follow a walk for `len` bases behind its last place. Returns `false` if there are more
    /// than `most` walks with those before, and then not all of them are there.
    #[inline(always)]
    pub(super) fn follow(&mut self, from: u32, last: u32, len: u32, most: usize) -> bool {
        let (bases, run) = self.text.read(last);
        if run > len {
            let bases = bases << 2 & ones(len);
            self.walks.push(pack(bases, len, from, last + len));
            return self.walks.len() <= most;
        }
        self.branch(from, last, len, most)
    }

    #[inline(never)]
    fn branch(&mut self, from: u32, last: u32, len: u32, most: usize) -> bool {
        let text = self.text;
        self.todo.clear();
        self.todo.push((0, 0, last));
        while let Some((bases, had, last)) = self.todo.pop() {
            let (more, run) = text.read(last);
            let run = run - 1;
            if had + run >= len {
                let bases = (bases | more << 2 >> (2 * had)) & ones(len);
                self.walks.push(pack(bases, len, from, last + len - had));
            } else {
                let bases = bases | (more << 2 & ones(run)) >> (2 * had);
                let (had, last) = (had + run, last + run);
                for &next in text.behind(last) {
                    if next == END {
                        self.walks.push(pack(bases, had, from, END));
                        continue;
                    }
                    let bases = bases | u64::from(text.base(next)) << (62 - 2 * had);
                    if had + 1 == len {
                        self.walks.push(pack(bases, len, from, next));
                    } else {
                        self.todo.push((bases, had + 1, next));
                    }
                }
            }
            if self.walks.len() + self.todo.len() > most {
                return false;
            }
        }
        true
    }

    /// The walks of `len` bases from a place on.
    pub(super) fn first(&mut self, start: u32, len: u32, most: usize) -> bool {
        let old = self.walks.len();
        let base = u64::from(self.text.base(start)) << 62;
        if len == 1 {
            self.walks.push(pack(base, 1, start, start));
            return self.walks.len() <= most;
        }
        let fits = self.follow(start, start, len - 1, most);
        for walk in &mut self.walks[old..] {
            let key = key(*walk);
            let (bases, had) = (key & !63, key & 63);
            *walk = pack(base | bases >> 2, had as u32 + 1, start, *walk as u32);
        }
        fits
    }
}

/// Whether walks with the same bases, in order, have the same last places for each start. Then
/// whatever follows one of the starts follows all.
pub(super) fn meets(walks: &[u128]) -> bool {
    let lasts = walks.chunk_by(|&a, &b| start(a) == start(b));
    let mut lasts = lasts.map(|walks| walks.iter().map(|&walk| walk as u32));
    let first = lasts.next();
    first.is_none_or(|first| lasts.all(|lasts| lasts.eq(first.clone())))
}

/// Sorts many walks.
#[derive(Default)]
pub(super) struct Radix {
    spare: Vec<u128>,
    counts: Vec<u32>,
}

impl Radix {
    pub(super) fn sort(&mut self, walks: &mut Vec<u128>) {
        let n = walks.len();
        if n < 1 << 11 {
            walks.sort_unstable();
            return;
        }
        let bits = (n.ilog2() - 1).min(16);
        let of = |walk: u128| (walk >> (128 - bits)) as usize;
        self.counts.clear();
        self.counts.resize((1 << bits) + 1, 0);
        for &walk in &*walks {
            self.counts[of(walk) + 1] += 1;
        }
        let mut sum = 0;
        for count in &mut self.counts {
            sum += *count;
            *count = sum;
        }
        self.spare.clear();
        self.spare.resize(n, 0);
        for &walk in &*walks {
            let at = &mut self.counts[of(walk)];
            self.spare[*at as usize] = walk;
            *at += 1;
        }
        let mut begin = 0;
        for &end in &self.counts[..1 << bits] {
            let end = end as usize;
            if end - begin > 1 {
                self.spare[begin..end].sort_unstable();
            }
            begin = end;
        }
        core::mem::swap(walks, &mut self.spare);
    }
}
