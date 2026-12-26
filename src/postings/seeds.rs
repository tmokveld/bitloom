//! Collects seeds and sorts them in the memory that they already have.
//!
//! Seeds are split into parts by their codes. Within every chunk the seeds of a part are
//! moved next to each other. Then the pieces of one part at a time are copied together,
//! sorted and written back. A second copy of all seeds would double the memory.

use super::lines::home;
use core::mem;

/// A key, scrambled, and its place with the strand in the low two bits.
pub(super) type Seed = (u64, u64);

/// Seeds in one allocation.
pub(super) const CHUNK: usize = 1 << 18;

/// Seeds that are sorted together, on average. They fit a cache.
pub(super) const PART: usize = 1 << 14;

/// With more parts, their pieces would get short and the list of pieces long.
const MAX_PARTS: usize = 1 << 15;

/// Seeds as they come.
#[derive(Default)]
pub(super) struct Seeds {
    /// All full but the last, so that seeds are not copied as their number grows.
    chunks: Vec<Vec<Seed>>,
}

impl Seeds {
    #[inline]
    pub(super) fn push(&mut self, seed: Seed) {
        match self.chunks.last_mut() {
            Some(chunk) if chunk.len() < CHUNK => chunk.push(seed),
            _ => self.chunks.push(vec![seed]),
        }
    }

    pub(super) fn len(&self) -> usize {
        self.chunks.iter().map(Vec::len).sum()
    }

    /// Sort by code. Seeds with equal codes stay in the order in which they came.
    pub(super) fn sort(self, bits: u32) -> Sorted {
        let parts = self.len().div_ceil(PART).clamp(1, MAX_PARTS);
        let part = |seed: &Seed| home(seed.0, bits, parts as u64);
        let mut spare = Vec::new();
        let split = |mut chunk: Vec<Seed>| {
            let mut ends = vec![0; parts + 1];
            for seed in &chunk {
                ends[part(seed) + 1] += 1;
            }
            for i in 0..parts {
                ends[i + 1] += ends[i];
            }
            // `ends[i]` goes from the begin of part i to its end, the begin of the next.
            spare.resize(chunk.len(), (0, 0));
            for seed in &chunk {
                let end = &mut ends[part(seed)];
                spare[*end as usize] = *seed;
                *end += 1;
            }
            mem::swap(&mut chunk, &mut spare);
            Pieces { seeds: chunk, ends }
        };
        let mut sorted = Sorted {
            chunks: self.chunks.into_iter().map(split).collect(),
            parts,
        };
        let mut buffer = Vec::new();
        for part in 0..parts {
            sorted.copy(part, &mut buffer);
            buffer.sort_by_key(|seed| seed.0);
            let mut rest = &buffer[..];
            for chunk in &mut sorted.chunks {
                let range = chunk.range(part);
                let (piece, others) = rest.split_at(range.len());
                chunk.seeds[range].copy_from_slice(piece);
                rest = others;
            }
        }
        sorted
    }
}

/// A chunk with the seeds of each part next to each other.
struct Pieces {
    seeds: Vec<Seed>,
    /// Where each part ends.
    ends: Vec<u32>,
}

impl Pieces {
    fn range(&self, part: usize) -> core::ops::Range<usize> {
        let begin = if part == 0 { 0 } else { self.ends[part - 1] };
        begin as usize..self.ends[part] as usize
    }
}

/// Seeds in the order of their codes. A part goes through its pieces in all chunks.
pub(super) struct Sorted {
    chunks: Vec<Pieces>,
    parts: usize,
}

impl Sorted {
    fn copy(&self, part: usize, buffer: &mut Vec<Seed>) {
        buffer.clear();
        for chunk in &self.chunks {
            buffer.extend_from_slice(&chunk.seeds[chunk.range(part)]);
        }
    }

    /// Visit the seeds of each key together.
    pub(super) fn for_each_key(&self, mut visit: impl FnMut(&[Seed])) {
        let mut buffer = Vec::new();
        for part in 0..self.parts {
            self.copy(part, &mut buffer);
            buffer.chunk_by(|a, b| a.0 == b.0).for_each(&mut visit);
        }
    }
}
