//! The bases of a graph as places, and what follows each and what is in front of it.
//!
//! All strands lie one behind the other. [`END`] is one more place. A walk that reaches a
//! break or has no link to take goes there and stays.
//!
//! An end is a place behind which the next one is not simply the next base: the last one of a
//! strand, and the ones before a break or a base if that is the other of both. So between two
//! ends there are either bases or breaks.

use super::Error;
use crate::fm::CODES;
use crate::records::{Records, RecordsBuilder};
use crate::segments::{Links, Segments};
use core::ops::Range;

/// Behind the last base of every walk.
pub(super) const END: u32 = u32::MAX;
/// Most places, so that no number of one is [`END`] or has another meaning.
const MAX_PLACES: usize = u32::MAX as usize - 1;

/// Places in each [`Part`].
const PART: usize = 64;
/// Bases that are translated together.
const CHUNK: usize = 1 << 12;

/// Some places, in half a cache line.
#[derive(Clone, Copy, Default)]
#[repr(align(32))]
struct Part {
    /// Two bits for each place, the first one in the highest. Breaks have any.
    bases: [u64; 2],
    /// A bit for each place, the first one in the lowest: whether it is an end.
    ends: u64,
    /// How many ends there are before these places.
    before: u64,
}

/// What is behind the ends, which are numbered in order.
#[derive(Clone, Default)]
struct Ends {
    /// Where the places behind each end begin in `next`, then where the last ones end. An end
    /// that is a break has none.
    begins: Vec<u32>,
    /// Places or [`END`].
    next: Vec<u32>,
    /// A bit for each base in front of the first place of all, then in front of the one that
    /// has the number behind each end.
    fronts: Vec<u8>,
}

#[derive(Clone)]
pub(super) struct Text {
    /// One more than there are places for, so that a read can always go on.
    parts: Vec<Part>,
    ends: Ends,
    len: usize,
    bases: usize,
    /// The bases at which a walk can stop.
    pub(super) stops: u8,
}

/// Instead of the strand that ends there.
const INSIDE: u32 = u32::MAX;

impl Text {
    pub(super) fn new(graph: &Segments<'_>) -> Result<(Self, Records), Error> {
        let links = Links::new(graph)?;
        let strands = graph.strands();
        let len = (0..strands).try_fold(0usize, |len, i| len.checked_add(graph.get(i).1.len()));
        let len = len.filter(|&len| len <= MAX_PLACES);
        let len = len.ok_or(Error::TooLarge)?;
        let mut parts = vec![Part::default(); len / PART + 2];
        let mut begins = Vec::with_capacity(strands);
        let mut records = RecordsBuilder::default();
        // For each end its strand, or `INSIDE`, and whether it is a base.
        let mut ends = Vec::with_capacity(strands);
        // The last base of each strand, and whether the first one is a break.
        let mut last = Vec::with_capacity(strands);
        let mut broken = Vec::with_capacity(strands);
        let mut bases = 0;
        let mut chunk = Vec::with_capacity(CHUNK);
        let mut place = 0;
        for strand in 0..strands {
            let (number, side) = graph.get(strand);
            begins.push(place as u32);
            records.place(number, side.len() - 1);
            let mut before = None;
            for start in (0..side.len()).step_by(CHUNK) {
                chunk.clear();
                side.append(&mut chunk, start..side.len().min(start + CHUNK));
                for &byte in &chunk {
                    // 0 for a break, or one more than the base.
                    let code = CODES[usize::from(byte)];
                    match before {
                        None => broken.push(code == 0),
                        Some(before) if (before == 0) != (code == 0) => {
                            parts[(place - 1) / PART].ends |= 1 << ((place - 1) % PART);
                            ends.push((INSIDE, before != 0));
                        }
                        Some(_) => (),
                    }
                    before = Some(code);
                    bases += usize::from(code != 0);
                    let (word, shift) = (place % PART / 32, 62 - 2 * (place % 32));
                    parts[place / PART].bases[word] |= u64::from(code.saturating_sub(1)) << shift;
                    place += 1;
                }
            }
            let code = before.unwrap_or(0);
            last.push(code);
            parts[(place - 1) / PART].ends |= 1 << ((place - 1) % PART);
            ends.push((strand as u32, code != 0));
        }
        let mut before = 0;
        for part in &mut parts {
            part.before = before;
            before += u64::from(part.ends.count_ones());
        }
        let mut text = Self {
            parts,
            ends: Ends::default(),
            len,
            bases,
            stops: 0,
        };
        let mut strands_before = vec![0u8; strands];
        for (strand, &code) in last.iter().enumerate().filter(|(_, code)| **code != 0) {
            for &to in &links.to[links.of(strand)] {
                strands_before[to] |= 1 << (code - 1);
            }
        }
        text.ends = Ends {
            begins: Vec::with_capacity(ends.len() + 1),
            next: Vec::with_capacity(ends.len().max(links.to.len())),
            fronts: Vec::with_capacity(ends.len() + 1),
        };
        text.ends
            .fronts
            .push(strands_before.first().copied().unwrap_or(0));
        // The place of each end is only needed for its base.
        let mut places = text.end_places();
        let mut stops = 0;
        for &(strand, is_base) in &ends {
            let place = places.next().unwrap_or(0);
            let old = text.ends.next.len();
            text.ends.begins.push(old as u32);
            let mut front = 0;
            if strand != INSIDE {
                let strand = strand as usize;
                front = strands_before.get(strand + 1).copied().unwrap_or(0);
                if is_base {
                    let next = links.to[links.of(strand)].iter();
                    let next = next.map(|&to| if broken[to] { END } else { begins[to] });
                    text.ends.next.extend(next);
                }
            }
            text.ends.fronts.push(front);
            if is_base {
                if text.ends.next.len() == old {
                    text.ends.next.push(END);
                }
                if text.ends.next[old..].contains(&END) {
                    stops |= 1 << place;
                }
            }
        }
        text.ends.begins.push(text.ends.next.len() as u32);
        text.stops = stops;
        let records = records.finish().ok_or(Error::TooLarge)?;
        Ok((text, records))
    }

    /// The base of each end in order.
    fn end_places(&self) -> impl Iterator<Item = u8> + use<> {
        let bases: Vec<u8> = self
            .stretches()
            .map(|stretch| self.base(stretch.end - 1))
            .collect();
        bases.into_iter()
    }

    /// What is between two ends, each with the second one, also if these are breaks.
    fn stretches(&self) -> impl Iterator<Item = Range<u32>> {
        let parts = self.parts.iter().zip((0u32..).step_by(PART));
        let ends = parts.flat_map(|(part, begin)| {
            let mut ends = part.ends;
            core::iter::from_fn(move || {
                let end = (ends != 0).then(|| begin + ends.trailing_zeros());
                ends &= ends.wrapping_sub(1);
                end
            })
        });
        let mut begin = 0;
        ends.map(move |end| {
            let stretch = begin..end + 1;
            begin = end + 1;
            stretch
        })
    }

    /// Places with bases up to an end, in order.
    pub(super) fn runs(&self) -> impl Iterator<Item = Range<u32>> {
        let runs = self.stretches().zip(self.ends.begins.windows(2));
        runs.filter(|(_, next)| next[0] < next[1])
            .map(|(run, _)| run)
    }

    pub(super) fn len(&self) -> usize {
        self.len
    }

    /// How many places are no breaks.
    pub(super) fn bases(&self) -> usize {
        self.bases
    }

    /// 0 to 3 for a place that is no break.
    #[inline(always)]
    pub(super) fn base(&self, place: u32) -> u8 {
        let place = place as usize;
        let bases = self.parts[place / PART].bases[place % PART / 32];
        (bases >> (62 - 2 * (place % 32)) & 3) as u8
    }

    /// The bases from a place on, 32 from the highest bits down, and how many there are up to
    /// the next end, or more than 32.
    #[inline(always)]
    pub(super) fn read(&self, place: u32) -> (u64, u32) {
        let (part, at) = (place as usize / PART, place as usize % PART);
        let (this, next) = (&self.parts[part], &self.parts[part + 1]);
        let (high, low) = if at < 32 {
            (this.bases[0], this.bases[1])
        } else {
            (this.bases[1], next.bases[0])
        };
        let shift = 2 * (at % 32);
        let bases = high << shift | low >> 1 >> (63 - shift);
        let ends = this.ends >> at | next.ends << 1 << (63 - at);
        (bases, ends.trailing_zeros() + 1)
    }

    /// The number of the end at a place or of the next one.
    #[inline(always)]
    fn rank(&self, place: u32) -> (usize, bool) {
        let (part, at) = (&self.parts[place as usize / PART], place % PART as u32);
        let before = part.ends & ((1 << at) - 1);
        let rank = part.before as usize + before.count_ones() as usize;
        (rank, part.ends >> at & 1 == 1)
    }

    /// The places behind an end that is a base. There is at least one. Places of breaks are
    /// [`END`], which can come more than once.
    #[inline]
    pub(super) fn behind(&self, end: u32) -> &[u32] {
        let (rank, _) = self.rank(end);
        let begins = &self.ends.begins[rank..rank + 2];
        &self.ends.next[begins[0] as usize..begins[1] as usize]
    }

    /// How many walks there are from a place, which is no break, to those behind it.
    #[inline(always)]
    pub(super) fn count(&self, place: u32) -> usize {
        if self.read(place).1 > 1 {
            1
        } else {
            self.behind(place).len()
        }
    }

    /// The places behind one that is no break. There is at least one, and the same can come
    /// again.
    #[inline]
    pub(super) fn after(&self, place: u32) -> impl Iterator<Item = u32> {
        let is_end = place != END && self.rank(place).1;
        let next = if is_end { self.behind(place) } else { &[] };
        let one = (!is_end).then(|| if place == END { END } else { place + 1 });
        one.into_iter().chain(next.iter().copied())
    }

    /// The bases in front of one that is no break, a bit for each.
    #[inline(always)]
    pub(super) fn front(&self, place: u32) -> u8 {
        let Some(before) = place.checked_sub(1) else {
            return self.ends.fronts[0];
        };
        match self.rank(before) {
            (rank, true) => self.ends.fronts[rank + 1],
            _ => 1 << self.base(before),
        }
    }
}
