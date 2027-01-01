//! The bases of a graph as places, and what follows each and what is in front of it.
//!
//! All strands lie one behind the other. [`END`] is one more place. A walk that reaches a
//! break or has no link to take goes there and stays.

use super::Error;
use crate::fm::CODES;
use crate::records::{Records, RecordsBuilder};
use crate::segments::{Links, Segments};

/// Behind the last base of every walk.
pub(super) const END: u32 = u32::MAX;
/// Most places, so that no number of one is [`END`] or has another meaning.
const MAX_PLACES: usize = u32::MAX as usize - 1;

/// What is stored instead of a base for a break.
const BREAK: u8 = 4;
/// Added for the last base of a strand.
const LAST: u8 = 8;

/// Bases at the begin of a strand.
#[derive(Clone, Copy)]
pub(super) struct Head {
    /// The first 32, or those before a break, from the highest bits down.
    pub(super) bases: u64,
    /// How many of these there are.
    pub(super) len: u32,
    /// Whether a break or nothing at all comes next, so that no walk goes on.
    pub(super) ends: bool,
}

#[derive(Clone)]
pub(super) struct Text {
    /// 0 to 3 for a base or [`BREAK`], and [`LAST`].
    bases: Vec<u8>,
    /// Where each strand begins, then the end.
    begins: Vec<u32>,
    links: Links,
    /// For each strand the bases in front of its first one, a bit for each.
    fronts: Vec<u8>,
    /// The bases at which a walk can stop.
    pub(super) stops: u8,
}

impl Text {
    pub(super) fn new(graph: &Segments<'_>) -> Result<(Self, Records), Error> {
        let links = Links::new(graph)?;
        let strands = graph.strands();
        let len = (0..strands).try_fold(0usize, |len, i| len.checked_add(graph.get(i).1.len()));
        let len = len.filter(|&len| len <= MAX_PLACES);
        let mut bases = Vec::with_capacity(len.ok_or(Error::TooLarge)?);
        let mut begins = Vec::with_capacity(strands + 1);
        let mut records = RecordsBuilder::default();
        for i in 0..strands {
            let (number, side) = graph.get(i);
            begins.push(bases.len() as u32);
            records.place(number, side.len() - 1);
            let old = bases.len();
            side.append(&mut bases, 0..side.len());
            for base in &mut bases[old..] {
                *base = CODES[usize::from(*base)].wrapping_sub(1).min(BREAK);
            }
            if let Some(last) = bases.last_mut() {
                *last |= LAST;
            }
        }
        begins.push(bases.len() as u32);
        let records = records.finish().ok_or(Error::TooLarge)?;
        let mut text = Self {
            bases,
            begins,
            links,
            fronts: vec![0; strands],
            stops: 0,
        };
        for strand in 0..strands {
            let last = text.begins[strand + 1] - 1;
            let Some(base) = text.base(last) else {
                continue;
            };
            for &to in &text.links.to[text.links.of(strand)] {
                text.fronts[to] |= 1 << base;
            }
        }
        text.stops = text.find_stops();
        Ok((text, records))
    }

    fn find_stops(&self) -> u8 {
        let mut stops = 0;
        for (at, pair) in self.bases.windows(2).enumerate() {
            if pair[0] < BREAK && pair[1] & !LAST == BREAK {
                stops |= 1 << self.bases[at];
            }
        }
        for strand in 0..self.strands() {
            let last = self.begins[strand + 1] - 1;
            if let Some(base) = self.base(last)
                && self.after(last).any(|place| place == END)
            {
                stops |= 1 << base;
            }
        }
        stops
    }

    pub(super) fn len(&self) -> usize {
        self.bases.len()
    }

    /// How many places are no breaks.
    pub(super) fn bases(&self) -> usize {
        self.bases
            .iter()
            .filter(|&&base| base & !LAST != BREAK)
            .count()
    }

    pub(super) fn strands(&self) -> usize {
        self.fronts.len()
    }

    /// The places of a strand.
    pub(super) fn strand(&self, strand: usize) -> core::ops::Range<u32> {
        self.begins[strand]..self.begins[strand + 1]
    }

    /// The strands that follow one.
    pub(super) fn next(&self, strand: usize) -> &[usize] {
        &self.links.to[self.links.of(strand)]
    }

    /// The strand of a place.
    fn find(&self, place: u32) -> usize {
        self.begins.partition_point(|&begin| begin <= place) - 1
    }

    /// 0 to 3, `None` for a break.
    #[inline]
    pub(super) fn base(&self, place: u32) -> Option<u8> {
        let base = self.bases[place as usize] & !LAST;
        (base < BREAK).then_some(base)
    }

    /// The places behind one. There is at least one, and the same can come again.
    #[inline]
    pub(super) fn after(&self, place: u32) -> impl Iterator<Item = u32> {
        let inside = place != END && self.bases[place as usize] & LAST == 0;
        let (one, next): (_, &[usize]) = if inside {
            (Some(place + 1), &[])
        } else if place == END {
            (Some(END), &[])
        } else {
            let next = self.next(self.find(place));
            (next.is_empty().then_some(END), next)
        };
        let next = next.iter().map(|&strand| self.begins[strand]);
        let stop = |place: u32| place == END || self.base(place).is_none();
        let places = one.into_iter().chain(next);
        places.map(move |place| if stop(place) { END } else { place })
    }

    /// The bases in front of one that is no break, a bit for each.
    #[inline]
    pub(super) fn front(&self, place: u32) -> u8 {
        match (place as usize).checked_sub(1).map(|at| self.bases[at]) {
            Some(base) if base & LAST == 0 => 1 << base & 15,
            _ => self.fronts[self.find(place)],
        }
    }

    pub(super) fn head(&self, strand: usize) -> Head {
        let places = self.strand(strand);
        let (mut bases, mut len) = (0, 0);
        for place in places.clone().take(32) {
            let Some(base) = self.base(place) else {
                let ends = true;
                return Head { bases, len, ends };
            };
            bases |= u64::from(base) << (62 - 2 * len);
            len += 1;
        }
        let whole = len as usize == places.len();
        let ends = whole && self.next(strand).is_empty();
        Head { bases, len, ends }
    }
}
