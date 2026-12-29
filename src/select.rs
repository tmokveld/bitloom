//! Selects words by the smallest hash in windows of consecutive hashes. This is what
//! minimizers and syncmers share: the way from a record to chunks of packed bases,
//! and two loops over the windows of a chunk that give the same results.

use crate::dna::{PackedDna, PackedDnaView, Record};
use crate::kmer::DnaKmer;
use core::fmt;

mod lanes;
#[cfg(test)]
pub(crate) mod oracle;
#[cfg(not(feature = "simd"))]
mod portable;
#[cfg(feature = "simd")]
mod simd;
mod single;

#[cfg(test)]
pub(crate) use lanes::PER;
pub(crate) use lanes::{CHUNK, MAX_W, Selector};

pub(crate) type Select = fn(&mut Selector, PackedDnaView<'_>, Shape, usize);

/// A record that exceeds the limit for collecting `u32` positions.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct RecordTooLong {
    /// Number of bases in the record, including breaks.
    pub len: usize,
}

impl fmt::Display for RecordTooLong {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "record of {} bases exceeds the limit of {} for u32 positions",
            self.len,
            u32::MAX
        )
    }
}

impl core::error::Error for RecordTooLong {}

/// The lengths of a scan.
#[derive(Clone, Copy)]
pub(crate) struct Shape {
    /// Number of bases that are hashed together.
    pub(crate) t: usize,
    /// Number of bases that have a rank. That is the hash if this equals `t`, and else the
    /// smallest hash of the parts that start at 0, `w`, `2 * w` and so on up to `k - t`,
    /// which is a multiple of `w`.
    pub(crate) k: usize,
    /// Number of ranks in each window.
    pub(crate) w: usize,
}

impl Shape {
    /// Number of bases in each window.
    pub(crate) fn span(self) -> usize {
        self.k + self.w - 1
    }
}

/// What all scanners have in common.
pub(crate) struct Scan {
    pub(crate) shape: Shape,
    /// Number of bases in the word of a hit.
    word: usize,
    pub(crate) selector: Selector,
    /// A chunk of an ASCII record.
    packed: PackedDna,
}

/// Another with buffers of its own.
impl Clone for Scan {
    fn clone(&self) -> Self {
        Self::new(self.shape, self.word)
    }
}

impl Scan {
    /// `t` and `k` are in `1..=32` and `w` in `1..=MAX_W`. A window has at least `word`
    /// bases.
    pub(crate) fn new(shape: Shape, word: usize) -> Self {
        Self {
            shape,
            word,
            selector: Selector::new(),
            packed: PackedDna::default(),
        }
    }

    /// Visit `(bases, first, starts)` for every part of the record. The starts are
    /// relative to `bases`, which begin at `first`. Add `base` to each.
    #[inline(always)]
    fn chunks(
        &mut self,
        record: Record<'_>,
        select: Select,
        mut visit: impl FnMut(PackedDnaView<'_>, usize, usize, &[u16]),
    ) {
        let span = self.shape.span();
        let windows = (record.len() + 1).saturating_sub(span);
        // One past the last start.
        let mut next = 0usize;
        let mut first = 0;
        while first < windows {
            let count = (windows - first).min(CHUNK);
            let range = first..first + count + span - 1;
            let bases = match record {
                Record::Ascii(text) => {
                    self.packed.repack(&text[range]);
                    self.packed.view()
                }
                Record::Trusted(text) => {
                    self.packed.repack_trusted(&text[range]);
                    self.packed.view()
                }
                Record::Packed(view) => view.slice(range).expect("the range is in the record"),
            };
            select(
                &mut self.selector,
                bases,
                self.shape,
                next.saturating_sub(first),
            );
            for (base, starts) in self.selector.starts() {
                visit(bases, first, base, starts);
                if let Some(x) = starts.last() {
                    next = (first + 1).wrapping_add(base).wrapping_add(usize::from(*x));
                }
            }
            first += count;
        }
    }

    /// Visit the start and the word of every hit.
    #[inline(always)]
    pub(crate) fn words(
        &mut self,
        record: Record<'_>,
        select: Select,
        mut visit: impl FnMut(usize, DnaKmer),
    ) {
        let word = self.word;
        self.chunks(
            record,
            select,
            #[inline(always)]
            |bases, first, base, starts| {
                for x in starts {
                    let at = base.wrapping_add(usize::from(*x));
                    visit(first + at, bases.word(at, word));
                }
            },
        );
    }

    #[inline(never)]
    pub(crate) fn append_positions<'out>(
        &mut self,
        record: Record<'_>,
        select: Select,
        out: &'out mut Vec<u32>,
    ) -> Result<&'out [u32], RecordTooLong> {
        let len = record.len();
        if len > u32::MAX as usize {
            return Err(RecordTooLong { len });
        }
        let first_new = out.len();
        self.chunks(record, select, |_, first, base, starts| {
            let base = first.wrapping_add(base) as u32;
            out.extend(starts.iter().map(|x| base.wrapping_add(u32::from(*x))));
        });
        Ok(&out[first_new..])
    }
}
