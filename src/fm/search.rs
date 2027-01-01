//! Search one pattern base by base, from its last base to its first.
//!
//! Each base is read when it is needed. To read many before the search begins would add work
//! between two searches, and the processor could overlap less of them.

use super::CODES;
use super::fronts::Fronts;
use crate::dna::Record;

/// The base at `at`: 0 to 3 for A, C, G and T, more for a break.
#[inline(always)]
pub(super) fn base(pattern: &Record<'_>, at: usize) -> usize {
    let code = match pattern {
        Record::Ascii(text) => CODES[usize::from(text[at])],
        // As the builder reads them.
        Record::Trusted(text) => CODES[usize::from(text[at])].max(1),
        Record::Packed(view) => view.get(at).map_or(0, |base| CODES[usize::from(base)]),
    };
    usize::from(code.wrapping_sub(1))
}

/// Whether both strands of a pattern are the same. Not if it has a break.
pub(super) fn is_palindrome(pattern: &Record<'_>) -> bool {
    let len = pattern.len();
    // A base in the middle would have to be its own complement.
    (0..len.div_ceil(2)).all(|at| base(pattern, at) ^ 3 == base(pattern, len - 1 - at))
}

/// How far the search for a pattern has come.
#[derive(Clone, Copy)]
pub(super) struct Search<'p> {
    pattern: Record<'p>,
    /// Whether to search the reverse complement.
    reverse: bool,
    /// Bases to go.
    left: usize,
    /// The first row that begins with the bases so far, and the end.
    pub(super) rows: (usize, usize),
}

impl<'p> Search<'p> {
    /// The search for an empty pattern, which has no matches.
    pub(super) const NONE: Self = Self {
        pattern: Record::Ascii(&[]),
        reverse: false,
        left: 0,
        rows: (0, 0),
    };

    /// Take the last base of a pattern or of its reverse complement.
    #[inline(always)]
    pub(super) fn new(fronts: &Fronts, pattern: Record<'p>, reverse: bool) -> Self {
        let mut search = Self {
            pattern,
            reverse,
            left: pattern.len(),
            rows: (0, 0),
        };
        if search.left > 0 {
            let base = search.next();
            if base < 4 {
                search.rows = fronts.one(base);
            }
        }
        search
    }

    /// Whether another base can make a difference.
    #[inline(always)]
    pub(super) fn goes_on(&self) -> bool {
        (self.rows.0 < self.rows.1) & (self.left > 0)
    }

    /// Take one base more, of which there must be one.
    #[inline(always)]
    pub(super) fn step(&mut self, fronts: &Fronts) {
        let base = self.next();
        self.rows = if base < 4 {
            fronts.extend(base, self.rows)
        } else {
            (0, 0)
        };
    }

    #[inline(always)]
    fn next(&mut self) -> usize {
        self.left -= 1;
        if self.reverse {
            // The complement of a break is still more than 3.
            base(&self.pattern, self.pattern.len() - 1 - self.left) ^ 3
        } else {
            base(&self.pattern, self.left)
        }
    }
}
