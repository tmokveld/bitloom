//! Codes at consecutive starts, handed over together.

use crate::window::LANES;

/// The codes at eight consecutive starts, for consumers that process
/// several at once. Lane `j` belongs to start `start() + j`.
///
/// Only live lanes hold a hit. The code of any other lane is unspecified,
/// because its window contains a break or passes the end of the record.
#[derive(Clone, Copy, Debug)]
pub struct Block {
    pub(crate) start: usize,
    pub(crate) live: u8,
    pub(crate) codes: [u64; LANES],
}

impl Block {
    /// Number of lanes.
    pub const LANES: usize = LANES;

    /// Start of the window in lane zero.
    #[inline(always)]
    pub fn start(&self) -> usize {
        self.start
    }

    /// One bit per lane, lane zero lowest.
    #[inline(always)]
    pub fn live(&self) -> u8 {
        self.live
    }

    /// Whether every lane holds a hit.
    #[inline(always)]
    pub fn is_full(&self) -> bool {
        self.live == u8::MAX
    }

    /// All lanes. Consult [`Self::live`] unless the block is full.
    ///
    /// With AVX-512, one load of all 64 bytes is a good default. Two loads of 32
    /// bytes can be much faster after a forward scan of k-mers with `k < 30` in a
    /// format that has the first base in the low digits. Compilers may write those
    /// codes in parts, and a load of the whole block then waits for them.
    #[inline(always)]
    pub fn codes(&self) -> &[u64; LANES] {
        &self.codes
    }

    /// The live lanes as `(start, code)`, in increasing order.
    #[inline(always)]
    pub fn hits(self) -> impl Iterator<Item = (usize, u64)> {
        (0..LANES)
            .filter(move |j| self.live >> j & 1 != 0)
            .map(move |j| (self.start + j, self.codes[j]))
    }

    /// Write the live codes to the front of `out` and return their number.
    /// The rest of `out` is unspecified.
    #[inline(always)]
    pub fn compact(&self, out: &mut [u64; LANES]) -> usize {
        if self.is_full() {
            *out = self.codes;
            return LANES;
        }
        let mut n = 0;
        for (j, &code) in self.codes.iter().enumerate() {
            // At most j lanes precede this one, so n stays in bounds.
            out[n] = code;
            n += usize::from(self.live >> j & 1);
        }
        n
    }
}
