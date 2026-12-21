//! Gather the kept pairs of a window into the low bits.

use crate::window::Pair;

/// Stages that can move a pair of a 32-base window: 1, 2, 4, 8, 16 places.
pub(super) const STAGES: usize = 5;

/// A routing network for one set of kept pairs. Stage n moves pairs down by
/// 2^n places. A set bit marks the **destination** of a move, so each stage
/// is one shift and one bitwise selection.
#[derive(Clone, Copy, Debug)]
pub(super) struct Network {
    stages: [u64; STAGES],
    keep: u64,
}

impl Network {
    /// Route the pairs of `kept`, bit j standing for pair j, to 0, 1, 2, ...
    /// Other pairs of the word are dropped, whatever they hold.
    /// Resolving the low binary digits of each distance first never sends
    /// two kept pairs to the same place.
    pub(super) fn new(kept: u32) -> Self {
        let mut stages = [0; STAGES];
        let mut rank = 0;
        for start in (0..32).filter(|j| kept >> j & 1 != 0) {
            let mut place = start;
            for (n, stage) in stages.iter_mut().enumerate() {
                if (start - rank) >> n & 1 != 0 {
                    place -= 1 << n;
                    *stage |= 3 << (2 * place);
                }
            }
            debug_assert_eq!(place, rank);
            rank += 1;
        }
        Self {
            stages,
            keep: crate::window::low(2 * rank),
        }
    }

    /// Stages up to the last one that moves anything.
    pub(super) fn depth(&self) -> usize {
        STAGES - self.stages.iter().rev().take_while(|s| **s == 0).count()
    }

    /// Requires `DEPTH >= self.depth()`.
    #[inline(always)]
    pub(super) fn gather<const DEPTH: usize>(&self, mut window: Pair) -> Pair {
        for n in 0..DEPTH {
            let moved = window.shr(2 << n);
            window = Pair::splat(self.stages[n]).choose(moved, window);
        }
        window.and(Pair::splat(self.keep))
    }
}
