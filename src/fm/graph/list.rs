//! Long lists in pieces, so that no number is copied when a list grows, and pieces that one
//! list has done with are used by another.

/// Numbers in a piece.
const PIECE: usize = 1 << 14;

/// Pieces that are free.
#[derive(Default)]
pub(super) struct Pool(Vec<Vec<u32>>);

impl Pool {
    pub(super) fn take(&mut self) -> Vec<u32> {
        self.0.pop().unwrap_or_else(|| Vec::with_capacity(PIECE))
    }

    pub(super) fn give(&mut self, mut piece: Vec<u32>) {
        piece.clear();
        self.0.push(piece);
    }
}

/// A list that only grows.
#[derive(Default)]
pub(super) struct List {
    pieces: Vec<Vec<u32>>,
}

impl List {
    #[inline(always)]
    pub(super) fn push(&mut self, number: u32, pool: &mut Pool) {
        match self.pieces.last_mut() {
            Some(piece) if piece.len() < PIECE => piece.push(number),
            _ => {
                let mut piece = pool.take();
                piece.push(number);
                self.pieces.push(piece);
            }
        }
    }

    pub(super) fn len(&self) -> usize {
        let last = self.pieces.last().map_or(0, Vec::len);
        (self.pieces.len().max(1) - 1) * PIECE + last
    }

    #[inline(always)]
    pub(super) fn get(&self, i: usize) -> u32 {
        self.pieces[i / PIECE][i % PIECE]
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = u32> {
        self.pieces.iter().flatten().copied()
    }

    pub(super) fn give(self, pool: &mut Pool) {
        self.pieces.into_iter().for_each(|piece| pool.give(piece));
    }

    /// Call `visit` with every number, and give back each piece that is done.
    pub(super) fn drain(self, pool: &mut Pool, mut visit: impl FnMut(u32)) {
        for piece in self.pieces {
            piece.iter().for_each(|&number| visit(number));
            pool.give(piece);
        }
    }
}
