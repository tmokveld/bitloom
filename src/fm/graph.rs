//! Find where patterns of any length begin in a sequence graph.

use crate::records::Records;
use crate::segments::{self, Segments};
use core::fmt;
use keys::{Edges, Rows};
use text::Text;

mod first;
mod keys;
#[cfg(test)]
mod tests;
mod text;

/// Why a graph cannot be indexed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The graph is not as [`Segments`] describes it.
    Graph(segments::Error),
    /// The order is 0 or more than 2^30.
    Order,
    /// The limit is less than the number of bases, each of which has at least one key.
    Limit {
        /// How many bases the graph has.
        bases: usize,
    },
    /// The graph has more than 2^32 - 2 bases and breaks.
    TooLarge,
}

impl From<segments::Error> for Error {
    fn from(error: segments::Error) -> Self {
        Self::Graph(error)
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Graph(error) => error.fmt(f),
            Self::Order => f.write_str("the order has to be from 1 to 2^30"),
            Self::Limit { bases } => write!(f, "the limit is less than the {bases} bases"),
            Self::TooLarge => f.write_str("the graph exceeds 32 bits"),
        }
    }
}

impl core::error::Error for Error {}

/// What an index is made from.
struct Built {
    rows: Rows,
    edges: Edges,
    records: Records,
    /// How long patterns can be.
    order: u32,
    /// How often keys had to be made shorter because of the keys behind them.
    #[cfg_attr(not(test), expect(dead_code))]
    passes: usize,
}

impl Built {
    /// With first keys of at most `first` bases.
    fn new(graph: &Segments<'_>, order: usize, limit: usize, first: u32) -> Result<Self, Error> {
        if !(1..=1 << 30).contains(&order) {
            return Err(Error::Order);
        }
        let order = order.next_power_of_two() as u32;
        let (text, records) = Text::new(graph)?;
        // No row may have the number that stands for none.
        let limit = limit.min(u32::MAX as usize - 2) as u32;
        let mut k = order.min(first);
        let Some((mut keys, mut paths)) = first::keys(&text, k, limit) else {
            let bases = text.bases();
            return Err(Error::Limit { bases });
        };
        while k < order && keys::double(&mut keys, &mut paths, &text, limit) {
            k *= 2;
        }
        let mut rows = Rows::new(keys, paths);
        rows.merge();
        let (edges, passes) = rows.close(&text);
        Ok(Self {
            rows,
            edges,
            records,
            order,
            passes,
        })
    }
}
