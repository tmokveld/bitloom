//! An index of a graph in a file.
//!
//! Numbers in the header, besides those of [all kinds of index](crate::file):
//!
//! | Bytes | Content |
//! |---:|---|
//! | 4 | Number of rows |
//! | 1 | The order is 2 to the power of this |
//! | 1 | 1 if the graph has both strands, where each link is also one between the others |
//! | 1 | Bits of the number of a row: 32 |
//! | 1 | Bits of a place: 32 |
//! | 4 | Number of places: bases and breaks of all strands |
//! | 4 | Number of cut rows |
//! | 4 | Number of dense lines |
//! | 4 | Length of the lists of later edges |
//! | 4 | Number of rows with starts |
//! | 4 | Length of the lists of starts |
//! | 4 | Number of strands |
//! | 4 | The limit |
//! | 8 | Zeros, for what may come later |
//! | 8 | Digest of the graph |
//!
//! Links join the last base of one strand to the first one of another, without an overlap.
//!
//! Sections:
//!
//! | Bytes | Content |
//! |---:|---|
//! | 4 each | The first place of each strand |
//! | 8 each | The number of each strand |
//! | 64 each | Lines, one for every [`lines::ROWS`] rows and one more |
//! | 128 each | First and last edges of dense lines |
//! | 4 each | For each base the rows with a later edge, then 2^32 - 1 |
//! | 4 each | The cut rows |
//! | 4 each | The length of the key of each |
//! | 64 each | Marks, one for every [`places::ROWS`] rows |
//! | 4 each | What is stored for each marked row |
//! | 4 each | Lists of starts |

use super::lines::{self, Bits, Line, Lines, Parts};
use super::starts::Stored;
use super::{GraphFmIndex, ReadError};
use crate::file::{GRAPH_FM_INDEX, Kind, OWN, Sink, Source, records_sections};
use crate::fm::places::{self, Marks, Places};
use std::io::{self, Read, Write};

/// Version of the format. Raise it with every change to what this file, `lines.rs`,
/// `starts.rs`, `places.rs` or the digest of a graph put into a file, and to the order of the
/// rows. The test `fixed_bytes` notices such a change.
const VERSION: u32 = 1;

/// Behind the rows with a later edge for each base.
const STOP: u32 = u32::MAX;

/// The bits of all numbers of rows and places.
const WIDTH: u64 = 32;

impl GraphFmIndex {
    /// Write the index to `output`, together with `metadata`.
    ///
    /// An index knows only the numbers of segments. Put into `metadata` what a later program
    /// needs besides, such as their names. [`read_from`](Self::read_from) gives these bytes
    /// back as they are.
    ///
    /// The same graph gives the same bytes, on every machine and for every order of its links.
    /// Other bytes can follow them, such as another index: pass `&mut output` each time.
    /// `output` needs no buffer, and it is flushed at the end.
    ///
    /// After an error, `output` can hold a part of the index. To replace a file safely, write
    /// to a new one beside it, call [`sync_all`](std::fs::File::sync_all) and rename it.
    ///
    /// # Errors
    /// Returns the first error of `output`.
    pub fn write_to(&self, mut output: impl Write, metadata: &[u8]) -> io::Result<()> {
        self.write(&mut output, metadata)
    }

    fn write(&self, output: &mut dyn Write, metadata: &[u8]) -> io::Result<()> {
        let (lines, stored) = (&self.lines, &self.stored);
        let later = lines
            .later
            .iter()
            .flat_map(|rows| rows.iter().copied().chain([STOP]));
        let later: Vec<_> = later.collect();
        let header = Header {
            rows: lines.rows() as u64,
            order: self.order.ilog2().into(),
            both: self.both.into(),
            end: stored.end.into(),
            cuts: lines.cuts.len() as u64,
            dense: lines.dense.len() as u64 / 2,
            later: later.len() as u64,
            stored: stored.places.places.len() as u64,
            lists: stored.lists.len() as u64,
            strands: self.records.entries.len() as u64,
            limit: self.limit.into(),
            digest: self.digest,
        };
        let number = |number: &u32| number.to_le_bytes();
        let mut sink = Sink::new(output, &header, metadata)?;
        sink.records(&self.records)?;
        sink.section(&lines.lines, |line| line.to_bytes())?;
        sink.section(&lines.dense, |bits| bits.to_bytes())?;
        sink.section(&later, number)?;
        sink.section(&lines.cuts, number)?;
        sink.section(&lines.lens, number)?;
        sink.section(&stored.places.marks, |marks| marks.to_bytes())?;
        sink.section(&stored.places.places, number)?;
        sink.section(&stored.lists, number)?;
        sink.finish()
    }

    /// Read an index and its metadata, as [`write_to`](Self::write_to) wrote them.
    ///
    /// This takes exactly the bytes of the index from `input`, which needs no buffer. It needs
    /// little more memory than the index. If several follow each other, pass `&mut input` each
    /// time. You have to know how many there are, since an input without any bytes left is
    /// [`Damaged`](ReadError::Damaged) too.
    ///
    /// Changed and missing bytes are noticed. A file made up on purpose can still pass. Its
    /// places can be wrong, but looking for them does not panic, and it ends.
    ///
    /// # Errors
    /// Returns a [`ReadError`] if `input` fails or does not hold an index of a graph that this
    /// version can read.
    pub fn read_from(mut input: impl Read) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input)
    }

    fn read(input: &mut dyn Read) -> Result<(Self, Vec<u8>), ReadError> {
        let number = |&bytes: &[u8; 4]| u32::from_le_bytes(bytes);
        let (mut source, header, metadata) = Source::new::<Header>(input)?;
        let records = source.records(header.strands)?;
        let lines = source.section(header.lines(), Line::from_bytes)?;
        let dense = source.section(2 * header.dense, Bits::from_bytes)?;
        let later = source.section(header.later, number)?;
        let cuts = source.section(header.cuts, number)?;
        let lens = source.section(header.cuts, number)?;
        let marks = source.section(header.marks(), Marks::from_bytes)?;
        let places = source.section(header.stored, number)?;
        let lists = source.section(header.lists, number)?;
        source.finish()?;
        let rows = header.rows as usize;
        let order = 1 << header.order;
        let later = split(&later).ok_or(ReadError::Damaged)?;
        let stored = Stored {
            places: Places { marks, places },
            lists,
            end: header.end as u32,
        };
        if !stored.is_sound(rows) || lens.iter().any(|len| !(1..=order).contains(len)) {
            return Err(ReadError::Damaged);
        }
        // A walk leaves only rows that have one source. None gets to row 0, which has no starts.
        let mut walks = true;
        let parts = Parts {
            lines,
            dense,
            later,
            cuts,
            lens,
        };
        let lines = Lines::from_file(parts, rows, |row, edges| {
            walks &= match row {
                0 => !stored.places.has(0),
                _ => stored.places.has(row) || edges.is_power_of_two(),
            };
        });
        let index = Self {
            lines: lines.filter(|_| walks).ok_or(ReadError::Damaged)?,
            stored,
            records: records.finish(header.end)?,
            order,
            limit: header.limit as u32,
            both: header.both == 1,
            digest: header.digest,
        };
        Ok((index, metadata))
    }
}

/// The rows for each base. `None` unless there are four lists that all end as they should.
fn split(later: &[u32]) -> Option<[Vec<u32>; 4]> {
    let (&STOP, lists) = later.split_last()? else {
        return None;
    };
    let lists: Vec<_> = lists
        .split(|&row| row == STOP)
        .map(<[u32]>::to_vec)
        .collect();
    lists.try_into().ok()
}

/// What the header says about the index of a graph.
pub(super) struct Header {
    rows: u64,
    /// As a power of two.
    order: u64,
    both: u64,
    end: u64,
    cuts: u64,
    dense: u64,
    later: u64,
    stored: u64,
    lists: u64,
    strands: u64,
    limit: u64,
    digest: u64,
}

impl Header {
    fn lines(&self) -> u64 {
        self.rows / lines::ROWS as u64 + 1
    }

    fn marks(&self) -> u64 {
        self.rows.div_ceil(places::ROWS as u64)
    }
}

impl Kind for Header {
    const NUMBER: u32 = GRAPH_FM_INDEX;
    const VERSION: u32 = VERSION;

    fn numbers(&self) -> [u64; OWN] {
        let form = self.order | self.both << 8 | WIDTH << 16 | WIDTH << 24;
        [
            self.rows | form << 32,
            self.end | self.cuts << 32,
            self.dense | self.later << 32,
            self.stored | self.lists << 32,
            self.strands | self.limit << 32,
            0,
            self.digest,
        ]
    }

    fn from_numbers(numbers: [u64; OWN]) -> Option<Self> {
        let [
            (rows, form),
            (end, cuts),
            (dense, later),
            (stored, lists),
            (strands, limit),
        ] = [0, 1, 2, 3, 4].map(|i| (numbers[i] & u64::from(u32::MAX), numbers[i] >> 32));
        // Other bits of `form` are noticed later.
        let (order, both) = (form & 255, form >> 8 & 255);
        let sound = rows > 0 && order <= 30 && both <= 1 && (end == 0) == (strands == 0);
        sound.then_some(Self {
            rows,
            order,
            both,
            end,
            cuts,
            dense,
            later,
            stored,
            lists,
            strands,
            limit,
            digest: numbers[6],
        })
    }

    fn sections(&self) -> Vec<(u64, u64)> {
        let own = [
            (self.lines(), 64),
            (2 * self.dense, 64),
            (self.later, 4),
            (self.cuts, 4),
            (self.cuts, 4),
            (self.marks(), 64),
            (self.stored, 4),
            (self.lists, 4),
        ];
        [&records_sections(self.strands)[..], &own].concat()
    }
}
