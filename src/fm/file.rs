//! An FM-index in a file.
//!
//! Numbers in the header, besides those of [all kinds of index](crate::file):
//!
//! | Bytes | Content |
//! |---:|---|
//! | 8 | Number of rows |
//! | 8 | Number of runs |
//! | 8 | Number of places that are stored |
//! | 8 | Where the last record ends |
//! | 8 | Number of records |
//! | 16 | Zeros |
//!
//! Sections:
//!
//! | Bytes | Content |
//! |---:|---|
//! | 4 each | The first place of each record |
//! | 8 each | The number of each record |
//! | 4 each | The row of each run |
//! | 4 each | The place of each run |
//! | 64 each | Lines, one for every [`fronts::ROWS`] rows and one more |
//! | 64 each | Marks, one for every [`places::ROWS`] rows |
//! | 4 each | Places |
//!
//! Without a base there is one row, but no run. Everything else follows from that.

use super::fronts::{self, Fronts, Line};
use super::places::{self, Marks, Places};
use super::{FmIndex, ReadError};
use crate::file::{FM_INDEX, Kind, OWN, Sink, Source, records_sections};
use std::io::{self, Read, Write};

/// Version of the format. Raise it with every change to what this file, `fronts.rs`,
/// `places.rs` or `mix64` put into a file, and to the order of the rows. The test
/// `fixed_bytes` notices such a change.
const VERSION: u32 = 1;

impl FmIndex {
    /// Write the index to `output`, together with `metadata`.
    ///
    /// An index knows only the numbers of records. Put into `metadata` what a later program
    /// needs besides, such as their names and lengths.
    /// [`read_from`](Self::read_from) gives these bytes back as they are.
    ///
    /// The same records give the same bytes, on every machine. Other bytes can follow them,
    /// such as another index: pass `&mut output` each time. `output` needs no buffer, and it
    /// is flushed at the end.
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
        let header = Header {
            rows: self.fronts.rows() as u64,
            runs: self.begins.len() as u64,
            places: self.places.places.len() as u64,
            end: self.records.end,
            records: self.records.entries.len() as u64,
        };
        let mut sink = Sink::new(output, &header, metadata)?;
        sink.records(&self.records)?;
        let runs = &self.fronts.runs[..self.begins.len()];
        sink.section(runs, |row| row.to_le_bytes())?;
        sink.section(&self.begins, |place| place.to_le_bytes())?;
        sink.section(&self.fronts.lines, |line| line.to_bytes())?;
        sink.section(&self.places.marks, |marks| marks.to_bytes())?;
        sink.section(&self.places.places, |place| place.to_le_bytes())?;
        sink.finish()
    }

    /// Read an index and its metadata, as [`write_to`](Self::write_to) wrote them.
    ///
    /// Patterns have the same matches in the same order as before.
    ///
    /// This takes exactly the bytes of the index from `input`, which needs no buffer. It needs
    /// little more memory than the index. If several follow each other, pass `&mut input` each
    /// time. You have to know how many there are, since an input without any bytes left is
    /// [`Damaged`](ReadError::Damaged) too.
    ///
    /// Changed and missing bytes are noticed. A file made up on purpose can still pass. Its
    /// matches can be wrong, but looking for them does not panic, and it ends.
    ///
    /// # Errors
    /// Returns a [`ReadError`] if `input` fails or does not hold an FM-index that this version
    /// can read.
    pub fn read_from(mut input: impl Read) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input)
    }

    fn read(input: &mut dyn Read) -> Result<(Self, Vec<u8>), ReadError> {
        let number = |&bytes: &[u8; 4]| u32::from_le_bytes(bytes);
        let (mut source, header, metadata) = Source::new::<Header>(input)?;
        let records = source.records(header.records)?;
        let runs = source.section(header.runs, number)?;
        let begins = source.section(header.runs, number)?;
        let lines = source.section(header.lines(), Line::from_bytes)?;
        let marks = source.section(header.marks(), Marks::from_bytes)?;
        let places = source.section(header.places, number)?;
        source.finish()?;
        let index = Self {
            fronts: Fronts::from_file(lines, runs, header.rows as usize),
            places: Places { marks, places },
            begins,
            records: records.finish(header.end)?,
        };
        if index.is_sound() {
            Ok((index, metadata))
        } else {
            Err(ReadError::Damaged)
        }
    }

    /// Whether every search and every walk stays within the index. Whether the rows are those
    /// of any text is not checked, nor whether they have the right places. That can only make
    /// matches wrong, since a walk has a limit.
    fn is_sound(&self) -> bool {
        let end = self.records.end;
        self.fronts.is_sound()
            && self.places.is_sound(self.fronts.rows(), end)
            && self
                .begins
                .iter()
                .fold(true, |sound, &place| sound & (u64::from(place) < end))
    }
}

/// What the header says about an FM-index.
pub(super) struct Header {
    rows: u64,
    runs: u64,
    places: u64,
    end: u64,
    records: u64,
}

impl Header {
    fn lines(&self) -> u64 {
        self.rows / fronts::ROWS as u64 + 1
    }

    fn marks(&self) -> u64 {
        self.rows.div_ceil(places::ROWS as u64)
    }
}

impl Kind for Header {
    const NUMBER: u32 = FM_INDEX;
    const VERSION: u32 = VERSION;

    fn numbers(&self) -> [u64; OWN] {
        [
            self.rows,
            self.runs,
            self.places,
            self.end,
            self.records,
            0,
            0,
        ]
    }

    fn from_numbers(numbers: [u64; OWN]) -> Option<Self> {
        let [rows, runs, places, end, records, ..] = numbers;
        // With a base there are a run, a record and an end, but a place need not be stored.
        let sound = match rows {
            1 => [runs, places, end, records] == [0; 4],
            rows => rows >> 32 == 0 && rows > 0 && ![runs, end, records].contains(&0),
        };
        sound.then_some(Self {
            rows,
            runs,
            places,
            end,
            records,
        })
    }

    fn sections(&self) -> Vec<(u64, u64)> {
        let own = [
            (self.runs, 4),
            (self.runs, 4),
            (self.lines(), 64),
            (self.marks(), 64),
            (self.places, 4),
        ];
        [&records_sections(self.records)[..], &own].concat()
    }
}
