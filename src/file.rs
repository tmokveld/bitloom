//! What the files of all kinds of index have in common.
//!
//! All numbers are little-endian. Every section begins at a multiple of 64 bytes, so that a
//! mapped file could be used in place, and zeros fill it up to the next one.
//!
//! | Bytes | Content |
//! |---:|---|
//! | 8 | `MAGIC` |
//! | 4 | `ENVELOPE`, the version of this table |
//! | 4 | [`Kind::NUMBER`] |
//! | 4 | [`Kind::VERSION`], of all that only this kind of index has |
//! | 4 | Where the metadata begins |
//! | 8 | Length of everything |
//! | 8 | Length of the metadata |
//! | 24 | Zeros |
//! | 8 each | [`OWN`] numbers of this kind of index |
//! | 8 | Checksum of the header |
//! | | Metadata, then zeros, and a checksum at the end of the last block of 64 bytes |
//! | | Sections of this kind of index |
//! | 64 | Zeros and a checksum |
//!
//! Nothing that follows from the rest is stored, unless it is a part of what memory holds.

use crate::hash::mix64;
use crate::records::{Entries, Records};
use core::ops::Range;
use core::{array, fmt};
use std::io::{self, Read, Write};

#[cfg(test)]
pub(crate) mod tests;

const MAGIC: [u8; 8] = *b"bitloom\0";
const ENVELOPE: u32 = 1;

/// The numbers of all kinds of index.
pub(crate) const POSTINGS: u32 = 1;
pub(crate) const FM_INDEX: u32 = 2;
pub(crate) const GRAPH_FM_INDEX: u32 = 3;

/// Bytes that are converted together. They fit the second cache of a processor.
pub(crate) const BUFFER: usize = 1 << 18;

/// Header without its checksum.
pub(crate) const HEADER: usize = 120;

/// Numbers in the header for each kind of index.
pub(crate) const OWN: usize = 7;

/// Why an index could not be read.
#[derive(Debug)]
#[non_exhaustive]
pub enum ReadError {
    /// The input failed. If it only ended too early, that is [`Damaged`](Self::Damaged).
    Io(io::Error),
    /// The input is something else.
    NotAnIndex,
    /// The input is another kind of index: 1 for [`postings`](crate::postings), 2 for an
    /// [FM-index](crate::fm), 3 for an [FM-index of a graph](crate::fm::graph).
    OtherKind(u32),
    /// The index has another version of the format. Build it again, or use a newer `bitloom`
    /// if it is newer.
    Version(u32),
    /// As [`Version`](Self::Version), but already the layout that all kinds of index share.
    Envelope(u32),
    /// Bytes are missing or have changed.
    Damaged,
    /// The index does not fit the memory or the `usize` of this machine.
    TooLarge,
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "cannot read the index: {error}"),
            Self::NotAnIndex => f.write_str("the input is not an index of bitloom"),
            Self::OtherKind(POSTINGS) => f.write_str("the input contains postings instead"),
            Self::OtherKind(FM_INDEX) => f.write_str("the input contains an FM-index instead"),
            Self::OtherKind(GRAPH_FM_INDEX) => {
                f.write_str("the input contains an FM-index of a graph instead")
            }
            Self::OtherKind(found) => write!(f, "the input contains an index of kind {found}"),
            Self::Version(found) => {
                write!(
                    f,
                    "version {found} of the format of the index is not supported"
                )
            }
            Self::Envelope(found) => write!(
                f,
                "the index has version {found} of the envelope, not {ENVELOPE}"
            ),
            Self::Damaged => f.write_str("the index is damaged or incomplete"),
            Self::TooLarge => f.write_str("the index is too large for this machine"),
        }
    }
}

impl core::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            _ => None,
        }
    }
}

/// What the header says about one kind of index.
pub(crate) trait Kind: Sized {
    const NUMBER: u32;
    /// Version of the format. Raise it with every change to what an index puts into a file.
    const VERSION: u32;

    fn numbers(&self) -> [u64; OWN];

    /// `None` if the numbers contradict each other. Those that [`numbers`](Self::numbers)
    /// would not give back are noticed later.
    fn from_numbers(numbers: [u64; OWN]) -> Option<Self>;

    /// For each section how many items it has, and the bytes of one.
    fn sections(&self) -> Vec<(u64, u64)>;
}

/// The header without its checksum. `None` if the whole length exceeds 64 bits.
fn header<K: Kind>(kind: &K, metadata: u64) -> Option<[u8; HEADER]> {
    let blocks = |(count, size)| (u128::from(count) * u128::from(size)).next_multiple_of(64);
    let sections: u128 = kind.sections().into_iter().map(blocks).sum();
    let metadata_blocks = (u128::from(metadata) + 8).next_multiple_of(64);
    let len = HEADER as u128 + 8 + metadata_blocks + sections + 64;
    let pair = |low: u32, high: u32| u64::from(high) << 32 | u64::from(low);
    let words = [
        u64::from_le_bytes(MAGIC),
        pair(ENVELOPE, K::NUMBER),
        pair(K::VERSION, HEADER as u32 + 8),
        u64::try_from(len).ok()?,
        metadata,
        0,
        0,
        0,
    ];
    let mut bytes = [0; HEADER];
    let numbers = words.into_iter().chain(kind.numbers());
    for (to, word) in bytes.as_chunks_mut().0.iter_mut().zip(numbers) {
        *to = word.to_le_bytes();
    }
    Some(bytes)
}

/// A checksum of blocks of 64 bytes, in which every word goes to a lane of its own.
///
/// A round is that of XXH64. It can be undone, for the word if the lane is known and for the
/// lane if the word is, and so can every step at the end. So if bytes change within one word
/// only, the checksum always changes.
#[derive(Clone)]
pub(crate) struct Checksum([u64; 8]);

impl Checksum {
    pub(crate) fn new() -> Self {
        Self(array::from_fn(|i| mix64(i as u64 + 1)))
    }

    pub(crate) fn add(&mut self, bytes: &[u8]) {
        let (blocks, rest) = bytes.as_chunks::<64>();
        debug_assert!(rest.is_empty());
        // A copy can stay in registers.
        let mut lanes = self.0;
        for block in blocks {
            for (lane, word) in lanes.iter_mut().zip(block.as_chunks().0) {
                let word = u64::from_le_bytes(*word).wrapping_mul(0xc2b2_ae3d_27d4_eb4f);
                let sum = lane.wrapping_add(word).rotate_left(31);
                *lane = sum.wrapping_mul(0x9e37_79b1_85eb_ca87);
            }
        }
        self.0 = lanes;
    }

    pub(crate) fn get(&self) -> u64 {
        self.0.iter().fold(0, |sum, lane| mix64(sum ^ lane))
    }
}

/// Writes an index.
pub(crate) struct Sink<'a> {
    output: &'a mut dyn Write,
    sum: Checksum,
    buffer: Vec<u8>,
}

impl<'a> Sink<'a> {
    /// Write the header and the metadata.
    pub(crate) fn new<K: Kind>(
        output: &'a mut dyn Write,
        kind: &K,
        metadata: &[u8],
    ) -> io::Result<Self> {
        let header = header(kind, metadata.len() as u64).expect("the index is in memory");
        let mut sink = Self {
            output,
            sum: Checksum::new(),
            buffer: Vec::with_capacity(BUFFER + 64),
        };
        sink.blocks(&header, true, |&byte| [byte])?;
        sink.blocks(metadata, true, |&byte| [byte])?;
        Ok(sink)
    }

    /// Write one of [`Kind::sections`].
    pub(crate) fn section<T, const N: usize>(
        &mut self,
        items: &[T],
        bytes: impl FnMut(&T) -> [u8; N],
    ) -> io::Result<()> {
        self.blocks(items, false, bytes)
    }

    /// Write the two sections of [`records_sections`].
    pub(crate) fn records(&mut self, records: &Records) -> io::Result<()> {
        let entries = &records.entries;
        self.section(entries.low(), |entry| entry.begin.to_le_bytes())?;
        // As many numbers as entries, and both in order.
        let mut ids = entries.ids();
        self.section(entries.low(), |_| ids.next().unwrap_or(0).to_le_bytes())
    }

    /// Write the end.
    pub(crate) fn finish(mut self) -> io::Result<()> {
        self.blocks(&[], true, |&byte: &u8| [byte])?;
        self.output.flush()
    }

    /// Write the bytes of all items and fill the last block up. If `sealed`, it ends with the
    /// checksum of everything so far, in which checksums count as zero.
    fn blocks<T, const N: usize>(
        &mut self,
        mut items: &[T],
        sealed: bool,
        mut bytes: impl FnMut(&T) -> [u8; N],
    ) -> io::Result<()> {
        if items.is_empty() && !sealed {
            return Ok(());
        }
        loop {
            let (now, left) = items.split_at(items.len().min(BUFFER / N));
            items = left;
            let seal = if left.is_empty() && sealed { 8 } else { 0 };
            self.buffer.clear();
            self.buffer.extend(now.iter().flat_map(&mut bytes));
            let len = (now.len() * N + seal).next_multiple_of(64);
            self.buffer.resize(len, 0);
            self.sum.add(&self.buffer);
            if seal > 0 {
                self.buffer[len - 8..].copy_from_slice(&self.sum.get().to_le_bytes());
            }
            self.output.write_all(&self.buffer)?;
            if left.is_empty() {
                return Ok(());
            }
        }
    }
}

/// Reads what a [`Sink`] wrote.
pub(crate) struct Source<'a> {
    input: &'a mut dyn Read,
    sum: Checksum,
    buffer: Vec<u8>,
}

impl<'a> Source<'a> {
    /// Read the header and the metadata.
    pub(crate) fn new<K: Kind>(input: &'a mut dyn Read) -> Result<(Self, K, Vec<u8>), ReadError> {
        let mut source = Self {
            input,
            sum: Checksum::new(),
            buffer: vec![0; BUFFER + 64],
        };
        let (kind, metadata) = source.header()?;
        let metadata = source.blocks(metadata, true, |&[byte]| byte)?;
        Ok((source, kind, metadata))
    }

    /// The kind of index and the length of the metadata.
    fn header<K: Kind>(&mut self) -> Result<(K, u64), ReadError> {
        // As little as each answer needs, since another version can be shorter.
        self.fill(0..8)?;
        if self.buffer[..8] != MAGIC {
            return Err(ReadError::NotAnIndex);
        }
        self.fill(8..20)?;
        let number = |i: usize| u32::from_le_bytes(self.buffer.as_chunks().0[i]);
        let (envelope, kind, version) = (number(2), number(3), number(4));
        if envelope != ENVELOPE {
            return Err(ReadError::Envelope(envelope));
        }
        if kind != K::NUMBER {
            return Err(ReadError::OtherKind(kind));
        }
        if version != K::VERSION {
            return Err(ReadError::Version(version));
        }
        self.fill(20..HEADER + 8)?;
        self.check(HEADER + 8, true)?;
        let word = |i: usize| u64::from_le_bytes(self.buffer.as_chunks().0[i]);
        let metadata = word(4);
        let kind = K::from_numbers(array::from_fn(|i| word(8 + i))).ok_or(ReadError::Damaged)?;
        // All bytes must be as they would be written.
        match header(&kind, metadata) {
            Some(bytes) if bytes == self.buffer[..HEADER] => Ok((kind, metadata)),
            _ => Err(ReadError::Damaged),
        }
    }

    /// Read one of [`Kind::sections`].
    pub(crate) fn section<T, const N: usize>(
        &mut self,
        count: u64,
        item: impl FnMut(&[u8; N]) -> T,
    ) -> Result<Vec<T>, ReadError> {
        self.blocks(count, false, item)
    }

    /// Read the two sections of [`records_sections`].
    pub(crate) fn records(&mut self, count: u64) -> Result<Unchecked, ReadError> {
        let begins = self.section(count, |&bytes| u32::from_le_bytes(bytes).into())?;
        let mut entries = Entries::from_begins(begins);
        let (mut index, mut fits) = (0, true);
        self.section(count, |&bytes| {
            let id = u64::from_le_bytes(bytes);
            fits &= usize::try_from(id).is_ok();
            entries.set_id(index, id);
            index += 1;
        })?;
        Ok(Unchecked { entries, fits })
    }

    /// Read the end. After this, only a file made up on purpose can be wrong.
    pub(crate) fn finish(mut self) -> Result<(), ReadError> {
        self.blocks(0, true, |&[byte]| byte).map(drop)
    }

    /// Read into a part of the buffer.
    fn fill(&mut self, part: Range<usize>) -> Result<(), ReadError> {
        let result = self.input.read_exact(&mut self.buffer[part]);
        result.map_err(|error| match error.kind() {
            io::ErrorKind::UnexpectedEof => ReadError::Damaged,
            _ => ReadError::Io(error),
        })
    }

    /// Add the first `len` bytes of the buffer to the checksum. If `sealed`, compare it with the
    /// last 8 of them, and set these to zero.
    fn check(&mut self, len: usize, sealed: bool) -> Result<(), ReadError> {
        let mut stored = [0; 8];
        if sealed {
            stored.swap_with_slice(&mut self.buffer[len - 8..len]);
        }
        self.sum.add(&self.buffer[..len]);
        if sealed && self.sum.get() != u64::from_le_bytes(stored) {
            return Err(ReadError::Damaged);
        }
        Ok(())
    }

    /// The items that [`Sink::blocks`] wrote.
    ///
    /// The number of items is only a claim. Memory for it is reserved, which can fail, but not
    /// used before the bytes are there.
    fn blocks<T, const N: usize>(
        &mut self,
        count: u64,
        sealed: bool,
        mut item: impl FnMut(&[u8; N]) -> T,
    ) -> Result<Vec<T>, ReadError> {
        let mut left = usize::try_from(count).map_err(|_| ReadError::TooLarge)?;
        let mut items = Vec::new();
        items
            .try_reserve_exact(left)
            .map_err(|_| ReadError::TooLarge)?;
        if left == 0 && !sealed {
            return Ok(items);
        }
        loop {
            let now = left.min(BUFFER / N);
            left -= now;
            let seal = if left == 0 && sealed { 8 } else { 0 };
            let len = (now * N + seal).next_multiple_of(64);
            self.fill(0..len)?;
            self.check(len, seal > 0)?;
            let (bytes, zeros) = self.buffer[..len].split_at(now * N);
            if zeros.iter().any(|&byte| byte != 0) {
                return Err(ReadError::Damaged);
            }
            items.extend(bytes.as_chunks().0.iter().map(&mut item));
            if left == 0 {
                return Ok(items);
            }
        }
    }
}

/// The sections of [`Sink::records`]: the first place of each record, then their numbers.
pub(crate) const fn records_sections(records: u64) -> [(u64, u64); 2] {
    [(records, 4), (records, 8)]
}

/// Records from a file before anything is known about them.
pub(crate) struct Unchecked {
    entries: Entries,
    /// Whether all numbers fit `usize`.
    fits: bool,
}

impl Unchecked {
    /// Records that end at the place `end`.
    pub(crate) fn finish(self, end: u64) -> Result<Records, ReadError> {
        if !self.fits {
            return Err(ReadError::TooLarge);
        }
        Records::new(self.entries, end).ok_or(ReadError::Damaged)
    }
}
