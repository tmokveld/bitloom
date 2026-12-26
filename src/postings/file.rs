//! Postings in a file.
//!
//! All numbers are little-endian. Every section begins at a multiple of 64 bytes, so that a
//! mapped file could be used in place, and zeros fill it up to the next one.
//!
//! | Bytes | Content |
//! |---:|---|
//! | 8 | `MAGIC` |
//! | 4 | `ENVELOPE`, the version of these first 64 bytes, which all kinds of index share |
//! | 4 | `KIND` of index |
//! | 4 | `VERSION` of what follows them |
//! | 4 | Where the metadata begins |
//! | 8 | Length of everything |
//! | 8 | Length of the metadata |
//! | 24 | Zeros |
//! | 4, 4 | k, and the slots of a line, which tell `Narrow` from `Wide` |
//! | 8, 8, 8 | Number of seeds, homes and places |
//! | 8, 8, 8 | Number of records, words in lists and lines |
//! | 8 | Checksum of the header, for every kind right before the metadata |
//! | | Metadata, then zeros, and a checksum at the end of the last block of 64 bytes |
//! | 4 each | The first place of each record |
//! | 8 each | The number of each record |
//! | 8 each | Lists, in the order of the slots that point to them |
//! | 64 each | Lines |
//! | 64 | Zeros and a checksum |
//!
//! Nothing that follows from the rest is stored. So a file has no second claim that could
//! contradict the first.

use super::lines::{Line, Narrow, Plan, Wide};
use super::{Lines, Postings};
use crate::hash::mix64;
use crate::kmer::DnaKmer;
use crate::records::Records;
use core::ops::Range;
use core::{array, fmt};
use std::io::{self, Read, Write};

const MAGIC: [u8; 8] = *b"bitloom\0";
const ENVELOPE: u32 = 1;
const KIND: u32 = 1;

/// Version of the format. Raise it with every change to what this file, `lines.rs`,
/// `scramble`, the order of [`Strand`](crate::kmer::Strand) or `mix64` put into a file. The
/// test `fixed_bytes` notices such a change.
pub(super) const VERSION: u32 = 1;

/// Bytes that are converted together. They fit the second cache of a processor.
pub(super) const BUFFER: usize = 1 << 18;

/// Header without its checksum.
pub(super) const HEADER: usize = 120;

/// Why postings could not be read.
#[derive(Debug)]
#[non_exhaustive]
pub enum ReadError {
    /// The input failed. If it only ended too early, that is [`Damaged`](Self::Damaged).
    Io(io::Error),
    /// The input is something else, or another kind of index.
    NotPostings,
    /// The postings have another version of the format. Build them again, or use a newer
    /// `bitloom` if they are newer.
    Version(u32),
    /// As [`Version`](Self::Version), but already the layout that all kinds of index share.
    Envelope(u32),
    /// Bytes are missing or have changed.
    Damaged,
    /// The postings do not fit the memory or the `usize` of this machine.
    TooLarge,
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "cannot read the postings: {error}"),
            Self::NotPostings => f.write_str("the input does not contain postings of bitloom"),
            Self::Version(found) => write!(
                f,
                "the postings have version {found} of the format, not {VERSION}"
            ),
            Self::Envelope(found) => write!(
                f,
                "the index has version {found} of the envelope, not {ENVELOPE}"
            ),
            Self::Damaged => f.write_str("the postings are damaged or incomplete"),
            Self::TooLarge => f.write_str("the postings are too large for this machine"),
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

impl Postings {
    /// Write the postings to `output`, together with `metadata`.
    ///
    /// Postings know only `k`. Put into `metadata` what a later program needs to use them:
    /// the scanner with its lengths or mask, the strands, the [`format`](mod@crate::format)
    /// and the names of the records. [`read_from`](Self::read_from) gives these bytes back
    /// as they are.
    ///
    /// The bytes are the same on every machine. Other bytes can follow them, such as the
    /// postings for another mask: pass `&mut output` each time. `output` needs no buffer, and
    /// it is flushed at the end.
    ///
    /// After an error, `output` can hold a part of the postings. To replace a file safely,
    /// write to a new one beside it, call [`sync_all`](std::fs::File::sync_all) and rename it.
    ///
    /// # Errors
    /// Returns the first error of `output`.
    pub fn write_to(&self, mut output: impl Write, metadata: &[u8]) -> io::Result<()> {
        self.write(&mut output, metadata)
    }

    fn write(&self, output: &mut dyn Write, metadata: &[u8]) -> io::Result<()> {
        let (slots, lines) = match &self.lines {
            Lines::Narrow(lines) => (Narrow::SLOTS, lines.len()),
            Lines::Wide(lines) => (Wide::SLOTS, lines.len()),
        };
        let header = Header {
            metadata: metadata.len() as u64,
            k: self.k() as u32,
            slots: slots as u32,
            seeds: self.len as u64,
            homes: self.plan.homes,
            places: self.records.end,
            records: self.records.ids.len() as u64,
            words: self.lists.len() as u64,
            lines: lines as u64,
        };
        let header = header.to_bytes().expect("the index is in memory");
        let mut sink = Sink {
            output,
            sum: Checksum::new(),
            buffer: Vec::with_capacity(BUFFER + 64),
        };
        sink.section(&header, true, |&byte| [byte])?;
        sink.section(metadata, true, |&byte| [byte])?;
        sink.section(&self.records.begins, false, |begin| begin.to_le_bytes())?;
        sink.section(&self.records.ids, false, |&id| (id as u64).to_le_bytes())?;
        sink.section(&self.lists, false, |word| word.to_le_bytes())?;
        match &self.lines {
            Lines::Narrow(lines) => sink.section(lines, false, |line| line.to_bytes())?,
            Lines::Wide(lines) => sink.section(lines, false, |line| line.to_bytes())?,
        }
        sink.section(&[], true, |&byte: &u8| [byte])?;
        sink.output.flush()
    }

    /// Read postings and their metadata, as [`write_to`](Self::write_to) wrote them.
    ///
    /// Lookups give the same hits in the same order as before. The keys must still come from
    /// the same method, so compare the metadata with your scanner first.
    ///
    /// This takes exactly the bytes of the postings from `input`, which needs no buffer. It
    /// needs little more memory than the postings. If several follow each other, pass
    /// `&mut input` each time. You have to know how many there are, since an input without any
    /// bytes left is [`Damaged`](ReadError::Damaged) too.
    ///
    /// Changed and missing bytes are noticed. A file made up on purpose can still pass. Its
    /// hits can be wrong and its lookups slow, but they do not panic, and they end.
    ///
    /// # Errors
    /// Returns a [`ReadError`] if `input` fails or does not hold postings that this version
    /// can read.
    pub fn read_from(mut input: impl Read) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input)
    }

    fn read(input: &mut dyn Read) -> Result<(Self, Vec<u8>), ReadError> {
        let mut source = Source {
            input,
            sum: Checksum::new(),
            buffer: vec![0; BUFFER + 64],
        };
        let header = source.header()?;
        let metadata = source.section(header.metadata, true, |&[byte]| byte)?;
        let begins = source.section(header.records, false, |&bytes| u32::from_le_bytes(bytes))?;
        let mut fits = true;
        let ids = source.section(header.records, false, |&bytes| {
            let id = usize::try_from(u64::from_le_bytes(bytes));
            fits &= id.is_ok();
            id.unwrap_or(0)
        })?;
        let lists = source.section(header.words, false, |&bytes| u64::from_le_bytes(bytes))?;
        let lines = if header.slots as usize == Narrow::SLOTS {
            Lines::Narrow(source.section(header.lines, false, Narrow::from_bytes)?)
        } else {
            Lines::Wide(source.section(header.lines, false, Wide::from_bytes)?)
        };
        source.section(0, true, |&[byte]| byte)?;
        // From here on, only a file made up on purpose can be wrong.
        if !fits {
            return Err(ReadError::TooLarge);
        }
        let len = usize::try_from(header.seeds).map_err(|_| ReadError::TooLarge)?;
        let postings = Self {
            plan: Plan::new(2 * header.k, header.homes),
            lines,
            lists,
            records: Records::new(begins, ids, header.places).ok_or(ReadError::Damaged)?,
            len,
        };
        if postings.is_sound() {
            Ok((postings, metadata))
        } else {
            Err(ReadError::Damaged)
        }
    }

    /// Whether every lookup ends without a panic, and the numbers of seeds agree. Whether
    /// each code is in its line is not checked. That can only make hits wrong.
    fn is_sound(&self) -> bool {
        let Some(listed) = seeds_in_lists(&self.lists, self.records.end) else {
            return false;
        };
        let single = match &self.lines {
            Lines::Narrow(lines) => single_seeds(lines, &self.lists, self.records.end),
            Lines::Wide(lines) => single_seeds(lines, &self.lists, self.records.end),
        };
        single.is_some_and(|single| single + listed == self.len as u64)
    }
}

/// Number of seeds in all lists. `None` if the lists do not follow each other to the end, or if
/// a place is not in a record.
fn seeds_in_lists(mut lists: &[u64], places: u64) -> Option<u64> {
    let mut sum = 0;
    while let Some((&count, rest)) = lists.split_first() {
        let count = usize::try_from(count).ok()?;
        let (seeds, others) = rest.split_at_checked(count)?;
        let sound = |ok, &seed: &u64| ok & (seed >> 2 < places) & (seed & 3 != 3);
        if count < 2 || !seeds.iter().fold(true, sound) {
            return None;
        }
        sum += count as u64;
        lists = others;
    }
    Some(sum)
}

/// Number of seeds in the lines. `None` if a place is not in a record, if the slots do not
/// point to one of `lists` after the other, or if a search could leave the last line.
fn single_seeds<L: Line>(lines: &[L], lists: &[u64], places: u64) -> Option<u64> {
    let (mut sum, mut next, mut sound) = (0, 0, true);
    for line in lines {
        // Which slots are in use and which have lists is hard to predict, so this takes a branch
        // only for lines with a list.
        let mut listed = 0u32;
        for i in 0..L::SLOTS {
            let (used, value) = line.slot(i);
            let single = used & !value.is_list();
            sum += u64::from(single);
            sound &= !single | (value.place() < places);
            listed |= u32::from(used & value.is_list()) << i;
        }
        sound &= line.is_clean();
        while listed != 0 {
            let (_, value) = line.slot(listed.trailing_zeros() as usize);
            if value.start() != next {
                return None;
            }
            next += 1 + *lists.get(next)? as usize;
            listed &= listed - 1;
        }
    }
    sound &= next == lists.len() && !lines.last()?.spilled();
    sound.then_some(sum)
}

/// What the first bytes say about the rest.
#[derive(Clone, Copy)]
struct Header {
    metadata: u64,
    k: u32,
    slots: u32,
    seeds: u64,
    homes: u64,
    places: u64,
    records: u64,
    words: u64,
    lines: u64,
}

impl Header {
    /// `None` if the whole length exceeds 64 bits.
    fn to_bytes(self) -> Option<[u8; HEADER]> {
        let blocks = |count: u64, size: u128| (u128::from(count) * size).next_multiple_of(64);
        let len = (HEADER as u128 + 8)
            + (u128::from(self.metadata) + 8).next_multiple_of(64)
            + blocks(self.records, 4)
            + blocks(self.records, 8)
            + blocks(self.words, 8)
            + blocks(self.lines, 64)
            + 64;
        let pair = |low: u32, high: u32| u64::from(high) << 32 | u64::from(low);
        let words = [
            u64::from_le_bytes(MAGIC),
            pair(ENVELOPE, KIND),
            pair(VERSION, HEADER as u32 + 8),
            u64::try_from(len).ok()?,
            self.metadata,
            0,
            0,
            0,
            pair(self.k, self.slots),
            self.seeds,
            self.homes,
            self.places,
            self.records,
            self.words,
            self.lines,
        ];
        let mut bytes = [0; HEADER];
        for (to, word) in bytes.as_chunks_mut().0.iter_mut().zip(words) {
            *to = word.to_le_bytes();
        }
        Some(bytes)
    }

    /// The header with these bytes, if all of them are as [`to_bytes`](Self::to_bytes) would
    /// write them and the table can be searched.
    fn from_bytes(bytes: &[u8; HEADER]) -> Option<Self> {
        let word = |i: usize| u64::from_le_bytes(bytes.as_chunks().0[i]);
        let header = Self {
            metadata: word(4),
            k: word(8) as u32,
            slots: (word(8) >> 32) as u32,
            seeds: word(9),
            homes: word(10),
            places: word(11),
            records: word(12),
            words: word(13),
            lines: word(14),
        };
        let sound = header.to_bytes()? == *bytes
            && (1..=DnaKmer::MAX_K).contains(&(header.k as usize))
            && (1..=header.lines).contains(&header.homes)
            && match header.slots as usize {
                // The parts of codes at their homes have to fit at least.
                Narrow::SLOTS => Plan::new(2 * header.k, header.homes).fits_narrow(0),
                slots => slots == Wide::SLOTS,
            };
        sound.then_some(header)
    }
}

/// A checksum of blocks of 64 bytes, in which every word goes to a lane of its own.
///
/// A round is that of XXH64. It can be undone, for the word if the lane is known and for the
/// lane if the word is, and so can every step at the end. So if bytes change within one word
/// only, the checksum always changes.
#[derive(Clone)]
pub(super) struct Checksum([u64; 8]);

impl Checksum {
    pub(super) fn new() -> Self {
        Self(array::from_fn(|i| mix64(i as u64 + 1)))
    }

    pub(super) fn add(&mut self, bytes: &[u8]) {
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

    pub(super) fn get(&self) -> u64 {
        self.0.iter().fold(0, |sum, lane| mix64(sum ^ lane))
    }
}

struct Sink<'a> {
    output: &'a mut dyn Write,
    sum: Checksum,
    buffer: Vec<u8>,
}

impl Sink<'_> {
    /// Write the bytes of all items and fill the last block up. If `sealed`, it ends with the
    /// checksum of everything so far, in which checksums count as zero.
    fn section<T, const N: usize>(
        &mut self,
        mut items: &[T],
        sealed: bool,
        bytes: impl Fn(&T) -> [u8; N],
    ) -> io::Result<()> {
        if items.is_empty() && !sealed {
            return Ok(());
        }
        loop {
            let (now, left) = items.split_at(items.len().min(BUFFER / N));
            items = left;
            let seal = if left.is_empty() && sealed { 8 } else { 0 };
            self.buffer.clear();
            self.buffer.extend(now.iter().flat_map(&bytes));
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

struct Source<'a> {
    input: &'a mut dyn Read,
    sum: Checksum,
    buffer: Vec<u8>,
}

impl Source<'_> {
    /// Read into a part of the buffer.
    fn fill(&mut self, part: Range<usize>) -> Result<(), ReadError> {
        let result = self.input.read_exact(&mut self.buffer[part]);
        result.map_err(|error| match error.kind() {
            io::ErrorKind::UnexpectedEof => ReadError::Damaged,
            _ => ReadError::Io(error),
        })
    }

    fn header(&mut self) -> Result<Header, ReadError> {
        // As little as each answer needs, since another version can be shorter.
        self.fill(0..8)?;
        if self.buffer[..8] != MAGIC {
            return Err(ReadError::NotPostings);
        }
        self.fill(8..20)?;
        let number = |i: usize| u32::from_le_bytes(self.buffer.as_chunks().0[i]);
        let (envelope, kind, version) = (number(2), number(3), number(4));
        if envelope != ENVELOPE {
            return Err(ReadError::Envelope(envelope));
        }
        if kind != KIND {
            return Err(ReadError::NotPostings);
        }
        if version != VERSION {
            return Err(ReadError::Version(version));
        }
        self.fill(20..HEADER + 8)?;
        self.check(HEADER + 8, true)?;
        let bytes = self.buffer.first_chunk().unwrap();
        Header::from_bytes(bytes).ok_or(ReadError::Damaged)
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

    /// The items that [`Sink::section`] wrote.
    ///
    /// The number of items is only a claim. Memory for it is reserved, which can fail, but not
    /// used before the bytes are there.
    fn section<T, const N: usize>(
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
