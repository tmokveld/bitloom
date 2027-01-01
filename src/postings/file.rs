//! Postings in a file.
//!
//! Numbers in the header, besides those of [all kinds of index](crate::file):
//!
//! | Bytes | Content |
//! |---:|---|
//! | 4, 4 | k, and the slots of a line, which tell `Narrow` from `Wide` |
//! | 8, 8, 8 | Number of seeds, homes and places |
//! | 8, 8, 8 | Number of records, words in lists and lines |
//!
//! Sections:
//!
//! | Bytes | Content |
//! |---:|---|
//! | 4 each | The first place of each record |
//! | 8 each | The number of each record |
//! | 8 each | Lists, in the order of the slots that point to them |
//! | 64 each | Lines |

use super::lines::{Line, Narrow, Plan, Wide};
use super::{Lines, Postings};
use crate::file::{Kind, OWN, POSTINGS, ReadError, Sink, Source, records_sections};
use crate::kmer::DnaKmer;
use std::io::{self, Read, Write};

/// Version of the format. Raise it with every change to what this file, `lines.rs`,
/// `scramble`, the order of [`Strand`](crate::kmer::Strand) or `mix64` put into a file. The
/// test `fixed_bytes` notices such a change.
pub(super) const VERSION: u32 = 1;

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
            k: self.k() as u32,
            slots: slots as u32,
            seeds: self.len as u64,
            homes: self.plan.homes,
            places: self.records.end,
            records: self.records.entries.len() as u64,
            words: self.lists.len() as u64,
            lines: lines as u64,
        };
        let mut sink = Sink::new(output, &header, metadata)?;
        sink.records(&self.records)?;
        sink.section(&self.lists, |word| word.to_le_bytes())?;
        match &self.lines {
            Lines::Narrow(lines) => sink.section(lines, |line| line.to_bytes())?,
            Lines::Wide(lines) => sink.section(lines, |line| line.to_bytes())?,
        }
        sink.finish()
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
        Self::read_with(&mut input, |_, bytes| Ok(bytes))
    }

    /// Check the caller's metadata before allocating the tables.
    pub(crate) fn read_with<T, E: From<ReadError>>(
        input: &mut dyn Read,
        check: impl FnOnce(usize, Vec<u8>) -> Result<T, E>,
    ) -> Result<(Self, T), E> {
        let (source, header, metadata) = Source::new::<Header>(input)?;
        let data = check(header.k as usize, metadata)?;
        Ok((Self::read_tables(source, header)?, data))
    }

    fn read_tables(mut source: Source<'_>, header: Header) -> Result<Self, ReadError> {
        let records = source.records(header.records)?;
        let lists = source.section(header.words, |&bytes| u64::from_le_bytes(bytes))?;
        let lines = if header.slots as usize == Narrow::SLOTS {
            Lines::Narrow(source.section(header.lines, Narrow::from_bytes)?)
        } else {
            Lines::Wide(source.section(header.lines, Wide::from_bytes)?)
        };
        source.finish()?;
        let records = records.finish(header.places)?;
        let postings = Self {
            plan: Plan::new(2 * header.k, header.homes),
            lines,
            lists,
            records,
            len: usize::try_from(header.seeds).map_err(|_| ReadError::TooLarge)?,
        };
        if postings.is_sound() {
            Ok(postings)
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

/// What the header says about postings.
struct Header {
    k: u32,
    slots: u32,
    seeds: u64,
    homes: u64,
    places: u64,
    records: u64,
    words: u64,
    lines: u64,
}

impl Kind for Header {
    const NUMBER: u32 = POSTINGS;
    const VERSION: u32 = VERSION;

    fn numbers(&self) -> [u64; OWN] {
        [
            u64::from(self.slots) << 32 | u64::from(self.k),
            self.seeds,
            self.homes,
            self.places,
            self.records,
            self.words,
            self.lines,
        ]
    }

    fn from_numbers(numbers: [u64; OWN]) -> Option<Self> {
        let [form, seeds, homes, places, records, words, lines] = numbers;
        let (k, slots) = (form as u32, (form >> 32) as u32);
        // The table can be searched.
        let sound = (1..=DnaKmer::MAX_K).contains(&(k as usize))
            && (1..=lines).contains(&homes)
            && match slots as usize {
                // The parts of codes at their homes have to fit at least.
                Narrow::SLOTS => Plan::new(2 * k, homes).fits_narrow(0),
                slots => slots == Wide::SLOTS,
            };
        sound.then_some(Self {
            k,
            slots,
            seeds,
            homes,
            places,
            records,
            words,
            lines,
        })
    }

    fn sections(&self) -> Vec<(u64, u64)> {
        let own = [(self.words, 8), (self.lines, 64)];
        [records_sections(self.records), own].concat()
    }
}
