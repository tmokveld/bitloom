//! Find where patterns of any length occur in a set of records.
//!
//! An [`FmIndexBuilder`] takes whole records. [`finish`](FmIndexBuilder::finish) turns them
//! into an [`FmIndex`], which is read-only. It knows how often a pattern occurs without
//! going through its [`Matches`], and gives the record and start of each.
//!
//! ```
//! use bitloom::fm::{FmIndexBuilder, Match};
//!
//! let mut builder = FmIndexBuilder::new();
//! builder.add(0, b"ACGTNACG");
//! builder.add(1, b"TTACG");
//! let index = builder.finish()?;
//!
//! let matches = index.find(b"acg");
//! assert_eq!(matches.len(), 3); // Known without looking for the places.
//! let mut places: Vec<Match> = matches.collect();
//! places.sort(); // By record, then start.
//! assert_eq!(places[1], Match { record: 0, start: 5 });
//!
//! assert_eq!(index.find(b"TACG").len(), 1); // Not across the N.
//! assert_eq!(index.find(b"GTT").len(), 0); // Not from one record into the next.
//! # Ok::<(), bitloom::fm::Error>(())
//! ```
//!
//! Matches are exact. If all patterns are seeds of one length,
//! [`postings`](crate::postings) are many times as fast, but they take more memory. For
//! segments that are joined by links, see [`graph`].
//!
//! # Patterns
//!
//! Records and patterns can be ASCII or packed, and case makes no difference. Every byte
//! other than A, C, G and T is a break. A break in a record is part of no match, and a
//! pattern with a break has no matches. Neither has an empty pattern. For a
//! [`Record::Trusted`], you have promised that there is no break.
//!
//! # Strands
//!
//! The index holds the records as they are given. [`find_both`](FmIndex::find_both) also
//! searches the reverse complement of a pattern:
//!
//! ```
//! # let mut builder = bitloom::fm::FmIndexBuilder::new();
//! # builder.add(0, b"ACGTNACG");
//! # builder.add(1, b"TTACG");
//! # let index = builder.finish()?;
//! let (forward, reverse) = index.find_both(b"CGT");
//! assert_eq!(forward.len(), 1);
//! assert_eq!(reverse.unwrap().len(), 3); // ACG
//!
//! // Both strands of this one are the same, and so are its matches.
//! let (forward, reverse) = index.find_both(b"ACGT");
//! assert_eq!(forward.len(), 1);
//! assert!(reverse.is_none());
//! # Ok::<(), bitloom::fm::Error>(())
//! ```
//!
//! # Many patterns
//!
//! Each base of a pattern takes one or two reads from memory, and so does each of up to 31
//! steps to the place of a match. In an index that does not fit the caches of the processor,
//! it waits for nearly all of them. [`find_all`](FmIndex::find_all),
//! [`find_all_both`](FmIndex::find_all_both), [`locate_all`](FmIndex::locate_all) and
//! [`locate_tagged`](FmIndex::locate_tagged) let it
//! wait for many at the same time, so they are several times as fast as single calls.
//!
//! ```
//! # let mut builder = bitloom::fm::FmIndexBuilder::new();
//! # builder.add(0, b"ACGTNACG");
//! # builder.add(1, b"TTACG");
//! # let index = builder.finish()?;
//! let reads = ["CG", "TACG", "CC"];
//! let mut found = Vec::new();
//! // Keep the original read number when discarding frequent patterns.
//! index.find_all(reads, |i, matches| {
//!     if matches.len() <= 1 {
//!         found.push((i, matches));
//!     }
//! });
//! let mut places = Vec::new();
//! index.locate_tagged(&found, |i, place| places.push((i, place.record, place.start)));
//! assert_eq!(places, [(1, 1, 1)]);
//! # Ok::<(), bitloom::fm::Error>(())
//! ```
//!
//! # Memory
//!
//! An index takes about 0.6 bytes for each base, and 28 for each record and 8 for each break
//! or row of breaks. Building it takes about 8 bytes for each base in all, and one thread.
//!
//! Records can have up to 2^32 positions together, and up to 2^32 - 2 bases, counting one
//! more for each break, row of breaks or end of a record between two of them. One strand of
//! a human genome fits.
//!
//! # Files
//!
//! [`write_to`](FmIndex::write_to) saves an index and [`read_from`](FmIndex::read_from) loads
//! it, on any machine. That takes far less time and memory than to build it again. The file
//! also holds bytes of your own. Use them for what the index does not know, such as the names
//! of the records and their lengths.
//!
//! ```
//! use bitloom::fm::{FmIndex, FmIndexBuilder};
//! use std::fs::{self, File};
//!
//! let mut builder = FmIndexBuilder::new();
//! builder.add(0, b"ACGTNACG");
//! builder.add(1, b"TTACG");
//! let index = builder.finish()?;
//!
//! // Write to a new file first, so that a failure leaves an older index as it is.
//! let path = std::env::temp_dir().join(format!("bitloom-fm-{}.bli", std::process::id()));
//! let new = path.with_extension("new");
//! let mut file = File::create(&new)?;
//! index.write_to(&mut file, b"chr1 chr2")?;
//! file.sync_all()?;
//! fs::rename(&new, &path)?;
//!
//! let (loaded, metadata) = FmIndex::read_from(File::open(&path)?)?;
//! assert_eq!(metadata, b"chr1 chr2");
//! assert!(loaded.find(b"ACG").eq(index.find(b"ACG")));
//! # fs::remove_file(&path)?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Temporary files and renaming are left to you, as the example shows. A file can be read
//! only by versions of this crate with the same version of the format. Others give an error,
//! and the index has to be built again.

use crate::dna::Record;
pub use crate::file::ReadError;
use crate::records::{Records, RecordsBuilder};
use crate::suffix;
use core::iter::FusedIterator;
use core::ops::Range;
use core::{fmt, ptr};
use fronts::{Front, Fronts};
use places::Places;
use search::{Search, is_palindrome};

mod file;
mod fronts;
pub mod graph;
mod places;
mod search;
#[cfg(test)]
mod tests;

/// Patterns or matches that are worked on together, so that their reads overlap.
const MANY: usize = 64;

/// Too much for one index.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// The records have more than 2^32 positions together, or more than 2^32 - 2 bases and
    /// gaps between them.
    TooLarge,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooLarge => f.write_str("the records exceed 32 bits"),
        }
    }
}

impl core::error::Error for Error {}

/// Symbols of the text: 0 separates two runs of bases, A, C, G and T are 1 to 4.
const SYMBOLS: usize = 5;
const CODES: [u8; 256] = {
    let mut codes = [0; 256];
    let mut base = 0;
    while base < 4 {
        codes[b"ACGT"[base] as usize] = base as u8 + 1;
        codes[b"acgt"[base] as usize] = base as u8 + 1;
        base += 1;
    }
    codes
};

/// Bytes of a record that are translated together.
const CHUNK: usize = 1 << 12;

/// Collects records for an [`FmIndex`].
pub struct FmIndexBuilder {
    /// The runs of bases of all records, with a separator between two of them.
    text: Vec<u8>,
    /// Where each run is in the text. Its number is the place of its first base, and the
    /// symbol behind its last base belongs to it.
    runs: RecordsBuilder,
    /// The records with a base.
    records: RecordsBuilder,
    /// The number of the last record.
    last: Option<usize>,
    /// The longest text, and whether it or the places are exceeded.
    max_len: usize,
    too_large: bool,
}

impl fmt::Debug for FmIndexBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FmIndexBuilder").finish_non_exhaustive()
    }
}

impl Default for FmIndexBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl FmIndexBuilder {
    /// Prepare for records.
    pub fn new() -> Self {
        Self::with_max_len(suffix::MAX_LEN)
    }

    fn with_max_len(max_len: usize) -> Self {
        Self {
            text: Vec::new(),
            runs: RecordsBuilder::default(),
            records: RecordsBuilder::default(),
            last: None,
            max_len,
            too_large: false,
        }
    }

    /// Add the record with the number `record`.
    ///
    /// The numbers must increase, but some can be missing. A record can be empty or have no
    /// bases.
    ///
    /// # Panics
    /// Panics if `record` is not greater than in the call before.
    pub fn add<'a>(&mut self, record: usize, sequence: impl Into<Record<'a>>) {
        self.add_record(record, sequence.into());
    }

    fn add_record(&mut self, record: usize, sequence: Record<'_>) {
        assert!(
            self.last.is_none_or(|last| last < record),
            "the records are not in order"
        );
        self.last = Some(record);
        if self.too_large {
            return;
        }
        let len = sequence.len();
        self.text
            .reserve(len.min(self.max_len - self.text.len()) + 1);
        let mut chunk = [0; CHUNK];
        // Place and start of a run, which can go on in the next chunk.
        let mut run = None;
        let mut at = 0;
        for start in (0..len).step_by(CHUNK) {
            let chunk = &mut chunk[..CHUNK.min(len - start)];
            translate(&sequence, start, chunk);
            for (i, bases) in chunk.split(|&symbol| symbol == 0).enumerate() {
                if i > 0 {
                    // There is a break between two parts.
                    self.end_run(record, run.take(), at);
                    at += 1;
                }
                if bases.is_empty() {
                    continue;
                }
                let (place, _) = *run.get_or_insert_with(|| {
                    if !self.text.is_empty() {
                        self.text.push(0);
                    }
                    (self.records.place(record, at), at)
                });
                if place > u64::from(u32::MAX) || self.text.len() + bases.len() > self.max_len {
                    self.too_large = true;
                    // It is of no use any more.
                    self.text = Vec::new();
                    return;
                }
                self.text.extend_from_slice(bases);
                at += bases.len();
            }
        }
        self.end_run(record, run, at);
    }

    /// Note a run, if there is one, that ends before `end`.
    fn end_run(&mut self, record: usize, run: Option<(u64, usize)>, end: usize) {
        if let Some((place, start)) = run {
            self.records.place(record, end - 1);
            self.runs.place(place as usize, end - start);
        }
    }

    /// Sort all suffixes of the records, so that patterns can be found.
    ///
    /// # Errors
    /// Returns [`Error::TooLarge`] if the records have more than 2^32 positions together,
    /// each counted up to its last base, or too many bases. The [module](self) has the exact
    /// limit.
    pub fn finish(self) -> Result<FmIndex, Error> {
        if self.too_large {
            return Err(Error::TooLarge);
        }
        let records = self.records.finish().ok_or(Error::TooLarge)?;
        let runs = self.runs.finish().ok_or(Error::TooLarge)?;
        let last = self.text.last().copied();
        let (suffixes, fronts) = suffix::sort(&self.text, SYMBOLS);
        drop(self.text);

        // Row 0 is the empty suffix. What is in front of it is the end of the text.
        let front = |row: usize| match row.checked_sub(1) {
            Some(i) => fronts[i],
            None => last.unwrap_or(0),
        };
        let place = |at: u32| {
            let (place, start) = runs.locate(at);
            (place + start) as u32
        };
        let rows = suffixes.len() + 1;
        let begins = suffixes.iter().zip(&fronts);
        let begins = begins.filter(|&(_, &front)| front == 0);
        let mut begins: Vec<_> = begins.map(|(&at, _)| place(at)).collect();
        begins.shrink_to_fit();
        // The first rows are the empty suffix and those that begin with a separator.
        let others = begins.len().max(1);
        let places =
            Places::new((0..rows).map(|row| (row >= others).then(|| place(suffixes[row - 1]))));
        drop(suffixes);
        Ok(FmIndex {
            fronts: Fronts::new((0..rows).map(front)),
            places,
            begins,
            records,
        })
    }
}

/// The symbols of a record from `start` on.
fn translate(sequence: &Record<'_>, start: usize, symbols: &mut [u8]) {
    let range = start..start + symbols.len();
    match sequence {
        Record::Ascii(text) => {
            for (symbol, &byte) in symbols.iter_mut().zip(&text[range]) {
                *symbol = CODES[usize::from(byte)];
            }
        }
        Record::Trusted(text) => {
            for (symbol, &byte) in symbols.iter_mut().zip(&text[range]) {
                *symbol = CODES[usize::from(byte)].max(1);
            }
        }
        Record::Packed(view) => {
            for (symbol, at) in symbols.iter_mut().zip(range) {
                *symbol = view.get(at).map_or(0, |base| CODES[usize::from(base)]);
            }
        }
    }
}

/// Finds patterns in a set of records, from an [`FmIndexBuilder`] or a file.
///
/// See the [module](self) for what a match is. Threads can share an index.
#[derive(Clone)]
pub struct FmIndex {
    fronts: Fronts,
    places: Places,
    /// The place of each run, in the order of their rows.
    begins: Vec<u32>,
    records: Records,
}

const _: () = {
    const fn shared<T: Send + Sync>() {}
    shared::<FmIndex>();
};

impl fmt::Debug for FmIndex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FmIndex").finish_non_exhaustive()
    }
}

impl FmIndex {
    /// The matches of a pattern.
    ///
    /// Use [`find_all`](Self::find_all) for many patterns.
    pub fn find<'p>(&self, pattern: impl Into<Record<'p>>) -> Matches<'_> {
        self.search(pattern.into(), false)
    }

    /// The matches of a pattern and those of its reverse complement.
    ///
    /// The second are `None` if both are the same pattern, so that no match comes twice. The
    /// empty pattern is one of these. A pattern with a break is not, and has no matches on
    /// either strand.
    pub fn find_both<'p>(
        &self,
        pattern: impl Into<Record<'p>>,
    ) -> (Matches<'_>, Option<Matches<'_>>) {
        let pattern = pattern.into();
        let reverse = (!is_palindrome(&pattern)).then(|| self.search(pattern, true));
        (self.search(pattern, false), reverse)
    }

    /// Call `visit(i, matches)` for each pattern in turn, where `matches` are those of
    /// [`find`](Self::find) for the pattern with the number `i`, from 0. There is a call for
    /// patterns without matches too.
    pub fn find_all<'a, 'p>(
        &'a self,
        patterns: impl IntoIterator<Item: Into<Record<'p>>>,
        mut visit: impl FnMut(usize, Matches<'a>),
    ) {
        let mut patterns = patterns.into_iter().map(Into::into).fuse();
        let mut searches = [Search::NONE; MANY];
        let mut first = 0;
        loop {
            let mut count = 0;
            for (search, pattern) in searches.iter_mut().zip(&mut patterns) {
                *search = Search::new(&self.fronts, pattern, false);
                count += 1;
            }
            if count == 0 {
                break;
            }
            self.search_all(&mut searches);
            for search in &searches[..count] {
                visit(first, self.matches(search.rows));
                first += 1;
            }
        }
    }

    /// Call `visit(i, forward, reverse)` for each pattern in turn, with the results of
    /// [`find_both`](Self::find_both) for the pattern with the number `i`, from 0.
    pub fn find_all_both<'a, 'p>(
        &'a self,
        patterns: impl IntoIterator<Item: Into<Record<'p>>>,
        mut visit: impl FnMut(usize, Matches<'a>, Option<Matches<'a>>),
    ) {
        let mut patterns = patterns.into_iter().map(Into::into).fuse();
        let mut searches = [Search::NONE; MANY];
        let mut palindromes = [false; MANY / 2];
        let mut first = 0;
        loop {
            let mut count = 0;
            let pairs = searches.as_chunks_mut::<2>().0.iter_mut();
            for ((pair, palindrome), pattern) in pairs.zip(&mut palindromes).zip(&mut patterns) {
                *palindrome = is_palindrome(&pattern);
                pair[0] = Search::new(&self.fronts, pattern, false);
                if !*palindrome {
                    pair[1] = Search::new(&self.fronts, pattern, true);
                }
                count += 1;
            }
            if count == 0 {
                break;
            }
            self.search_all(&mut searches);
            let pairs = searches.as_chunks::<2>().0.iter();
            for (pair, palindrome) in pairs.zip(palindromes).take(count) {
                let reverse = (!palindrome).then(|| self.matches(pair[1].rows));
                visit(first, self.matches(pair[0].rows), reverse);
                first += 1;
            }
        }
    }

    /// Call `visit(i, place)` for each of `matches[i]` that is left, for one `i` after the
    /// other and in the same order as `matches[i]` itself. The number `i` is the
    /// position in this slice. Use [`locate_tagged`](Self::locate_tagged) to keep
    /// pattern numbers through filtering or reordering.
    ///
    /// # Panics
    /// Panics if some of the matches are from another index.
    pub fn locate_all(&self, matches: &[Matches<'_>], visit: impl FnMut(usize, Match)) {
        self.locate(matches.iter(), visit);
    }

    /// Like [`locate_all`](Self::locate_all), calling `visit(tag, place)` with
    /// the tag supplied alongside each set of matches. Tags can repeat and can
    /// include the strand as well as the pattern number. Only the matches left
    /// in each iterator are visited, in slice order and then iterator order.
    ///
    /// # Panics
    /// Panics before the first call if any matches are from another index.
    pub fn locate_tagged<T: Copy>(
        &self,
        matches: &[(T, Matches<'_>)],
        mut visit: impl FnMut(T, Match),
    ) {
        self.locate(matches.iter().map(|(_, set)| set), |i, place| {
            visit(matches[i].0, place)
        });
    }

    fn locate<'a>(
        &self,
        matches: impl Iterator<Item = &'a Matches<'a>> + Clone,
        mut visit: impl FnMut(usize, Match),
    ) {
        assert!(
            matches.clone().all(|set| ptr::eq(set.index, self)),
            "the matches are from another index"
        );
        let rows = matches.enumerate();
        let mut rows = rows.flat_map(|(i, matches)| matches.rows.clone().map(move |row| (i, row)));
        let (mut numbers, mut places) = ([0; MANY], [0; MANY]);
        loop {
            let mut count = 0;
            for ((number, place), (i, row)) in numbers.iter_mut().zip(&mut places).zip(&mut rows) {
                (*number, *place) = (i, row as u32);
                count += 1;
            }
            if count == 0 {
                break;
            }
            self.walk_all(&mut places[..count]);
            for (&i, &place) in numbers.iter().zip(&places[..count]) {
                visit(i, self.place(place));
            }
        }
    }

    fn matches(&self, rows: (usize, usize)) -> Matches<'_> {
        Matches {
            index: self,
            rows: rows.0..rows.1,
        }
    }

    fn search(&self, pattern: Record<'_>, reverse: bool) -> Matches<'_> {
        let mut search = Search::new(&self.fronts, pattern, reverse);
        while search.goes_on() {
            search.step(&self.fronts);
        }
        self.matches(search.rows)
    }

    /// Finish all searches. Each round takes one base of every pattern that is not done. Those
    /// of an earlier block are, so they can stay behind the last ones.
    #[inline(never)]
    fn search_all(&self, searches: &mut [Search<'_>; MANY]) {
        // Noted without a branch, since it is hard to foresee when a search ends.
        let mut active = [0; MANY];
        let mut count = 0;
        for (i, search) in searches.iter().enumerate() {
            active[count] = i as u8;
            count += usize::from(search.goes_on());
        }
        while count > 0 {
            let mut left = 0;
            for at in 0..count {
                let i = active[at];
                let search = &mut searches[usize::from(i)];
                search.step(&self.fronts);
                active[left] = i;
                left += usize::from(search.goes_on());
            }
            count = left;
        }
    }

    /// The place of a row that begins with a base. Goes to the row of the suffix that is one
    /// base longer until its place is stored or a run begins.
    fn walk(&self, mut row: usize) -> u32 {
        for steps in 0..places::STEP {
            match self.stored(row) {
                Ok(place) => return place.saturating_add(steps),
                Err(longer) => row = longer,
            }
        }
        // Only in a file made up on purpose, in which it could go on for ever.
        0
    }

    /// The same for all of `rows`, which are replaced by their places.
    #[inline(never)]
    fn walk_all(&self, rows: &mut [u32]) {
        let mut active: [u8; MANY] = core::array::from_fn(|i| i as u8);
        let (mut count, mut steps) = (rows.len(), 0);
        while count > 0 && steps < places::STEP {
            let mut left = 0;
            for at in 0..count {
                let i = active[at];
                let row = &mut rows[usize::from(i)];
                match self.stored(*row as usize) {
                    Ok(place) => *row = place.saturating_add(steps),
                    Err(longer) => {
                        *row = longer as u32;
                        active[left] = i;
                        left += 1;
                    }
                }
            }
            count = left;
            steps += 1;
        }
        for &i in &active[..count] {
            rows[usize::from(i)] = 0;
        }
    }

    /// The place of a row, or else the row of the suffix that is one base longer.
    #[inline(always)]
    fn stored(&self, row: usize) -> Result<u32, usize> {
        if let Some(place) = self.places.get(row) {
            return Ok(place);
        }
        match self.fronts.front(row) {
            Front::Run(run) => Ok(self.begins[run]),
            Front::Row(row) => Err(row),
        }
    }

    #[inline]
    fn place(&self, place: u32) -> Match {
        // Only in a file made up on purpose it can be behind the end.
        let last = (self.records.end - 1) as u32;
        let (record, start) = self.records.locate(place.min(last));
        Match { record, start }
    }
}

/// Where a pattern occurs.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Match {
    /// Number of the record, as it was added.
    pub record: usize,
    /// Start of the match in the record.
    pub start: usize,
}

/// The matches of one pattern, from an [`FmIndex`].
///
/// [`len`](ExactSizeIterator::len) does not go through the matches. So it can count them, or
/// decide whether a pattern occurs too often to be of use.
///
/// Matches come in the order of what follows them in their record, where a break or the end
/// is less than A. So they are not in the order of their places, and the first few are no
/// fair sample. For all matches, [`locate_all`](FmIndex::locate_all) is faster.
#[derive(Clone)]
pub struct Matches<'a> {
    index: &'a FmIndex,
    rows: Range<usize>,
}

impl fmt::Debug for Matches<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // To find all places could take long.
        f.debug_struct("Matches")
            .field("len", &self.len())
            .finish_non_exhaustive()
    }
}

impl Iterator for Matches<'_> {
    type Item = Match;

    #[inline]
    fn next(&mut self) -> Option<Match> {
        let row = self.rows.next()?;
        Some(self.index.place(self.index.walk(row)))
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        self.rows.size_hint()
    }

    // Without looking for the places of those that are left out.
    #[inline]
    fn nth(&mut self, n: usize) -> Option<Match> {
        let row = self.rows.nth(n)?;
        Some(self.index.place(self.index.walk(row)))
    }

    #[inline]
    fn count(self) -> usize {
        self.len()
    }
}

impl ExactSizeIterator for Matches<'_> {}
impl FusedIterator for Matches<'_> {}
