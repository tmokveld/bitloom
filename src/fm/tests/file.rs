//! Files that are whole, damaged, and made up on purpose.
//!
//! `check` also saves, loads and searches again whatever the other tests build.

use super::super::file::Header;
use super::*;
use crate::file::tests::{Slow, seal, set, word};
use crate::file::{BUFFER, Kind, ReadError};
use crate::postings::{Postings, PostingsBuilder};
use std::error::Error as _;
use std::io::ErrorKind;

fn save(index: &FmIndex, metadata: &[u8]) -> Vec<u8> {
    let mut bytes = Vec::new();
    index.write_to(&mut bytes, metadata).unwrap();
    assert_eq!(bytes.len() % 64, 0);
    assert_eq!(bytes.len() as u64, word(&bytes, LEN));
    bytes
}

/// Save and load. The input goes on behind the index.
pub(super) fn reload(index: &FmIndex) -> FmIndex {
    let mut bytes = save(index, b"what the index does not know");
    bytes.push(1);
    let mut input = &bytes[..];
    let (loaded, metadata) = FmIndex::read_from(&mut input).unwrap();
    assert_eq!(input, [1]);
    assert_eq!(metadata, b"what the index does not know");
    bytes.pop();
    assert!(save(&loaded, &metadata) == bytes);
    loaded
}

/// Three records with a base, with breaks and Ns at their ends, and some numbers missing. A
/// long one has several lines of both kinds.
fn small(long: bool) -> FmIndex {
    let lens = if long { [250, 110, 274] } else { [70, 50, 90] };
    let mut rng = Rng(13);
    let mut builder = FmIndexBuilder::new();
    for (number, len) in [2, 5, 6].into_iter().zip(lens) {
        let mut record = [b"NN", &rng.bases(len, b"ACGT")[..], b"NNN"].concat();
        record[len / 3] = b'N';
        builder.add(number, &record);
        if number == 2 {
            builder.add(3, "NNNN");
        }
    }
    let index = builder.finish().unwrap();
    assert_eq!(index.fronts.lines.len(), if long { 4 } else { 2 });
    assert_eq!(index.places.marks.len(), if long { 2 } else { 1 });
    assert_eq!((index.begins.len(), index.records.entries.len()), (6, 3));
    index
}

/// Search every base and some longer patterns in both ways. Every match has to be in a record.
fn matches_of_all(index: &FmIndex) -> Vec<Vec<Match>> {
    let mut found = Vec::new();
    index.find_all(["A", "C", "G", "T", "AC", "GTA"], |_, m| found.push(m));
    let mut all = vec![Vec::new(); found.len()];
    index.locate_all(&found, |i, place| all[i].push(place));
    for (matches, all) in found.into_iter().zip(&all) {
        assert!(matches.eq(all.iter().copied()));
    }
    let records = &index.records;
    for found in all.iter().flatten() {
        let mut ids = records.entries.ids();
        let record = ids.position(|id| id == found.record as u64);
        let record = record.unwrap();
        let begin = |record: usize| Some(u64::from(records.entries.low().get(record)?.begin));
        let next = begin(record + 1);
        let end = next.unwrap_or(records.end) - begin(record).unwrap();
        assert!((found.start as u64) < end);
    }
    all
}

/// Where the header has its numbers.
const LEN: usize = 24;
const METADATA: usize = 32;
const ROWS: usize = 64;
const RUNS: usize = 72;
const PLACES: usize = 80;
const END: usize = 88;
const RECORDS: usize = 96;

/// Where the sections begin.
#[derive(Clone, Copy)]
struct Sections {
    begins: usize,
    ids: usize,
    runs: usize,
    run_places: usize,
    lines: usize,
    marks: usize,
    places: usize,
    end: usize,
}

fn sections(bytes: &[u8]) -> Sections {
    let blocks = |len: u64| len.next_multiple_of(64) as usize;
    let count = |at: usize| word(bytes, at);
    let begins = 128 + blocks(count(METADATA) + 8);
    let ids = begins + blocks(4 * count(RECORDS));
    let runs = ids + blocks(8 * count(RECORDS));
    let run_places = runs + blocks(4 * count(RUNS));
    let lines = run_places + blocks(4 * count(RUNS));
    let marks = lines + 64 * (count(ROWS) as usize / fronts::ROWS + 1);
    let places = marks + 64 * (count(ROWS) as usize).div_ceil(places::ROWS);
    let end = places + blocks(4 * count(PLACES));
    assert_eq!(end + 64, bytes.len());
    Sections {
        begins,
        ids,
        runs,
        run_places,
        lines,
        marks,
        places,
        end,
    }
}

fn half(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(*bytes[at..].first_chunk().unwrap())
}

fn set_half(bytes: &mut [u8], at: usize, half: u32) {
    bytes[at..at + 4].copy_from_slice(&half.to_le_bytes());
}

/// What a file stores as the base in front of a row, 0 to 3.
fn front(bytes: &[u8], row: usize) -> u8 {
    let (line, i) = (
        sections(bytes).lines + row / fronts::ROWS * 64,
        row % fronts::ROWS,
    );
    let bit = |plane: usize| bytes[line + plane + i / 8] >> (i % 8) & 1;
    bit(16) | bit(40) << 1
}

fn set_front(bytes: &mut [u8], row: usize, base: u8) {
    let (line, i) = (
        sections(bytes).lines + row / fronts::ROWS * 64,
        row % fronts::ROWS,
    );
    for (plane, bit) in [(16, base & 1), (40, base >> 1)] {
        let byte = &mut bytes[line + plane + i / 8];
        *byte = *byte & !(1 << (i % 8)) | bit << (i % 8);
    }
}

/// Read a file after a change with right checksums, and search everything if that works.
fn tampered(bytes: &[u8], change: impl Fn(&mut Vec<u8>)) -> Result<FmIndex, ReadError> {
    let mut bytes = bytes.to_vec();
    change(&mut bytes);
    seal(&mut bytes);
    let (index, _) = FmIndex::read_from(&bytes[..])?;
    matches_of_all(&index);
    Ok(index)
}

/// If this fails, files that others have saved can no longer be read, or would give wrong
/// matches. Then raise `VERSION` and store the new bytes here.
#[test]
fn fixed_bytes() {
    for (records, len, words) in [fixed::SOME, fixed::NONE] {
        let records = records.iter().map(|&(i, record)| (i, record.into()));
        let reference = Reference::new(records.collect());
        let mut bytes = vec![0; len];
        for &(at, word) in words {
            set(&mut bytes, at, word);
        }
        let saved = save(&reference.index(), b"names");
        assert_eq!(saved.len(), len);
        for at in (0..len).step_by(8) {
            let same = word(&saved, at) == word(&bytes, at);
            assert!(same, "the format has changed at byte {at}");
        }
        let (loaded, metadata) = FmIndex::read_from(&bytes[..]).unwrap();
        assert_eq!(metadata, b"names");
        let patterns = patterns(&mut Rng(14), &reference.records, 50, 20);
        check_one(&reference, &loaded, &patterns);
    }
}

#[test]
fn the_same_bytes_for_the_same_records() {
    let record = Rng(15).bases(500, b"ACGTacgtN");
    let upper = record.to_ascii_uppercase();
    let bytes = save(&index_of(Record::Ascii(&record)), b"");
    assert!(save(&index_of(Record::Ascii(&upper)), b"") == bytes);
    let packed = PackedDna::encode(&record);
    assert!(save(&index_of(Record::from(&packed)), b"") == bytes);
}

#[test]
fn every_flip_and_every_cut() {
    let mut bytes = save(&small(true), b"some metadata");
    for len in 0..bytes.len() {
        let result = FmIndex::read_from(&bytes[..len]);
        assert!(matches!(result, Err(ReadError::Damaged)), "{len} bytes");
    }
    for bit in 0..8 * bytes.len() {
        bytes[bit / 8] ^= 1 << (bit % 8);
        assert!(FmIndex::read_from(&bytes[..]).is_err(), "bit {bit}");
        bytes[bit / 8] ^= 1 << (bit % 8);
    }
    assert!(FmIndex::read_from(&bytes[..]).is_ok());
}

#[test]
fn every_byte_with_right_checksums() {
    let bytes = save(&small(false), b"some metadata");
    let mut again = bytes.clone();
    let (mut taken, mut refused) = (0, 0);
    for at in 0..bytes.len() {
        let old = bytes[at];
        let flips = (0..8).map(|bit| old ^ 1 << bit);
        for new in flips.chain([0, 1, 255, old.wrapping_add(1), old.wrapping_sub(1)]) {
            again.copy_from_slice(&bytes);
            again[at] = new;
            seal(&mut again);
            match FmIndex::read_from(&again[..]) {
                Ok((index, _)) => {
                    matches_of_all(&index);
                    taken += 1;
                }
                Err(_) => refused += 1,
            }
        }
    }
    assert!(taken > 500 && refused > 5_000, "{taken} {refused}");
}

/// One file for every rule, which breaks no other if that is possible.
#[test]
fn files_made_up_on_purpose() {
    let bytes = save(&small(true), b"some metadata");
    let at = sections(&bytes);
    let count = |at: usize| word(&bytes, at);
    let refused = |what: &str, change: &dyn Fn(&mut Vec<u8>)| {
        let result = tampered(&bytes, change);
        let damaged = matches!(result, Err(ReadError::Damaged));
        assert!(damaged, "{what}: {result:?}");
    };
    let add = |at: usize, n: u64| {
        move |bytes: &mut Vec<u8>| {
            let old = word(bytes, at);
            set(bytes, at, old.wrapping_add(n));
        }
    };
    let add_half = |at: usize, n: u32| {
        move |bytes: &mut Vec<u8>| {
            let old = half(bytes, at);
            set_half(bytes, at, old.wrapping_add(n));
        }
    };
    assert!(tampered(&bytes, |_| ()).is_ok());

    // The header. One more or less of anything needs no other length.
    let less = u64::MAX;
    for number in [ROWS, RUNS, PLACES, RECORDS] {
        refused("one more", &add(number, 1));
        refused("one less", &add(number, less));
    }
    refused("more than 2^32 places", &|bytes| {
        set(bytes, END, (1 << 32) + 1);
    });
    refused("another length", &add(LEN, 64));
    refused("metadata elsewhere", &add(16, 64 << 32));
    for reserved in [40, 48, 56, 104, 112] {
        refused("a reserved byte", &add(reserved, 1));
    }
    // Zeros behind the metadata and every section that does not fill its last block.
    assert!(!count(PLACES).is_multiple_of(16));
    for end in [
        144,
        at.ids,
        at.runs,
        at.run_places,
        at.lines,
        at.end,
        at.end + 56,
    ] {
        refused("bytes behind a section", &add(end - 8, 1 << 60));
    }

    // Records: three, numbers 2, 5 and 6.
    let begin = |i: usize| half(&bytes, at.begins + 4 * i);
    refused("the first record begins at 1", &add_half(at.begins, 1));
    refused("a record begins with the one before", &|bytes| {
        set_half(bytes, at.begins + 8, begin(1));
    });
    refused("the last record begins at the end", &|bytes| {
        set_half(bytes, at.begins + 8, count(END) as u32);
    });
    refused("two records with a number", &add(at.ids + 8, 1));
    refused("numbers go back", &add(at.ids + 8, 2));

    // Runs. Two of them are in one line, so its numbers stay right.
    let run = |i: usize| half(&bytes, at.runs + 4 * i) as usize;
    let runs = 0..count(RUNS) as usize;
    let pair = (1..runs.end).find(|&i| run(i - 1) / fronts::ROWS == run(i) / fronts::ROWS);
    let second = at.runs + 4 * pair.unwrap();
    let (first, rows) = (second - 4, [second - 4, second].map(|at| half(&bytes, at)));
    refused("a run twice", &|bytes| set_half(bytes, second, rows[0]));
    refused("runs in another order", &|bytes| {
        set_half(bytes, first, rows[1]);
        set_half(bytes, second, rows[0]);
    });
    refused("a run behind the last row", &|bytes| {
        set_half(bytes, at.runs + 4 * (runs.end - 1), count(ROWS) as u32);
    });
    for i in runs.clone() {
        let line = run(i) / fronts::ROWS * fronts::ROWS;
        for base in 1..4 {
            let mut rows = line..(line + fronts::ROWS).min(count(ROWS) as usize);
            let other = rows.find(|&row| front(&bytes, row) == base).unwrap();
            // Each line has as many of each base as before.
            refused("a run with a base in front", &|bytes| {
                set_front(bytes, run(i), base);
                set_front(bytes, other, 0);
            });
        }
        refused("a run that begins at the end", &|bytes| {
            set_half(bytes, at.run_places + 4 * i, count(END) as u32);
        });
    }

    // Lines.
    let lines: Vec<_> = (at.lines..at.marks).step_by(64).collect();
    for &line in &lines {
        for base in 0..4 {
            refused("one row more in a line", &add_half(line + 4 * base, 1));
        }
    }
    for base in 0..4 {
        refused("one row more in all lines", &|bytes| {
            let line = |&line: &usize| add_half(line + 4 * base, 1)(bytes);
            lines.iter().for_each(line);
        });
    }
    refused("all rows one further", &|bytes| {
        for at in (at.lines..at.marks).step_by(64) {
            (0..4).for_each(|base| add_half(at + 4 * base, 1)(bytes));
        }
    });
    let last = count(ROWS) as usize;
    assert!(!last.is_multiple_of(64) && last % fronts::ROWS < 128);
    let end = lines.len() * fronts::ROWS;
    for row in [last, last.next_multiple_of(64), end - 1] {
        for base in 1..4 {
            // All counts agree, as if there were a run less.
            refused("a base behind the last row", &|bytes| {
                set_front(bytes, row, base);
                for at in (at.lines..at.marks).step_by(64) {
                    let earlier = 0..=usize::from(base);
                    earlier.for_each(|base| add_half(at + 4 * base, u32::MAX)(bytes));
                }
            });
        }
    }

    // Marks. The last line has some and rows that are not in use.
    let marks = at.places - 64;
    let bit = |row: usize| (marks + (row + 32) / 8, 1u8 << (row % 8));
    let marked = |row: usize| bytes[bit(row).0] & bit(row).1 != 0;
    for line in [at.marks, marks] {
        refused("a mark more before a line", &add_half(line, 1));
        refused("a mark less before a line", &add_half(line, u32::MAX));
    }
    let used = last - places::ROWS;
    for row in [
        (0..used).find(|&row| !marked(row)).unwrap(),
        (0..used).find(|&row| marked(row)).unwrap(),
    ] {
        refused("a mark more or less", &|bytes| {
            bytes[bit(row).0] ^= bit(row).1;
        });
    }
    let old = (0..used).find(|&row| marked(row)).unwrap();
    for row in [
        used,
        (used + 32).next_multiple_of(64) - 32,
        places::ROWS - 1,
    ] {
        assert!(row >= used);
        refused("a mark behind the last row", &|bytes| {
            bytes[bit(old).0] ^= bit(old).1;
            bytes[bit(row).0] ^= bit(row).1;
        });
    }
    assert!(count(END).is_multiple_of(u64::from(places::STEP)));
    for i in 0..count(PLACES) as usize {
        let place = at.places + 4 * i;
        refused("a place that is not stored", &add_half(place, 1));
        refused("a place not stored in this version", &|bytes| {
            set_half(bytes, place, 16);
        });
        refused("a place at the end", &|bytes| {
            set_half(bytes, place, count(END) as u32);
        });
    }
}

/// The numbers in the header alone, since a file for some of these would be long.
#[test]
fn numbers_in_the_header() {
    let sound = |rows, others: [u64; 4]| {
        let [runs, places, end, records] = others;
        let numbers = [rows, runs, places, end, records, 0, 0];
        let header = Header::from_numbers(numbers);
        assert!(header.as_ref().is_none_or(|h| h.numbers() == numbers));
        header.is_some()
    };
    assert!(sound(1, [0; 4]));
    for rows in [2, 1_000, u64::from(u32::MAX)] {
        assert!(sound(rows, [1; 4]));
        assert!(sound(rows, [1, 0, 1, 1]));
        assert!(!sound(rows, [0, 1, 1, 1]));
        assert!(!sound(rows, [1, 1, 0, 1]));
        assert!(!sound(rows, [1, 1, 1, 0]));
    }
    for i in 0..4 {
        assert!(!sound(1, std::array::from_fn(|j| u64::from(i == j))));
    }
    for rows in [0, 1 << 32, (1 << 32) + 1, 1 << 63, u64::MAX] {
        assert!(!sound(rows, [0; 4]) && !sound(rows, [1; 4]), "{rows} rows");
    }
}

/// All numbers agree, but going back from some rows leads round for ever, and from others to a
/// place behind the end.
#[test]
fn walks_in_a_circle() {
    let mut rng = Rng(16);
    let (mut circles, mut behind) = (0, 0);
    for _ in 0..50 {
        let bytes = save(&index_of((&rng.bases(150, b"ACGT")).into()), b"");
        let (at, rows) = (sections(&bytes), word(&bytes, ROWS) as usize);
        let run = half(&bytes, at.runs) as usize;
        let mut others = (0..2).map(|_| {
            loop {
                let row = rng.below(rows);
                if row != run {
                    break row;
                }
            }
        });
        let (a, b) = (others.next().unwrap(), others.next().unwrap());
        let index = tampered(&bytes, |bytes| {
            let (x, y) = (front(bytes, a), front(bytes, b));
            set_front(bytes, a, y);
            set_front(bytes, b, x);
            for i in 0..word(bytes, PLACES) as usize {
                set_half(bytes, at.places + 4 * i, 128);
            }
        });
        let index = index.unwrap();
        for start in 1..rows {
            let (mut row, mut steps) = (start, 0);
            let place = loop {
                match index.stored(row) {
                    Ok(place) => break Some(place),
                    Err(_) if steps > rows => break None,
                    Err(longer) => row = longer,
                }
                steps += 1;
            };
            circles += usize::from(place.is_none());
            behind += usize::from(place.is_some_and(|place| place as usize + steps >= 150));
        }
    }
    assert!(circles > 100 && behind > 100, "{circles} {behind}");
}

/// A run that claims to begin at the last of 2^32 places.
#[test]
fn places_do_not_exceed_32_bits() {
    let mut builder = FmIndexBuilder::new();
    builder.records.place(0, u32::MAX as usize - 100);
    builder.add(1, &Rng(17).bases(100, b"ACGT"));
    let bytes = save(&builder.finish().unwrap(), b"");
    assert_eq!(word(&bytes, END), 1 << 32);
    let index = tampered(&bytes, |bytes| {
        let at = sections(bytes).run_places;
        set_half(bytes, at, u32::MAX);
    });
    let last = Match {
        record: 1,
        start: 99,
    };
    assert!(matches_of_all(&index.unwrap()).concat().contains(&last));
}

/// Files that claim to be longer than they are, but do not contradict themselves. Each claim has
/// to give an error, not a panic or an abort.
#[test]
fn false_lengths() {
    let bytes = save(&small(false), b"some metadata");
    for (at, size) in [
        (METADATA, 1),
        (ROWS, 1),
        (RUNS, 8),
        (PLACES, 4),
        (RECORDS, 12),
    ] {
        // The last one looks right if only 32 bits of it are read.
        let claims = (10..64).map(|bit| 1 << bit);
        for claim in claims.chain([word(&bytes, at) + (1 << 32)]) {
            let result = tampered(&bytes, |bytes| {
                set(bytes, at, claim);
                let blocks = |at, size: u64, more| {
                    let len = word(bytes, at).wrapping_mul(size).wrapping_add(more);
                    len.wrapping_add(63) & !63
                };
                let rows = word(bytes, ROWS);
                let len = [
                    128 + 64,
                    blocks(METADATA, 1, 8),
                    blocks(RECORDS, 4, 0),
                    blocks(RECORDS, 8, 0),
                    blocks(RUNS, 4, 0),
                    blocks(RUNS, 4, 0),
                    (rows / fronts::ROWS as u64 + 1).wrapping_mul(64),
                    rows.div_ceil(places::ROWS as u64).wrapping_mul(64),
                    blocks(PLACES, 4, 0),
                ];
                set(bytes, LEN, len.into_iter().fold(0, u64::wrapping_add));
            });
            let whole = u128::from(claim) * size + bytes.len() as u128;
            match result {
                Err(ReadError::Damaged) => {}
                // The length of the whole has to fit 64 bits first.
                Err(ReadError::TooLarge) if whole >> 64 == 0 => {}
                _ => panic!("{claim} at {at}: {result:?}"),
            }
        }
    }
}

#[test]
fn other_files_and_versions() {
    let bytes = save(&small(false), b"");
    for (at, name) in [
        (0, "NotAnIndex"),
        (8, "Envelope(3)"),
        (12, "OtherKind(4)"),
        (16, "Version(3)"),
    ] {
        let mut other = bytes.clone();
        other[at] += 2;
        // It does not matter whether the rest is there, or damaged.
        for bytes in [&other[..], &other[..20]] {
            let error = FmIndex::read_from(bytes).unwrap_err();
            assert_eq!(format!("{error:?}"), name);
            assert!(error.source().is_none());
            assert!(!error.to_string().is_empty());
        }
    }
    // Each kind notices the other one, and says what it found.
    let error = Postings::read_from(&bytes[..]).unwrap_err();
    assert!(matches!(error, ReadError::OtherKind(2)));
    assert!(error.to_string().contains("an FM-index"));
    let mut bytes = Vec::new();
    let postings = PostingsBuilder::new(4).unwrap().finish().unwrap();
    postings.write_to(&mut bytes, b"").unwrap();
    let error = FmIndex::read_from(&bytes[..]).unwrap_err();
    assert!(matches!(error, ReadError::OtherKind(1)));
    assert!(error.to_string().contains("postings"));
}

#[test]
fn slow_and_failing_files() {
    let index = small(false);
    let bytes = save(&index, b"some metadata");
    let mut output = Slow::new(Vec::new(), usize::MAX);
    index.write_to(&mut output, b"some metadata").unwrap();
    assert!(output.inner == bytes && output.flushed);
    let (loaded, metadata) = FmIndex::read_from(Slow::new(&bytes[..], bytes.len())).unwrap();
    assert_eq!(metadata, b"some metadata");
    assert_eq!(matches_of_all(&loaded), matches_of_all(&index));

    for left in 0..bytes.len() {
        let error = FmIndex::read_from(Slow::new(&bytes[..], left)).unwrap_err();
        let ReadError::Io(error) = error else {
            panic!("{error:?}")
        };
        assert_eq!(error.kind(), ErrorKind::StorageFull);
    }
    // With as many bytes as there are, only `flush` fails.
    for left in 0..=bytes.len() {
        let mut output = Slow::new(Vec::new(), left);
        let error = index.write_to(&mut output, b"some metadata").unwrap_err();
        assert_eq!(error.kind(), ErrorKind::StorageFull);
        assert!(output.inner == bytes[..left]);
    }
}

#[test]
fn sections_longer_than_the_buffer() {
    // Records with one base each, so that every section with 4 or 8 bytes for each of them
    // fills the buffer.
    for records in [BUFFER / 4, BUFFER / 4 + 1] {
        let mut builder = FmIndexBuilder::new();
        for i in 0..records {
            builder.add(2 * i, &b"NACNGT"[i % 6..][..1]);
        }
        let index = builder.finish().unwrap();
        let loaded = reload(&index);
        for pattern in ["A", "C", "G", "T"] {
            assert!(loaded.find(pattern).eq(index.find(pattern)));
        }
    }
}

#[test]
fn full_lines() {
    // As many rows as fill the last line of one kind, and of both.
    let both = 5 * fronts::ROWS;
    assert_eq!(both, 2 * places::ROWS);
    let sequence = Rng(18).bases(2 * both, b"ACGT");
    for full in [fronts::ROWS, places::ROWS, both] {
        for rows in [full - 1, full, full + 1, 2 * full] {
            // One row is that of the empty suffix.
            let index = index_of((&sequence[..rows - 1]).into());
            assert_eq!(index.fronts.rows(), rows);
            assert_eq!(matches_of_all(&reload(&index)), matches_of_all(&index));
        }
    }
}

#[test]
fn several_in_a_row() {
    let mut file = Vec::new();
    small(true).write_to(&mut file, b"a").unwrap();
    let postings = PostingsBuilder::new(4).unwrap().finish().unwrap();
    postings.write_to(&mut file, b"bc").unwrap();
    index_of("N".into()).write_to(&mut file, b"").unwrap();
    let mut input = &file[..];
    let (index, metadata) = FmIndex::read_from(&mut input).unwrap();
    assert_eq!(metadata, b"a");
    assert_eq!(matches_of_all(&index), matches_of_all(&small(true)));
    assert_eq!(Postings::read_from(&mut input).unwrap().1, b"bc");
    let (index, metadata) = FmIndex::read_from(&mut input).unwrap();
    assert_eq!((index.find("A").len(), &metadata[..]), (0, &b""[..]));
    let end = FmIndex::read_from(&mut input);
    assert!(matches!(end, Err(ReadError::Damaged)));
}

#[test]
fn record_numbers_beyond_32_bits() {
    let mut bytes = save(&small(false), b"");
    let ids = sections(&bytes).ids;
    set(&mut bytes, ids + 16, 1 << 32);
    seal(&mut bytes);
    let result = FmIndex::read_from(&bytes[..]);
    if cfg!(target_pointer_width = "64") {
        let all = matches_of_all(&result.unwrap().0).concat();
        let last = all.iter().map(|found| found.record as u64).max();
        assert_eq!(last, Some(1 << 32));
    } else {
        assert!(matches!(result, Err(ReadError::TooLarge)));
    }
}
