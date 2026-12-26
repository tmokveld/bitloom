//! Files that are whole, damaged, and made up on purpose.
//!
//! `check` also saves, loads and looks up again whatever the other tests build.

use super::super::file::{BUFFER, Checksum, HEADER, ReadError};
use super::super::fill;
use super::super::lines::{Plan, Value};
use super::*;
use std::error::Error as _;
use std::io::{self, ErrorKind, Read, Write};

fn save(postings: &Postings, metadata: &[u8]) -> Vec<u8> {
    let mut bytes = Vec::new();
    postings.write_to(&mut bytes, metadata).unwrap();
    assert_eq!(bytes.len() % 64, 0);
    bytes
}

/// Save and load. The input goes on behind the postings.
pub(super) fn reload(postings: &Postings) -> Postings {
    let mut bytes = save(postings, b"what postings do not know");
    bytes.push(1);
    let mut input = &bytes[..];
    let (loaded, metadata) = Postings::read_from(&mut input).unwrap();
    assert_eq!(input, [1]);
    assert_eq!(metadata, b"what postings do not know");
    bytes.pop();
    assert!(save(&loaded, &metadata) == bytes);
    loaded
}

/// Look up every key of up to four bases in every way, and some that are too long.
fn hits_of_all(postings: &Postings) -> Vec<Vec<Hit>> {
    assert!(postings.k() <= 4);
    let mut keys: Vec<_> = (0..1 << (2 * postings.k())).collect();
    keys.extend((0..FEW as u64).map(|i| u64::MAX - i));
    let alone: Vec<Vec<_>> = keys
        .iter()
        .map(|&key| postings.lookup(key).collect())
        .collect();
    for size in [FEW, keys.len()] {
        for (keys, alone) in keys.chunks(size).zip(alone.chunks(size)) {
            postings.lookup_all(keys, |i, hits| assert!(hits.eq(alone[i].iter().copied())));
        }
    }
    alone
}

/// An index in which some lines have spilled, some keys have several seeds and some record
/// numbers are missing. `finish` takes `Narrow` for all keys as short as these.
fn small(wide: bool) -> Postings {
    let k = 4;
    // Twelve codes in a row share a home, the others are spread. Every third key occurs again.
    let codes = (64..76).chain((0..12).map(|i| 255 - 21 * i));
    let keys: Vec<_> = codes.map(|code| unscramble(code, 8)).collect();
    let add = || {
        let mut builder = PostingsBuilder::new(k).unwrap();
        for (i, &key) in keys.iter().enumerate() {
            builder.add(3 * (i / 8), i, key, STRANDS[i % 3]);
            for j in 0..i % 3 {
                builder.add(3 * (i / 8), 40 - i + j, key, STRANDS[i / 3 % 3]);
            }
        }
        builder
    };
    let postings = add().finish().unwrap();
    assert!(is_narrow(&postings));
    let seeds = add().seeds.sort(2 * k as u32);
    let mut keys = 0;
    seeds.for_each_key(|_| keys += 1);
    let (plan, extent) = Plan::for_keys::<Wide>(keys, &seeds, 2 * k as u32);
    let mut lists = Vec::new();
    let lines = Lines::Wide(fill(&plan, &extent, &seeds, &mut lists));
    let wider = Postings {
        plan,
        lines,
        lists,
        records: postings.records.clone(),
        len: postings.len,
    };
    let all = hits_of_all(&postings);
    assert_eq!(all, hits_of_all(&wider));
    assert_eq!(all.iter().flatten().count(), 48);
    let spilled = match (&postings.lines, &wider.lines) {
        (Lines::Narrow(narrow), Lines::Wide(wide)) => [
            narrow.iter().any(Line::spilled),
            wide.iter().any(Line::spilled),
        ],
        _ => unreachable!(),
    };
    assert_eq!(spilled, [true; 2]);
    if wide { wider } else { postings }
}

fn word(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(*bytes[at..].first_chunk().unwrap())
}

fn set(bytes: &mut [u8], at: usize, word: u64) {
    bytes[at..at + 8].copy_from_slice(&word.to_le_bytes());
}

/// Where the checksums are, as far as the length of the metadata allows.
fn seals(bytes: &[u8]) -> Vec<usize> {
    let metadata = u128::from(word(bytes, 32));
    let end = HEADER as u128 + 8 + (metadata + 8).next_multiple_of(64);
    let mut ends = vec![HEADER + 8];
    ends.extend(usize::try_from(end).ok().filter(|&end| end < bytes.len()));
    ends.push(bytes.len());
    ends.into_iter().map(|end| end - 8).collect()
}

/// Correct all checksums.
fn seal(bytes: &mut [u8]) {
    let seals = seals(bytes);
    seals.iter().for_each(|&at| set(bytes, at, 0));
    let sum = |at: usize| {
        let mut sum = Checksum::new();
        sum.add(&bytes[..at + 8]);
        sum.get()
    };
    let sums: Vec<_> = seals.iter().map(|&at| sum(at)).collect();
    for (at, sum) in seals.into_iter().zip(sums) {
        set(bytes, at, sum);
    }
}

/// If this fails, files that others have saved can no longer be read, or would give wrong hits.
/// Then raise `VERSION` and store the new bytes here.
#[test]
fn fixed_bytes() {
    for (k, seeds, len, words) in [fixed::NARROW, fixed::WIDE] {
        let seed = |&(record, start, key, strand)| (record, start, key, STRANDS[strand]);
        let seeds: Seeds = seeds.iter().map(seed).collect();
        let postings = check(k, &seeds, &[]);
        assert_eq!(is_narrow(&postings), k == 4);
        let mut bytes = vec![0; len];
        words
            .iter()
            .for_each(|&(at, word)| set(&mut bytes, at, word));
        let saved = save(&postings, b"k-mers");
        assert_eq!(saved.len(), len);
        for at in (0..len).step_by(8) {
            let same = word(&saved, at) == word(&bytes, at);
            assert!(same, "k {k}: the format has changed at byte {at}");
        }
        let (loaded, metadata) = Postings::read_from(&bytes[..]).unwrap();
        assert_eq!(metadata, b"k-mers");
        for &(.., key, _) in &seeds {
            let wanted = seeds.iter().filter(|seed| seed.2 == key);
            let wanted = wanted.map(|&(record, start, _, strand)| Hit {
                record,
                start,
                strand,
            });
            assert!(loaded.lookup(key).eq(wanted));
        }
    }
}

#[test]
fn every_flip_and_every_cut() {
    for wide in [false, true] {
        let mut bytes = save(&small(wide), b"some metadata");
        for len in 0..bytes.len() {
            let result = Postings::read_from(&bytes[..len]);
            assert!(matches!(result, Err(ReadError::Damaged)), "{len} bytes");
        }
        for bit in 0..8 * bytes.len() {
            bytes[bit / 8] ^= 1 << (bit % 8);
            assert!(Postings::read_from(&bytes[..]).is_err(), "bit {bit}");
            bytes[bit / 8] ^= 1 << (bit % 8);
        }
        assert!(Postings::read_from(&bytes[..]).is_ok());
    }
}

#[test]
fn every_byte_with_right_checksums() {
    for wide in [false, true] {
        let bytes = save(&small(wide), b"some metadata");
        let mut again = bytes.clone();
        seal(&mut again);
        assert!(again == bytes);
        let (mut taken, mut refused) = (0, 0);
        for at in 0..bytes.len() {
            let old = bytes[at];
            let flips = (0..8).map(|bit| old ^ 1 << bit);
            for new in flips.chain([0, 1, 255, old.wrapping_add(1), old.wrapping_sub(1)]) {
                again.copy_from_slice(&bytes);
                again[at] = new;
                seal(&mut again);
                match Postings::read_from(&again[..]) {
                    Ok((postings, _)) => {
                        // Only the lengths of k up to 4 can be looked up completely.
                        if postings.k() <= 4 {
                            hits_of_all(&postings);
                        }
                        taken += 1;
                    }
                    Err(_) => refused += 1,
                }
            }
        }
        assert!(taken > 1_000 && refused > 1_000, "{taken} {refused}");
    }
}

/// Read a file after a change with right checksums, and look up everything if that works.
fn tampered(bytes: &[u8], change: impl Fn(&mut Vec<u8>)) -> Result<Postings, ReadError> {
    let mut bytes = bytes.to_vec();
    change(&mut bytes);
    seal(&mut bytes);
    let (postings, _) = Postings::read_from(&bytes[..])?;
    hits_of_all(&postings);
    Ok(postings)
}

/// Where the header has its numbers.
const LEN: usize = 24;
const METADATA: usize = 32;
const K: usize = 64;
const SEEDS: usize = 72;
const HOMES: usize = 80;
const PLACES: usize = 88;
const RECORDS: usize = 96;
const WORDS: usize = 104;
const LINES: usize = 112;

/// Where the sections begin: begins, numbers, lists and lines.
fn sections(bytes: &[u8]) -> [usize; 4] {
    let blocks = |len: u64| len.next_multiple_of(64) as usize;
    let begins = 128 + blocks(word(bytes, METADATA) + 8);
    let ids = begins + blocks(4 * word(bytes, RECORDS));
    let lists = ids + blocks(8 * word(bytes, RECORDS));
    let lines = lists + blocks(8 * word(bytes, WORDS));
    assert_eq!(lines + blocks(64 * word(bytes, LINES)) + 64, bytes.len());
    [begins, ids, lists, lines]
}

/// One file for every rule, which breaks no other if that is possible.
#[test]
fn files_made_up_on_purpose() {
    for wide in [false, true] {
        let bytes = save(&small(wide), b"some metadata");
        let [begins, ids, lists, lines] = sections(&bytes);
        let refused = |what: &str, change: &dyn Fn(&mut Vec<u8>)| {
            let result = tampered(&bytes, change);
            let damaged = matches!(result, Err(ReadError::Damaged));
            assert!(damaged, "{what}, wide {wide}: {result:?}");
        };
        let add = |at: usize, n: u64| {
            move |bytes: &mut Vec<u8>| {
                let old = word(bytes, at);
                set(bytes, at, old.wrapping_add(n));
            }
        };
        let count = |at: usize| word(&bytes, at);
        assert!(tampered(&bytes, |_| ()).is_ok());

        // The header.
        refused("k is 0", &add(K, 0u64.wrapping_sub(4)));
        refused("k is 33", &add(K, 29));
        refused("another number of slots", &add(K, 1 << 32));
        refused("a seed more", &add(SEEDS, 1));
        refused("a seed less", &add(SEEDS, u64::MAX));
        refused("no homes", &|bytes| set(bytes, HOMES, 0));
        refused("more homes than lines", &|bytes| {
            set(bytes, HOMES, count(LINES) + 1);
        });
        refused("a place less", &add(PLACES, u64::MAX));
        refused("more than 2^32 places", &|bytes| {
            set(bytes, PLACES, (1 << 32) + 1);
        });
        refused("another length", &add(LEN, 64));
        refused("metadata elsewhere", &add(16, 64 << 32));
        refused("a reserved byte", &add(40, 1));
        // Zeros behind the metadata, the records, the lists and the lines.
        assert!(count(WORDS) % 8 != 0);
        for at in [144, begins + 56, ids + 56, lines - 8, bytes.len() - 16] {
            refused("bytes behind a section", &add(at, 1 << 60));
        }

        // Records: three, numbers 0, 3 and 6.
        assert_eq!(count(RECORDS), 3);
        let begin = |bytes: &[u8], i: usize| word(bytes, begins + 4 * i) & low(32);
        refused("the first record begins at 1", &add(begins, 1));
        refused("a record begins with the one before", &|bytes| {
            let gap = begin(bytes, 2) - begin(bytes, 1);
            add(begins + 8, gap.wrapping_neg())(bytes);
        });
        refused("the last record begins at the end", &|bytes| {
            let gap = count(PLACES) - begin(bytes, 2);
            add(begins + 8, gap)(bytes);
        });
        refused("two records with a number", &add(ids + 8, 3));
        refused("numbers go back", &add(ids + 8, 4));

        // Lists. The first word is the number of seeds in the first one.
        let last = lists + 8 * (count(WORDS) as usize - 1);
        refused("a list of one more", &add(lists, 1));
        refused("a list of one less", &add(lists, u64::MAX));
        refused("a list without an end", &|bytes| {
            set(bytes, lists, u64::MAX)
        });
        refused("a list with 2^32 more", &add(lists, 1 << 32));
        let mut last_list = lists;
        while last_list + 8 * (word(&bytes, last_list) as usize + 1) <= last {
            last_list += 8 * (word(&bytes, last_list) as usize + 1);
        }
        refused("a list behind the end", &|bytes| {
            add(last_list, 1)(bytes);
            add(SEEDS, 1)(bytes);
        });
        // The words before it are sound, so only its length can be noticed.
        refused("the longest list", &|bytes| {
            set(bytes, last_list, u64::MAX);
        });
        for at in [lists + 8, last] {
            refused("a place behind the end", &|bytes| {
                set(bytes, at, count(PLACES) << 2);
            });
            refused("a place of 33 bits", &add(at, 1 << 34));
            refused("a strand that is none", &|bytes| {
                let old = word(bytes, at);
                set(bytes, at, old | 3);
            });
        }

        // Lines. Find the slots with a list, one with a place, and one that is empty.
        let slots = count(LINES) as usize * if wide { 5 } else { 8 };
        let kind = |i: usize| {
            if wide {
                let state = word(&bytes, lines + i / 5 * 64 + 56) >> 32;
                (state >> (16 + i % 5) & 1 != 0).then_some(state >> (2 * (i % 5)) & 3)
            } else {
                let slot = word(&bytes, lines + 8 * i);
                (slot >> 35 != 0).then_some(slot >> 32 & 3)
            }
        };
        let value = |i: usize| {
            if wide {
                lines + i / 5 * 64 + 40 + i % 5 * 4
            } else {
                lines + 8 * i
            }
        };
        let of_kind = |list: bool| {
            let is = move |&i: &usize| kind(i).is_some_and(|kind| (kind == 3) == list);
            (0..slots).filter(is).collect::<Vec<_>>()
        };
        let (listed, single) = (of_kind(true), of_kind(false));
        let empty = (0..slots).find(|&i| kind(i).is_none()).unwrap();
        for &i in &single {
            refused("a single place behind the end", &|bytes| {
                let old = word(bytes, value(i)) & low(32);
                add(value(i), count(PLACES) - old)(bytes);
            });
        }
        for &i in &listed {
            refused("a list that begins elsewhere", &add(value(i), 1));
        }
        refused("two slots with one list", &|bytes| {
            let gap = (word(bytes, value(listed[1])) - word(bytes, value(listed[0]))) & low(32);
            add(value(listed[1]), gap.wrapping_neg())(bytes);
        });
        refused("a list without a slot", &|bytes| {
            // The slot of the last list gets a place instead, and the seeds still add up.
            let i = *listed.last().unwrap();
            let old = word(bytes, value(i)) & low(32);
            add(value(i), old.wrapping_neg())(bytes);
            let kind = if wide {
                lines + i / 5 * 64 + 56
            } else {
                value(i)
            };
            let shift = if wide { 32 + 2 * (i % 5) } else { 32 };
            let old = word(bytes, kind);
            set(bytes, kind, old & !(3 << shift));
            add(SEEDS, 1)(bytes);
        });
        let end = lines + 64 * (count(LINES) as usize - 1);
        refused("the last line has spilled", &|bytes| {
            let (at, bit) = if wide { (56, 63) } else { (56, 34) };
            let old = word(bytes, end + at);
            set(bytes, end + at, old | 1 << bit);
        });
        refused("an empty slot with a value", &add(value(empty), 1));
        if wide {
            refused("an empty slot with a code", &|bytes| {
                set(bytes, lines + empty / 5 * 64 + empty % 5 * 8, 1);
            });
            refused("an empty slot with a strand", &|bytes| {
                add(lines + empty / 5 * 64 + 56, 1 << (32 + 2 * (empty % 5)))(bytes);
            });
            for bit in (32 + 10..32 + 16).chain(32 + 21..63) {
                refused("a bit without a meaning", &add(end + 56, 1 << bit));
            }
        } else {
            for i in 0..7 {
                refused("a bit without a meaning", &add(end + 8 * i, 1 << 34));
            }
            // One home for keys of 16 bases leaves 32 bits, and for 32 bases no shift is left.
            for k in [16, 32] {
                refused("more bits than a slot has", &|bytes| {
                    set(bytes, K, 8 << 32 | k);
                    set(bytes, HOMES, 1);
                });
            }
        }
    }
}

/// Files that claim to be longer than they are, but do not contradict themselves. Each claim has
/// to give an error, not a panic or an abort.
#[test]
fn false_lengths() {
    for wide in [false, true] {
        let bytes = save(&small(wide), b"some metadata");
        for (at, size) in [
            (METADATA, 1),
            (SEEDS, 0),
            (RECORDS, 12),
            (WORDS, 8),
            (LINES, 64),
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
                    let len = [
                        128 + 64,
                        blocks(METADATA, 1, 8),
                        blocks(RECORDS, 4, 0),
                        blocks(RECORDS, 8, 0),
                        blocks(WORDS, 8, 0),
                        blocks(LINES, 64, 0),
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
}

/// `finish` writes neither, so a file with one is refused, even if lookups could cope with it.
#[test]
fn lists_with_less_than_two_seeds() {
    for count in [2, 1, 0] {
        let mut builder = PostingsBuilder::new(4).unwrap();
        builder.add(0, 0, 7, Strand::Forward);
        let postings = builder.finish().unwrap();
        let mut builder = PostingsBuilder::new(4).unwrap();
        builder.add(0, 0, 7, Strand::Forward);
        let (plan, extent) = Plan::for_keys::<Narrow>(1, &builder.seeds.sort(8), 8);
        let mut writer = plan.writer::<Narrow>(&extent);
        writer.put(scramble(7, 8), Value::list(0));
        let mut lists = vec![count];
        lists.resize(1 + count as usize, 0);
        let postings = Postings {
            lines: Lines::Narrow(writer.finish()),
            lists,
            len: count as usize,
            ..postings
        };
        assert_eq!(postings.lookup(7).len(), count as usize);
        let result = Postings::read_from(&save(&postings, b"")[..]);
        assert_eq!(result.is_ok(), count == 2, "{count} seeds");
    }
}

#[test]
fn no_records_with_places() {
    let bytes = save(&PostingsBuilder::new(4).unwrap().finish().unwrap(), b"");
    assert_eq!(tampered(&bytes, |_| ()).unwrap().len(), 0);
    let result = tampered(&bytes, |bytes| set(bytes, PLACES, 1));
    assert!(matches!(result, Err(ReadError::Damaged)));
}

#[test]
fn other_files_and_versions() {
    let bytes = save(&small(false), b"");
    for (at, name) in [
        (0, "NotPostings"),
        (8, "Envelope(3)"),
        (12, "NotPostings"),
        (16, "Version(3)"),
    ] {
        let mut other = bytes.clone();
        other[at] += 2;
        // It does not matter whether the rest is there, or damaged.
        for bytes in [&other[..], &other[..20]] {
            let error = Postings::read_from(bytes).unwrap_err();
            assert_eq!(format!("{error:?}"), name);
            assert!(error.source().is_none());
            assert!(!error.to_string().is_empty());
        }
    }
    // What the kind means depends on the envelope, and the version on the kind.
    let mut other = bytes.clone();
    for (at, name) in [(16, "Version(3)"), (12, "NotPostings"), (8, "Envelope(3)")] {
        other[at] += 2;
        let error = Postings::read_from(&other[..]).unwrap_err();
        assert_eq!(format!("{error:?}"), name);
    }
    let error = Postings::read_from(&b">chr1\nACGT\n"[..]).unwrap_err();
    assert!(matches!(error, ReadError::NotPostings));
    let error = Postings::read_from(&b""[..]).unwrap_err();
    assert_eq!(error.to_string(), "the postings are damaged or incomplete");
}

/// Takes and gives one byte at a time and is interrupted before every second one. After `left`
/// bytes it fails.
struct Slow<T> {
    inner: T,
    left: usize,
    ready: bool,
    flushed: bool,
}

impl<T> Slow<T> {
    fn new(inner: T, left: usize) -> Self {
        Self {
            inner,
            left,
            ready: false,
            flushed: false,
        }
    }

    fn turn(&mut self) -> io::Result<()> {
        self.ready = !self.ready;
        if !self.ready {
            return Err(ErrorKind::Interrupted.into());
        }
        self.left = self.left.checked_sub(1).ok_or(ErrorKind::StorageFull)?;
        Ok(())
    }
}

impl Read for Slow<&[u8]> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        self.turn()?;
        let len = buffer.len().min(1);
        self.inner.read(&mut buffer[..len])
    }
}

impl Write for Slow<Vec<u8>> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.turn()?;
        self.inner.write(&bytes[..bytes.len().min(1)])
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flushed = true;
        self.left.checked_sub(1).ok_or(ErrorKind::StorageFull)?;
        Ok(())
    }
}

#[test]
fn slow_and_failing_files() {
    for wide in [false, true] {
        let postings = small(wide);
        let bytes = save(&postings, b"some metadata");
        let mut output = Slow::new(Vec::new(), usize::MAX);
        postings.write_to(&mut output, b"some metadata").unwrap();
        assert!(output.inner == bytes && output.flushed);
        let (loaded, metadata) = Postings::read_from(Slow::new(&bytes[..], bytes.len())).unwrap();
        assert_eq!(metadata, b"some metadata");
        assert_eq!(hits_of_all(&loaded), hits_of_all(&postings));

        for left in 0..bytes.len() {
            let error = Postings::read_from(Slow::new(&bytes[..], left)).unwrap_err();
            let source = error.source().unwrap().to_string();
            assert!(error.to_string().ends_with(&source));
            let ReadError::Io(error) = error else {
                panic!("{error:?}")
            };
            assert_eq!(error.kind(), ErrorKind::StorageFull);
        }
        // With as many bytes as there are, only `flush` fails.
        for left in 0..=bytes.len() {
            let mut output = Slow::new(Vec::new(), left);
            let error = postings
                .write_to(&mut output, b"some metadata")
                .unwrap_err();
            assert_eq!(error.kind(), ErrorKind::StorageFull);
            assert!(output.inner == bytes[..left]);
        }
    }
}

#[test]
fn sections_of_any_length() {
    // The last bytes of the metadata and the checksum can need a block more.
    let postings = small(false);
    let near = |len: usize| len.saturating_sub(65)..len + 66;
    for len in near(0)
        .chain(near(BUFFER))
        .chain([2 * BUFFER, 3 * BUFFER - 8])
    {
        let metadata: Vec<_> = (0..len).map(|i| (i % 251) as u8).collect();
        let bytes = save(&postings, &metadata);
        let (loaded, read) = Postings::read_from(&bytes[..]).unwrap();
        assert!(read == metadata, "{len} bytes");
        assert_eq!(loaded.len(), postings.len());
    }
    // Records with one seed each, so that their begins and numbers fill the buffer.
    for records in [BUFFER / 8, BUFFER / 4]
        .into_iter()
        .flat_map(|n| n - 1..=n + 1)
    {
        let seeds = (0..records).map(|i| (2 * i, i % 3, i as u64 % 9, Strand::Forward));
        check(4, &seeds.collect(), &[9, 255]);
    }
}

#[test]
fn several_in_a_row() {
    let empty = PostingsBuilder::new(32).unwrap().finish().unwrap();
    let mut file = Vec::new();
    for (postings, name) in [(&small(true), "a"), (&empty, "bc"), (&small(false), "")] {
        postings.write_to(&mut file, name.as_bytes()).unwrap();
    }
    let mut input = &file[..];
    for (name, len) in [("a", 48), ("bc", 0), ("", 48)] {
        let (postings, metadata) = Postings::read_from(&mut input).unwrap();
        assert_eq!((&metadata[..], postings.len()), (name.as_bytes(), len));
    }
    let end = Postings::read_from(&mut input);
    assert!(matches!(end, Err(ReadError::Damaged)));
}

#[test]
fn record_numbers_beyond_32_bits() {
    let mut bytes = save(&small(false), b"");
    let ids = sections(&bytes)[1];
    set(&mut bytes, ids + 16, 1 << 32);
    seal(&mut bytes);
    let result = Postings::read_from(&bytes[..]);
    if cfg!(target_pointer_width = "64") {
        let (postings, _) = result.unwrap();
        let records: Vec<_> = hits_of_all(&postings)
            .concat()
            .iter()
            .map(|hit| hit.record as u64)
            .collect();
        assert_eq!(records.iter().max(), Some(&(1 << 32)));
    } else {
        assert!(matches!(result, Err(ReadError::TooLarge)));
    }
}
