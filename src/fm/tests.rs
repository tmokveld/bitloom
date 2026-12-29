//! Matches against a plain scan of each record, which knows nothing of rows.

use super::{CHUNK, Error, FmIndex, FmIndexBuilder, MANY, Match, Matches, fronts, places};
use crate::dna::{PackedDna, Record};
use crate::hash::mix64;
use std::collections::BTreeSet;

mod file;
mod fixed;

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        (mix64(self.0) % n as u64) as usize
    }

    fn bases(&mut self, len: usize, of: &[u8]) -> Vec<u8> {
        (0..len).map(|_| of[self.below(of.len())]).collect()
    }
}

fn is_base(byte: u8) -> bool {
    b"ACGTacgt".contains(&byte)
}

fn reverse_complement(pattern: &[u8]) -> Vec<u8> {
    let complement = |&base: &u8| match base {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        other => other,
    };
    pattern.iter().rev().map(complement).collect()
}

/// Records with their numbers, and their text from each start for the order of matches.
struct Reference {
    records: Vec<(usize, Vec<u8>)>,
    /// The runs of all records in upper case with a zero between them, and the place in it
    /// of each start.
    text: Vec<u8>,
    at: Vec<Vec<usize>>,
}

impl Reference {
    fn new(records: Vec<(usize, Vec<u8>)>) -> Self {
        let (mut text, mut at) = (Vec::new(), Vec::new());
        for (_, record) in &records {
            if text.last().is_some_and(|&last| last != 0) {
                text.push(0);
            }
            let mut starts = Vec::new();
            for &byte in record {
                starts.push(text.len());
                if is_base(byte) {
                    text.push(byte.to_ascii_uppercase());
                } else if text.last().is_some_and(|&last| last != 0) {
                    text.push(0);
                }
            }
            at.push(starts);
        }
        if text.last() == Some(&0) {
            text.pop();
        }
        Self { records, text, at }
    }

    fn matches(&self, pattern: &[u8]) -> Vec<Match> {
        if pattern.is_empty() || !pattern.iter().all(|&byte| is_base(byte)) {
            return Vec::new();
        }
        let mut found = Vec::new();
        for ((number, record), at) in self.records.iter().zip(&self.at) {
            for (start, window) in record.windows(pattern.len()).enumerate() {
                if window.eq_ignore_ascii_case(pattern) {
                    let record = *number;
                    found.push((&self.text[at[start]..], Match { record, start }));
                }
            }
        }
        found.sort();
        found.into_iter().map(|(_, place)| place).collect()
    }

    fn index(&self) -> FmIndex {
        let mut builder = FmIndexBuilder::new();
        for (number, record) in &self.records {
            builder.add(*number, record);
        }
        builder.finish().unwrap()
    }
}

/// Every way to search for `patterns`, then the same in an index that was saved and loaded.
fn check(reference: &Reference, index: &FmIndex, patterns: &[Vec<u8>]) {
    check_one(reference, index, patterns);
    check_one(reference, &file::reload(index), patterns);
}

fn check_one(reference: &Reference, index: &FmIndex, patterns: &[Vec<u8>]) {
    let expected: Vec<_> = patterns.iter().map(|p| reference.matches(p)).collect();
    let reversed: Vec<_> = patterns
        .iter()
        .map(|pattern| {
            let other = reverse_complement(pattern);
            let same = other.eq_ignore_ascii_case(pattern);
            let clean = pattern.iter().all(|&byte| is_base(byte));
            (!same || !clean).then(|| reference.matches(&other))
        })
        .collect();
    let same = |matches: Matches<'_>, expected: &[Match], what: &str, i: usize| {
        let pattern = String::from_utf8_lossy(&patterns[i]);
        assert_eq!(matches.len(), expected.len(), "{what}: {pattern}");
        assert!(matches.eq(expected.iter().copied()), "{what}: {pattern}");
    };
    let both = |matches: Option<Matches<'_>>, i: usize, what: &str| {
        assert_eq!(matches.is_some(), reversed[i].is_some(), "{what}: {i}");
        if let (Some(matches), Some(expected)) = (matches, &reversed[i]) {
            same(matches, expected, what, i);
        }
    };
    let packed: Vec<_> = patterns.iter().map(|p| PackedDna::encode(p)).collect();
    for (i, pattern) in patterns.iter().enumerate() {
        same(index.find(pattern), &expected[i], "find", i);
        same(index.find(&packed[i]), &expected[i], "find, packed", i);
        let (forward, reverse) = index.find_both(pattern);
        same(forward, &expected[i], "find_both", i);
        both(reverse, i, "find_both");
    }
    let (mut calls, mut all) = (0, Vec::new());
    index.find_all(patterns, |i, matches| {
        assert_eq!(i, calls);
        calls += 1;
        assert_eq!(matches.len(), expected[i].len());
        all.push(matches);
    });
    assert_eq!(calls, patterns.len());
    let mut places = vec![Vec::new(); patterns.len()];
    let mut last = 0;
    index.locate_all(&all, |i, place| {
        assert!(last <= i);
        last = i;
        places[i].push(place);
    });
    assert_eq!(places, expected);
    let mut calls = 0;
    index.find_all_both(&packed, |i, forward, reverse| {
        assert_eq!(i, calls);
        calls += 1;
        same(forward, &expected[i], "find_all_both", i);
        both(reverse, i, "find_all_both");
    });
    assert_eq!(calls, patterns.len());
}

/// Patterns from the records with a change here and there, some across breaks and records,
/// their reverse complements, and all short ones.
fn patterns(rng: &mut Rng, records: &[(usize, Vec<u8>)], count: usize, max: usize) -> Vec<Vec<u8>> {
    let mut patterns = vec![Vec::new(), b"N".to_vec(), b"ACNGT".to_vec()];
    for len in 1..=3 {
        for code in 0..4usize.pow(len) {
            patterns.push((0..len).map(|i| b"ACGT"[code >> (2 * i) & 3]).collect());
        }
    }
    let joined: Vec<u8> = records.iter().flat_map(|record| record.1.clone()).collect();
    let bases: Vec<u8> = joined.iter().copied().filter(|&b| is_base(b)).collect();
    for i in 0..count {
        let from = [&joined, &bases][i % 2];
        if from.is_empty() {
            break;
        }
        let start = rng.below(from.len());
        let end = (start + 1 + rng.below(max)).min(from.len());
        let mut pattern = from[start..end].to_vec();
        match rng.below(6) {
            0 => {
                let at = rng.below(pattern.len());
                pattern[at] = b"ACGTN"[rng.below(5)];
            }
            1 => pattern = reverse_complement(&pattern),
            2 => pattern.extend(reverse_complement(&pattern)),
            _ => {}
        }
        patterns.push(pattern);
    }
    patterns
}

#[test]
fn all_short_records() {
    // Two records of up to four letters, one of them no base.
    let mut texts = vec![Vec::new()];
    for len in 1..=4u32 {
        for code in 0..3usize.pow(len) {
            let letter = |i| b"ACN"[code / 3usize.pow(i) % 3];
            texts.push((0..len).map(letter).collect::<Vec<_>>());
        }
    }
    let mut patterns = vec![Vec::new()];
    for len in 1..=5u32 {
        for code in 0..1usize << len {
            patterns.push((0..len).map(|i| b"AC"[code >> i & 1]).collect());
        }
    }
    for first in &texts {
        for second in texts.iter().step_by(3) {
            let reference = Reference::new(vec![(0, first.clone()), (1, second.clone())]);
            let index = file::reload(&reference.index());
            for pattern in &patterns {
                let expected = reference.matches(pattern);
                assert!(index.find(pattern).eq(expected), "{first:?} {second:?}");
            }
        }
    }
}

#[test]
fn random_records() {
    let mut rng = Rng(5);
    for round in 0..150 {
        let letters = &b"ACGTacgt"[..1 + rng.below(8)];
        let breaks = [0, 2, 10, 100][rng.below(4)];
        let longest = if round % 10 == 0 { 1_500 } else { 80 };
        let mut number = rng.below(3);
        let mut records = Vec::new();
        for _ in 0..rng.below(7) {
            let len = rng.below(longest);
            let mut record = rng.bases(len, letters);
            for byte in &mut record {
                if rng.below(200) < breaks {
                    *byte = b"N-\0\xff"[rng.below(4)];
                }
            }
            if rng.below(4) == 0 && !records.is_empty() {
                // The same once more, so that rows next to each other stay so for long.
                let (_, other): &(_, Vec<u8>) = &records[rng.below(records.len())];
                record = other.clone();
            }
            records.push((number, record));
            number += 1 + rng.below(3);
        }
        let patterns = patterns(&mut rng, &records, 60, 100);
        let reference = Reference::new(records);
        let index = reference.index();
        check(&reference, &index, &patterns);
    }
}

#[test]
fn around_the_ends_of_lines() {
    let mut rng = Rng(6);
    let mut lens = BTreeSet::new();
    for size in [64, fronts::ROWS, places::ROWS, places::STEP as usize, CHUNK] {
        for near in [size, 2 * size] {
            // One more or less for the row of the empty suffix, in one or two runs.
            lens.extend(near - 3..=near + 2);
        }
    }
    for (i, len) in lens.into_iter().enumerate() {
        let mut record = rng.bases(len, &b"ACGT"[..1 + i % 4]);
        if i % 2 == 0 {
            let at = rng.below(len);
            record[at] = b'N';
        }
        let records = vec![(0, record)];
        let patterns = patterns(&mut rng, &records, 20, 12);
        let reference = Reference::new(records);
        check(&reference, &reference.index(), &patterns);
    }
}

#[test]
fn one_letter_and_regular_records() {
    for period in [1, 2, 3, 31, 32, 33, 171] {
        let unit = Rng(period as u64).bases(period, b"ACGT");
        let record: Vec<_> = unit.iter().copied().cycle().take(1_200).collect();
        let patterns: Vec<_> = [1, 2, 31, 32, 33, 64, 65, 1_199, 1_200]
            .into_iter()
            .map(|len| record[..len].to_vec())
            .chain([[&record[..], b"A"].concat()])
            .collect();
        let copies = vec![(0, record.clone()), (1, record.clone()), (2, record)];
        let reference = Reference::new(copies);
        check(&reference, &reference.index(), &patterns);
    }
}

#[test]
fn patterns_of_every_length() {
    let mut rng = Rng(7);
    let record = rng.bases(700, b"ACGT");
    let reference = Reference::new(vec![(4, record.clone())]);
    let index = reference.index();
    let mut patterns = Vec::new();
    for len in 1..=130 {
        let start = rng.below(record.len() - len);
        let pattern = record[start..start + len].to_vec();
        // A change anywhere must be noticed, also at the ends.
        for at in [0, len / 2, rng.below(len), len - 1] {
            for letter in *b"ACGTN" {
                let mut pattern = pattern.clone();
                pattern[at] = letter;
                patterns.push(pattern);
            }
        }
        // Both strands of this one are the same, and of the next one all but one base.
        let mut twice = [&pattern[..], &reverse_complement(&pattern)].concat();
        patterns.push(twice.clone());
        let at = rng.below(twice.len());
        twice[at] = if twice[at] == b'A' { b'C' } else { b'A' };
        patterns.push(twice);
        patterns.push(pattern);
    }
    check(&reference, &index, &patterns);
}

#[test]
fn records_without_bases() {
    let nothing: [&[&[u8]]; 4] = [&[], &[b""], &[b"NNN", b"", b"-"], &[b"N"]];
    for records in nothing {
        let records = records.iter().map(|record| record.to_vec()).enumerate();
        let reference = Reference::new(records.collect());
        let index = reference.index();
        let patterns = [&b""[..], b"A", b"C", b"T", b"N", b"ACGT"].map(<[u8]>::to_vec);
        check(&reference, &index, &patterns);
    }
    // Some of them between others.
    let records = [&b""[..], b"NN", b"NACGN", b"", b"N", b"ACG", b"NN"];
    let records = records.into_iter().map(<[u8]>::to_vec).enumerate();
    let reference = Reference::new(records.collect());
    let index = reference.index();
    let matches = |record, start| Match { record, start };
    let places: BTreeSet<_> = index.find("ACG").collect();
    assert_eq!(places, BTreeSet::from([matches(2, 1), matches(5, 0)]));
}

#[test]
fn a_base_and_a_break_in_turn() {
    let bases = Rng(8).bases(2 * places::ROWS, b"ACGT");
    let record: Vec<_> = bases.iter().flat_map(|&base| [base, b'N']).collect();
    let reads = bases.iter().map(|&base| vec![base]).enumerate().collect();
    for records in [vec![(0, record)], reads] {
        let reference = Reference::new(records);
        let patterns = ["A", "C", "G", "T", "AC", "TT"].map(|p| p.as_bytes().to_vec());
        check(&reference, &reference.index(), &patterns);
    }
}

#[test]
fn packed_and_trusted_records() {
    let mut rng = Rng(9);
    for len in [0, 1, 5, 300, CHUNK, CHUNK + 1, 2 * CHUNK + 7] {
        let mut text = rng.bases(len, b"ACGTacgt");
        let expected = Reference::new(vec![(0, text.clone())]).index();
        let trusted = index_of(Record::Trusted(&text));
        for _ in 0..len / 100 {
            text[rng.below(len)] = b'N';
        }
        let broken = Reference::new(vec![(0, text.clone())]).index();
        let packed = PackedDna::encode(&text);
        // A view that does not begin with a byte.
        let shifted = PackedDna::encode(&[b"N", &text[..], b"A"].concat());
        let shifted = index_of(shifted.view().slice(1..len + 1).unwrap().into());
        for pattern in ["A", "CG", "GAT", "TTAC"] {
            assert!(trusted.find(pattern).eq(expected.find(pattern)));
            assert!(
                index_of((&packed).into())
                    .find(pattern)
                    .eq(broken.find(pattern))
            );
            assert!(shifted.find(pattern).eq(broken.find(pattern)));
        }
    }
    // What is no base after all is some base, and nothing goes wrong.
    let index = index_of(Record::Trusted(b"NN?"));
    let count = |pattern: &str| index.find(pattern).len();
    assert_eq!(count("A") + count("C") + count("G") + count("T"), 3);
    // Patterns are read as records are.
    assert_eq!(index.find(Record::Trusted(b"?N")).len(), 2);
    for pattern in [&b"N"[..], b"-------", b"\xff\0"] {
        index.find(Record::Trusted(pattern)).for_each(drop);
        index.find_both(Record::Trusted(pattern)).0.for_each(drop);
    }
}

fn index_of(record: Record<'_>) -> FmIndex {
    let mut builder = FmIndexBuilder::default();
    builder.add(0, record);
    builder.finish().unwrap()
}

#[test]
fn blocks_of_patterns() {
    let record = Rng(10).bases(5_000, b"ACGT");
    let reference = Reference::new(vec![(0, record.clone())]);
    let index = reference.index();
    for count in [
        0,
        1,
        MANY / 2,
        MANY / 2 + 1,
        MANY - 1,
        MANY,
        MANY + 1,
        3 * MANY,
    ] {
        // Some end early, and lengths and numbers of matches differ within a block.
        let pattern = |i: usize| match i % 5 {
            0 => vec![b'A'; i % 9],
            1 => record[7 * i..][..1 + i % 70].to_vec(),
            2 => record[i..][..2].to_vec(),
            3 => b"ACGT".to_vec(),
            _ => reverse_complement(&record[3 * i..][..20]),
        };
        let patterns: Vec<_> = (0..count).map(pattern).collect();
        check(&reference, &index, &patterns);
    }
    // An iterator that goes on after its end.
    let mut calls = 0;
    let patterns = std::iter::from_fn(|| {
        calls += 1;
        (calls != 3).then_some("A")
    });
    let mut visited = 0;
    index.find_all(patterns, |_, _| visited += 1);
    assert_eq!(visited, 2);
}

#[test]
fn matches_are_an_iterator() {
    let record = Rng(11).bases(3_000, b"ACGT");
    let index = index_of((&record).into());
    let all: Vec<_> = index.find("A").collect();
    assert!(all.len() > 4 * MANY);
    let mut matches = index.find("A");
    assert_eq!(matches.clone().count(), all.len());
    assert_eq!(matches.next(), Some(all[0]));
    assert_eq!(matches.nth(2), Some(all[3]));
    assert_eq!(matches.size_hint(), (all.len() - 4, Some(all.len() - 4)));
    assert_eq!(
        format!("{matches:?}"),
        format!("Matches {{ len: {}, .. }}", all.len() - 4)
    );
    // Only what is left of them, over several blocks, and none between others.
    let some = [matches.clone(), index.find("NA"), index.find("CG"), matches];
    let mut places = vec![Vec::new(); 4];
    index.locate_all(&some, |i, place| places[i].push(place));
    assert_eq!(places[0], all[4..]);
    assert!(places[1].is_empty());
    assert!(index.find("CG").eq(places[2].iter().copied()));
    assert_eq!(places[3], places[0]);
    let mut matches = index.find("A");
    assert_eq!(matches.nth(all.len()), None);
    assert_eq!((matches.next(), matches.len()), (None, 0));
}

#[test]
fn tagged_matches_keep_pattern_numbers_and_strands() {
    let index = index_of(b"AAAC".into());
    let mut kept = Vec::new();
    index.find_all([b"A", b"C"], |i, matches| {
        if matches.len() == 1 {
            kept.push((i, matches));
        }
    });
    let mut found = Vec::new();
    index.locate_tagged(&kept, |i, place| found.push((i, place.start)));
    assert_eq!(found, [(1, 3)]);

    // Cross batch boundaries with a partially consumed set and a repeated tag.
    let text = vec![b'A'; 2 * MANY + 1];
    let index = index_of((&text).into());
    let mut rest = index.find("A");
    rest.next();
    let sets = [
        (("read", true), rest),
        (("absent", false), index.find("C")),
        (("read", false), index.find("AA")),
        (("read", true), index.find("AAA")),
    ];
    let mut expected = sets
        .iter()
        .flat_map(|(tag, hits)| hits.clone().map(|hit| (*tag, hit)));
    index.locate_tagged(&sets, |tag, hit| {
        assert_eq!(expected.next(), Some((tag, hit)))
    });
    assert_eq!(expected.next(), None);
    index.locate_tagged::<usize>(&[], |_, _| unreachable!());
}

#[test]
#[should_panic(expected = "another index")]
fn tagged_matches_must_belong_to_the_same_index() {
    let index = index_of(b"ACGT".into());
    let other = index.clone();
    let sets = [(1, index.find("A")), (2, other.find("N"))];
    index.locate_tagged(&sets, |_, _| {
        panic!("visited before checking the whole slice")
    });
}

#[test]
fn walks_have_a_limit() {
    // With copies, going back from one row can lead to the row next to it for long.
    let copy = Rng(12).bases(2_000, b"ACGT");
    let mut builder = FmIndexBuilder::new();
    for number in 0..4 {
        builder.add(number, &[b"N", &copy[..]].concat());
    }
    let index = builder.finish().unwrap();
    let mut most = 0;
    for mut row in index.begins.len()..4 * copy.len() + 4 {
        let mut steps = 0;
        while let Err(longer) = index.stored(row) {
            row = longer;
            steps += 1;
        }
        most = most.max(steps);
    }
    assert_eq!(most, places::STEP - 1);
}

#[test]
fn limits() {
    let build = |max_len, records: &[&str]| {
        let mut builder = FmIndexBuilder::with_max_len(max_len);
        for (number, record) in records.iter().enumerate() {
            builder.add(number, *record);
        }
        builder.finish()
    };
    // Seven bases and two gaps. Ns at the ends do not count.
    for records in [&["ACGNNTAN", "NCC"][..], &["ACG", "TA", "", "CC"]] {
        assert_eq!(build(9, records).unwrap().find("C").len(), 3);
        assert_eq!(build(8, records).unwrap_err(), Error::TooLarge);
        // What comes later makes no difference.
        let more = [records, &["N", "ACGT", "AC"]].concat();
        assert_eq!(build(8, &more).unwrap_err(), Error::TooLarge);
    }
    let long = "ACGT".repeat(CHUNK);
    assert!(build(long.len(), &[&long]).is_ok());
    assert!(build(long.len() - 1, &[&long]).is_err());

    // Places, as if there had been a record with that many before.
    let build = |before: u32, sequence: &str| {
        let mut builder = FmIndexBuilder::new();
        builder.records.place(0, before as usize);
        builder.add(1, sequence);
        builder.add(2, "NN");
        builder.finish()
    };
    let last = Match {
        record: 1,
        start: 4,
    };
    let index = build(u32::MAX - 5, "ANCGTNNN").unwrap();
    assert!(index.find("T").eq([last]));
    assert_eq!(
        build(u32::MAX - 4, "ANCGTNNN").unwrap_err(),
        Error::TooLarge
    );
    assert_eq!(build(u32::MAX - 1, "A").unwrap().find("A").len(), 1);
    assert_eq!(build(u32::MAX, "A").unwrap_err(), Error::TooLarge);
    assert_eq!(build(u32::MAX, "NNAA").unwrap_err(), Error::TooLarge);
    // The second base is at 1 in 32 bits.
    assert_eq!(build(u32::MAX - 1, "ANA").unwrap_err(), Error::TooLarge);
    assert_eq!(Error::TooLarge.to_string(), "the records exceed 32 bits");
}

#[test]
#[should_panic(expected = "not in order")]
fn numbers_must_increase() {
    let mut builder = FmIndexBuilder::new();
    builder.add(1, "");
    builder.add(1, "ACGT");
}

#[test]
#[should_panic(expected = "another index")]
fn matches_of_another_index() {
    let index = index_of(b"ACGT".into());
    let other = index.clone();
    index.locate_all(&[index.find("A"), other.find("C")], |_, _| ());
}
