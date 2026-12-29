//! Postings against an ordered map from each key to its hits.
//!
//! Random keys leave the table almost regular. The other tests undo the scramble to
//! choose the line of a key.

use super::lines::{Line, Narrow, Wide, home};
use super::seeds::CHUNK;
use super::{Error, FEW, Hit, Lines, MANY, Postings, PostingsBuilder, low, scramble};
use crate::hash::mix64;
use crate::kmer::{DnaKmer, Strand};
use crate::spaced::{SpacedScanner, StrandPolicy};
use std::collections::BTreeMap;

mod file;
mod fixed;
mod sorting;

const STRANDS: [Strand; 3] = [Strand::Forward, Strand::Reverse, Strand::Tie];

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix64(self.0) % n
    }
}

/// The key with this scrambled code.
fn unscramble(code: u64, bits: u32) -> u64 {
    // Newton's method doubles the number of right bits, three at first.
    let inverse = |n: u64| {
        (0..5).fold(n, |x, _| {
            x.wrapping_mul(2u64.wrapping_sub(n.wrapping_mul(x)))
        })
    };
    let x = code.wrapping_mul(inverse(0x94d0_49bb_1331_11eb)) & low(bits);
    let x = x ^ (x >> bits.div_ceil(2));
    x.wrapping_mul(inverse(0xbf58_476d_1ce4_e5b9)) & low(bits)
}

type Seeds = Vec<(usize, usize, u64, Strand)>;

/// Build postings and look up every key, the same with a base more, and `others`, most of
/// which are absent: in blocks of both sizes and alone. Then save them, load them and do the
/// same again.
fn check(k: usize, seeds: &Seeds, others: &[u64]) -> Postings {
    let mut expected: BTreeMap<u64, Vec<Hit>> = BTreeMap::new();
    let mut builder = PostingsBuilder::new(k).unwrap();
    for &(record, start, key, strand) in seeds {
        builder.add(record, start, key, strand);
        let hit = Hit {
            record,
            start,
            strand,
        };
        expected.entry(key).or_default().push(hit);
    }
    let postings = builder.finish().unwrap();
    assert_eq!((postings.k(), postings.len()), (k, seeds.len()));
    assert_eq!(postings.is_empty(), seeds.is_empty());
    let mut keys: Vec<_> = expected.keys().chain(others).copied().collect();
    if k < DnaKmer::MAX_K {
        keys.extend(expected.keys().map(|key| key | 1 << (2 * k)));
    }
    let loaded = file::reload(&postings);
    assert_eq!((loaded.k(), loaded.len()), (k, seeds.len()));
    for (postings, from) in [(&postings, "built"), (&loaded, "loaded")] {
        for size in [FEW, keys.len().max(1)] {
            for keys in keys.chunks(size) {
                let mut calls = 0;
                postings.lookup_all(keys, |i, hits| {
                    assert_eq!(i, calls);
                    calls += 1;
                    let wanted = expected.get(&keys[i]).map_or(&[][..], |hits| hits);
                    assert_eq!(hits.len(), wanted.len(), "{from}, k {k}, key {}", keys[i]);
                    let same = hits.eq(wanted.iter().copied());
                    assert!(same, "{from}, k {k}, key {}", keys[i]);
                });
                assert_eq!(calls, keys.len());
            }
        }
        for &key in &keys {
            let wanted = expected.get(&key).map_or(&[][..], |hits| hits);
            let alone = postings.lookup(key);
            assert!(alone.eq(wanted.iter().copied()), "{from}, k {k}, key {key}");
        }
    }
    postings
}

/// One seed for each code, all in one record.
fn check_codes(k: usize, codes: &[u64], others: &[u64]) -> Postings {
    let bits = 2 * k as u32;
    let key = |&code: &u64| unscramble(code, bits);
    let seeds = codes.iter().enumerate();
    let seeds = seeds
        .map(|(i, code)| (0, i, key(code), Strand::Forward))
        .collect();
    let others: Vec<_> = others.iter().map(key).collect();
    check(k, &seeds, &others)
}

fn is_narrow(postings: &Postings) -> bool {
    matches!(postings.lines, Lines::Narrow(_))
}

#[test]
fn every_length() {
    let mut rng = Rng(3);
    let mut layouts = [0; 2];
    for k in 1..=DnaKmer::MAX_K {
        for count in [0, 1, 2, 9, 200, 3_000] {
            let max = low(2 * k as u32);
            let few = 1 + rng.below(60);
            let (mut record, mut seeds) = (rng.below(3) as usize, Seeds::new());
            for i in 0..count {
                // Many short records, then a few long ones. Some numbers are missing.
                if rng.below(if i < count / 2 { 5 } else { 500 }) == 0 {
                    record += 1 + rng.below(3) as usize;
                }
                let key = match rng.below(2) {
                    0 => rng.below(few) * (max / few),
                    _ => mix64(rng.below(1 << 40)) & max,
                };
                let size = rng.below(20);
                let start = rng.below(1 << size) as usize;
                seeds.push((record, start, key, STRANDS[rng.below(3) as usize]));
            }
            let near =
                |s: &(_, _, u64, _)| (0..64).map(move |bit| s.2 ^ 1 << bit).collect::<Vec<_>>();
            let mut absent: Vec<_> = seeds.iter().take(20).flat_map(near).collect();
            absent.extend([0, max, u64::MAX]);
            layouts[usize::from(is_narrow(&check(k, &seeds, &absent)))] += 1;
        }
    }
    assert!(layouts[0] > 20 && layouts[1] > 20, "{layouts:?}");
}

#[test]
fn many_seeds() {
    // Around the number that is packed. Every key of 7 bases occurs, most of them often.
    let mut rng = Rng(5);
    for (k, count) in [
        (7, CHUNK + 1),
        (21, CHUNK),
        (31, 2 * CHUNK + 1),
        (32, 1_000),
    ] {
        let max = low(2 * k as u32);
        let seed = |i| {
            (
                i / 1_000,
                i % 1_000,
                mix64(rng.below(1 << 17)) & max,
                STRANDS[i % 3],
            )
        };
        let seeds: Seeds = (0..count).map(seed).collect();
        // No key of 7 bases is absent, but longer ones are.
        let other = |i: u64| mix64(1 << 20 | i) & if k > 7 { max } else { u64::MAX };
        let absent: Vec<_> = (0..1_000).map(other).collect();
        check(k, &seeds, &absent);
    }
}

#[test]
fn codes_of_a_line_differ_in_their_low_bits() {
    for bits in [2, 4, 6, 8, 10] {
        for homes in 1..=300 {
            let span = (1u128 << bits).div_ceil(homes.into());
            let rest = span.next_power_of_two().ilog2();
            let mut last = 0;
            let mut seen = Vec::new();
            for code in 0..1u64 << bits {
                let line = home(code, bits, homes);
                assert!(line >= last && line < homes as usize);
                if line > last {
                    (last, seen) = (line, Vec::new());
                }
                let part = Narrow::part(code, rest, 0);
                assert!(!seen.contains(&part), "{bits} bits, {homes} homes");
                seen.push(part);
            }
        }
    }
}

#[test]
fn limit_of_the_narrow_layout() {
    // Codes of 32 bits. With 16 to 31 homes, 28 bits of a code are not implied by its
    // line. That leaves one bit for the distance to the home, or none with 8 to 15 homes.
    let (k, all) = (16, 1u64 << 32);
    // The parts with only ones are those that an empty slot could be taken for.
    let ones: Vec<_> = (0..16)
        .map(|i| i << 28 | low(28))
        .chain((0..8).map(|i| i << 29 | low(29)))
        .collect();
    let absent: Vec<_> = ones
        .iter()
        .flat_map(|&code| [code - 1, code, (code + 1) % all])
        .collect();
    for keys in 1..200u64 {
        let homes = (keys * 5).div_ceil(3 * Narrow::SLOTS as u64);
        // Spread evenly, no code leaves its home.
        let codes: Vec<_> = (0..keys).map(|i| all / keys * i + 1).collect();
        assert_eq!(
            is_narrow(&check_codes(k, &codes, &absent)),
            homes >= 16,
            "{keys} keys"
        );
        // One home too many codes, so one is a line further on.
        let mut codes = codes;
        let len = codes.len();
        if len > 2 * Narrow::SLOTS {
            for (i, code) in codes[len - Narrow::SLOTS - 1..].iter_mut().enumerate() {
                *code = all - 100 + i as u64;
            }
            assert_eq!(
                is_narrow(&check_codes(k, &codes, &absent)),
                homes >= 32,
                "{keys} keys"
            );
        }
    }
}

#[test]
fn crowded_lines() {
    let mut rng = Rng(7);
    for (k, others) in [(9, 1_500), (12, 2_000), (31, 2_000), (32, 0)] {
        let max = low(2 * k as u32);
        for crowd in [1, 5, 8, 9, 16, 17, 40, 700] {
            // At the first home, in the middle, and at the last, which spills past the end.
            // Two crowds next to each other share the lines behind them.
            for from in [
                vec![0],
                vec![max / 2],
                vec![max - crowd + 1],
                vec![max / 3, max / 3 + max / 700],
            ] {
                let mut codes: Vec<_> = (0..others).map(|_| rng.below(max)).collect();
                for from in from {
                    codes.extend(from..=from + (crowd - 1));
                }
                codes.sort_unstable();
                codes.dedup();
                let absent: Vec<_> = codes
                    .iter()
                    .flat_map(|&code| [code.saturating_sub(1), code.saturating_add(1).min(max)])
                    .collect();
                // From the last code to the first, as `finish` has to sort them.
                codes.reverse();
                let postings = check_codes(k, &codes, &absent);
                assert!(k < 31 || !is_narrow(&postings));
            }
        }
    }
}

#[test]
fn a_crowd_can_need_wide_lines() {
    // Lines imply 8 of 32 bits. The other 24 leave room for distances up to 31 lines, but
    // 700 codes with the same home reach 87.
    let (k, max) = (16, low(32));
    let mut codes: Vec<_> = (0..1_000).map(|i| max / 1_000 * i).collect();
    assert!(is_narrow(&check_codes(k, &codes, &[5, max])));
    let crowd = max / 2..max / 2 + 700;
    codes.extend(crowd.clone());
    assert!(!is_narrow(&check_codes(
        k,
        &codes,
        &[crowd.start - 1, crowd.end]
    )));
}

#[test]
fn searches_go_further_than_codes() {
    // 32 homes, with 27 bits of a code left. Five homes in a row have a code too many. So no
    // code is more than one line from its home, but a search from the first passes all five.
    let (k, first) = (16, 10u64);
    let crowded = (0..5).flat_map(|i| (0..9).map(move |j| (first + i) << 27 | (j * 1_000 + i)));
    let others = (0..105).map(|i| ((first + 6 + i % 26) % 32) << 27 | (i * 7_919));
    let codes: Vec<_> = crowded.chain(others).collect();
    // With 29 bits only, the part of a code in the fifth line is that of the code four homes
    // before it.
    let absent: Vec<_> = codes[4 * 9..5 * 9]
        .iter()
        .map(|code| code - (4 << 27))
        .collect();
    assert!(absent.iter().all(|code| !codes.contains(code)));
    assert!(is_narrow(&check_codes(k, &codes, &absent)));
}

#[test]
fn short_records_after_a_long_one() {
    // The last records begin in the last stretch of the table, around both of its ends.
    for long in (99_900..100_100).chain([1 << 20, (1 << 20) - 1, 3_000_000_000]) {
        let mut seeds = vec![(0, 0, 7, Strand::Forward), (0, long, 7, Strand::Forward)];
        for record in 1..=5 {
            seeds.extend([
                (record, 0, 7, Strand::Reverse),
                (record, 2, 9, Strand::Forward),
            ]);
        }
        check(21, &seeds, &[8]);
        seeds.truncate(3);
        check(21, &seeds, &[8, 9]);
    }
}

#[test]
fn places_up_to_32_bits() {
    let last = u32::MAX as usize;
    let seeds = vec![
        (0, 0, 5, Strand::Forward),
        (4, last - 1, 5, Strand::Reverse),
    ];
    check(21, &seeds, &[4, 6]);
    for (starts, fits) in [
        ([last - 1, 0], true),
        ([last, 0], false),
        ([0, last - 1], true),
        ([0, last], false),
        ([usize::MAX, 0], false),
        ([0, usize::MAX], false),
    ] {
        let mut builder = PostingsBuilder::new(21).unwrap();
        builder.add(0, starts[0], 1, Strand::Forward);
        builder.add(1, starts[1], 1, Strand::Forward);
        let result = builder.finish().map(|postings| postings.len());
        assert_eq!(
            result,
            if fits { Ok(2) } else { Err(Error::TooLarge) },
            "{starts:?}"
        );
    }
}

#[test]
fn calls_for_any_number_of_keys() {
    let seeds = (0..300)
        .map(|i| (0, i as usize, i / 2, Strand::Forward))
        .collect();
    let postings = check(8, &seeds, &[]);
    let lens = [FEW, MANY, 2 * MANY].map(|len| [len - 1, len, len + 1]);
    for len in [0, 1].into_iter().chain(lens.into_iter().flatten()) {
        let keys: Vec<_> = (0..len as u64).map(|i| 3 * i).collect();
        let mut counts = Vec::new();
        postings.lookup_all(&keys, |i, hits| counts.push((i, hits.len())));
        let expected = keys.iter().enumerate();
        let expected: Vec<_> = expected
            .map(|(i, &key)| (i, if key < 150 { 2 } else { 0 }))
            .collect();
        assert_eq!(counts, expected);
    }
}

#[test]
fn hits_are_an_iterator() {
    let seeds = vec![
        (1, 5, 3, Strand::Reverse),
        (1, 2, 3, Strand::Forward),
        (2, 0, 1, Strand::Tie),
    ];
    let postings = check(2, &seeds, &[0, 2, 15, 16]);
    let hits = seeds.iter().map(|&(record, start, _, strand)| Hit {
        record,
        start,
        strand,
    });
    let hits: Vec<_> = hits.collect();
    for (key, expected) in [(3, &hits[..2]), (1, &hits[2..]), (0, &[])] {
        let mut found = postings.lookup(key);
        assert_eq!(format!("{found:?}"), format!("{expected:?}"));
        for (i, &hit) in expected.iter().enumerate() {
            assert_eq!(
                (found.len(), found.clone().count()),
                (expected.len() - i, expected.len() - i)
            );
            assert_eq!(found.next(), Some(hit));
        }
        assert_eq!((found.len(), found.next(), found.next()), (0, None, None));
    }
    assert_eq!(format!("{postings:?}"), "Postings { k: 2, len: 3, .. }");
    let copy = postings.clone();
    drop(postings);
    assert_eq!(copy.lookup(3).count(), 2);
}

#[test]
fn spaced_masks() {
    let scanner = SpacedScanner::new(["1101", "11011"]).unwrap();
    let record = b"ACGTTNGCATTTAACGAGCATAGCGACGTT";
    let weights = scanner.masks().iter().map(|mask| mask.weight());
    let mut builders: Vec<_> = weights.map(|k| PostingsBuilder::new(k).unwrap()).collect();
    let mut seeds = Vec::new();
    scanner.scan_canonical(record, StrandPolicy::Either, |start, mask, code, strand| {
        builders[mask].add(0, start, code, strand);
        seeds.push((mask, start, code, strand));
    });
    let postings: Vec<_> = builders.into_iter().map(|b| b.finish().unwrap()).collect();
    assert_eq!(
        postings.iter().map(Postings::len).sum::<usize>(),
        seeds.len()
    );
    for &(mask, _, code, _) in &seeds {
        let same = seeds.iter().filter(|seed| (seed.0, seed.2) == (mask, code));
        let expected = same.map(|&(_, start, _, strand)| Hit {
            record: 0,
            start,
            strand,
        });
        assert!(postings[mask].lookup(code).eq(expected));
    }
}

#[test]
fn lengths() {
    for k in [0, 33, usize::MAX] {
        assert_eq!(
            PostingsBuilder::new(k).err(),
            Some(Error::InvalidLength { k })
        );
    }
    assert_eq!(size_of::<Narrow>(), 64);
    assert_eq!(size_of::<Wide>(), 64);
}

#[test]
#[should_panic(expected = "more than k bases")]
fn longer_key() {
    let mut builder = PostingsBuilder::new(4).unwrap();
    builder.add(0, 0, 255, Strand::Forward);
    builder.add(0, 0, 256, Strand::Forward);
}

#[test]
#[should_panic(expected = "not in order")]
fn earlier_record() {
    let mut builder = PostingsBuilder::new(4).unwrap();
    for record in [1, 1, 7, 6] {
        builder.add(record, 0, 0, Strand::Forward);
    }
}

#[test]
fn unscramble_is_the_inverse() {
    for bits in (2..=64).step_by(2) {
        for key in [0, 1, 2, low(bits), low(bits) / 3]
            .into_iter()
            .chain((0..100).map(mix64))
        {
            let key = key & low(bits);
            assert_eq!(unscramble(scramble(key, bits), bits), key);
        }
    }
}
