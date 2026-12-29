//! Seeds in the order of their codes, against a stable sort of all of them.

use super::super::seeds::{BLOCK, Seed, Seeds};
use super::*;

/// Add seeds, pack those that have come before each index in `packs`, and compare.
fn check_order(bits: u32, seeds: &[Seed], packs: &[usize]) {
    let add = || {
        let mut builder = Seeds::new(bits);
        for (i, &seed) in seeds.iter().enumerate() {
            if packs.contains(&i) {
                builder.pack();
            }
            builder.push(seed);
        }
        if packs.contains(&seeds.len()) {
            builder.pack();
        }
        builder
    };
    let mut expected = seeds.to_vec();
    expected.sort_by_key(|seed| seed.0);
    let mut groups = expected.chunk_by(|a, b| a.0 == b.0);
    let sorted = add().sort(|seeds| assert!(Some(seeds) == groups.next(), "{bits} bits"));
    assert!(groups.next().is_none());
    let mut codes = expected.chunk_by(|a, b| a.0 == b.0).map(|group| group[0].0);
    sorted.for_each_code(|code| assert_eq!(Some(code), codes.next(), "{bits} bits"));
    assert!(codes.next().is_none());
    let mut groups = expected.chunk_by(|a, b| a.0 == b.0);
    sorted.into_each_key(|seeds| assert!(Some(seeds) == groups.next(), "{bits} bits"));
    assert!(groups.next().is_none());
}

#[test]
fn packed_at_any_time() {
    let mut rng = Rng(11);
    for bits in (2..=64).step_by(2) {
        let max = low(bits);
        for count in [0, 1, 2, 300, 5_000] {
            for few in [1, 5, u64::MAX] {
                // Both ends of the codes and of the places, and codes that occur in many packs.
                let codes = [0, max, max >> 1, mix64(few) & max];
                let seeds: Vec<_> = (0..count)
                    .map(|i| {
                        let code = match rng.below(4) {
                            0 => codes[rng.below(4) as usize],
                            _ => mix64(rng.below(few)) & max,
                        };
                        let place = [i as u64, low(34) - i as u64][rng.below(2) as usize];
                        (code, place)
                    })
                    .collect();
                check_order(bits, &seeds, &[]);
                check_order(bits, &seeds, &[count]);
                check_order(bits, &seeds, &[0, 1, count / 3, count / 3 + 1, count / 2]);
            }
        }
    }
}

#[test]
fn buckets_of_many_blocks() {
    // The seeds have 5 and 12 bytes. One bucket gets nearly all of them. Its last blocks are
    // of the greatest length.
    for (bits, bytes) in [(8, 5), (64, 12)] {
        let top = low(bits) << (bits - 8) & low(bits);
        let seeds: Vec<_> = (0..3 * BLOCK / bytes)
            .map(|i| match i % 1_000 {
                0 => (i as u64 & low(bits), i as u64),
                _ => (top | (mix64(i as u64) & low(bits - 7) >> 1), i as u64),
            })
            .collect();
        check_order(bits, &seeds, &[]);
    }
}

#[test]
fn places_that_are_too_large_when_packed() {
    for k in [1, 21, 32] {
        for start in [u32::MAX as usize, usize::MAX / 2, usize::MAX] {
            let mut builder = PostingsBuilder::new(k).unwrap();
            builder.add(0, start, 3, Strand::Tie);
            builder.add(1, start, 1, Strand::Forward);
            builder.seeds.pack();
            builder.add(2, start, 2, Strand::Reverse);
            assert_eq!(builder.finish().err(), Some(Error::TooLarge));
        }
    }
}
