use super::{Error, Sample};
use crate::hash::Mix;
use crate::kmer::tests::oracle::{opposite, random, record};
use crate::kmer::{CodeScanner, DnaKmer};
use crate::postings::PostingsBuilder;
use crate::spaced::{SpacedScanner, StrandPolicy};
use core::hash::BuildHasher;
use std::collections::BTreeSet;

fn one_in(n: u64) -> Sample {
    Sample::one_in(n).unwrap()
}

/// The first number of the generator SplitMix64 from a seed, which is the hash of a key.
fn first(seed: u64) -> u64 {
    let mut z = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The key with this hash.
fn key_of(hash: u64) -> u64 {
    let unshift = |x: u64, by: u32| (1..=64 / by).fold(x, |y, _| x ^ (y >> by));
    // Each round doubles the number of low bits that are right.
    let inverse = |odd: u64| {
        (0..6).fold(odd, |x: u64, _| {
            x.wrapping_mul(2u64.wrapping_sub(odd.wrapping_mul(x)))
        })
    };
    let x = unshift(hash, 31).wrapping_mul(inverse(0x94d0_49bb_1331_11eb));
    let x = unshift(x, 27).wrapping_mul(inverse(0xbf58_476d_1ce4_e5b9));
    unshift(x, 30).wrapping_sub(0x9e37_79b9_7f4a_7c15)
}

#[test]
fn fixed_choice() {
    // Published output of SplitMix64 for these seeds.
    assert_eq!(first(0), 0xe220_a839_7b1d_cdaf);
    assert_eq!(first(1_234_567), 6_457_827_717_110_365_317);
    // Samples can be stored, so these must stay the same.
    let kept = |n| (0..10_000).filter(move |&key| one_in(n).keeps(key));
    assert!(kept(1000).eq([558, 4440, 4522, 5644, 7326, 8715, 9342]));
    for (key, n) in [(0, 1), (1_234_567, 2), (u64::MAX, 1)] {
        assert!(one_in(n).keeps(key), "{key}");
        assert!(!one_in(n + 1).keeps(key), "{key}");
    }
}

#[test]
fn limits() {
    for n in [1, 2, 3, 5, 10, 1000, 1 << 32, u64::MAX / 2 + 1, u64::MAX] {
        let limit = u64::MAX / n;
        for hash in [0, 1, limit - 1, limit, limit.saturating_add(1), u64::MAX] {
            let key = key_of(hash);
            assert_eq!(first(key), hash);
            // The same without a division.
            let kept = u128::from(hash) * u128::from(n) <= u128::from(u64::MAX);
            assert_eq!(one_in(n).keeps(key), kept, "one in {n}, hash {hash}");
        }
    }
    assert_eq!(Sample::one_in(0), Err(Error::Zero));
    assert_eq!(
        Error::Zero.to_string(),
        "a sample cannot keep one in 0 keys"
    );
    const { assert!(matches!(Sample::one_in(1), Ok(all) if all.keeps(0))) };
}

#[test]
fn shares_and_nesting() {
    // Neighboring keys, keys that differ in the upper bits, and k-mers of one record.
    let mut next = random(5);
    let text: Vec<u8> = (0..100_000).map(|_| b"ACGT"[next() % 4]).collect();
    let mut words = BTreeSet::new();
    CodeScanner::new(31)
        .unwrap()
        .scan_canonical(&text, |_, code, _| {
            words.insert(code);
        });
    let sets: [Vec<u64>; 3] = [
        (0..100_000).collect(),
        (0..100_000).map(|x| x << 45).collect(),
        words.into_iter().collect(),
    ];
    for keys in &sets {
        let mut larger = keys.clone();
        for n in [1, 2, 10, 100, 1000] {
            let kept: Vec<_> = keys
                .iter()
                .copied()
                .filter(|&x| one_in(n).keeps(x))
                .collect();
            assert!(kept.iter().all(|x| larger.binary_search(x).is_ok()));
            // Within five standard deviations.
            let expected = keys.len() as f64 / n as f64;
            let far = 5.0 * (expected * (1.0 - 1.0 / n as f64)).sqrt();
            assert!(
                (kept.len() as f64 - expected).abs() <= far,
                "one in {n}: {}",
                kept.len()
            );
            larger = kept;
        }
    }
}

/// Kept keys do not collect in a part of a map or of postings.
#[test]
fn kept_keys_spread() {
    let kept: Vec<u64> = (0..1 << 22).filter(|&x| one_in(100).keeps(x)).collect();
    let expected = kept.len() / 64;
    let mut counts = [[0; 64]; 4];
    for &key in &kept {
        let word = Mix.hash_one(DnaKmer::from_bits(key, 11).unwrap());
        let code = Mix.hash_one(key);
        for (counts, x) in counts.iter_mut().zip([code >> 58, code, word >> 58, word]) {
            counts[x as usize % 64] += 1;
        }
    }
    let near = expected - expected / 4..=expected + expected / 4;
    assert!(
        counts.iter().flatten().all(|n| near.contains(n)),
        "{counts:?}"
    );
}

/// Both strands have the same sample, breaks and all, with contiguous and spaced words.
#[test]
fn strands() {
    let mut next = random(9);
    let spaced = SpacedScanner::new(["1101100111", "11011"]).unwrap();
    for len in [0, 10, 63, 64, 65, 500, 3000] {
        let text = record(&mut next, len, 3);
        let back = opposite(&text);
        let sample = one_in(4);
        for k in [5, 16, 31] {
            let scanner = CodeScanner::new(k).unwrap();
            let kept = |text: &[u8]| {
                let mut hits = Vec::new();
                scanner.scan_canonical(text, |start, key, _| {
                    if sample.keeps(key) {
                        hits.push((start, key));
                    }
                });
                hits
            };
            let mut mirrored = kept(&back);
            mirrored.reverse();
            mirrored.iter_mut().for_each(|(x, _)| *x = len - k - *x);
            assert_eq!(kept(&text), mirrored, "{len} {k}");
        }
        let kept = |text: &[u8]| {
            let mut hits = Vec::new();
            spaced.scan_canonical(text, StrandPolicy::Both, |_, mask, key, _| {
                if sample.keeps(key) {
                    hits.push((mask, key));
                }
            });
            hits.sort_unstable();
            hits
        };
        assert_eq!(kept(&text), kept(&back), "{len}");
    }
}

/// A key that is kept has all its places in postings, and another has none.
#[test]
fn all_places_or_none() {
    let text = b"ACGTGCTCAGAGACTCAGAGGAACGTGCTCAGAGACTCAGAGGA";
    let scanner = CodeScanner::new(5).unwrap();
    let mut all = PostingsBuilder::new(5).unwrap();
    let mut some = PostingsBuilder::new(5).unwrap();
    scanner.scan_canonical(text, |start, key, strand| {
        all.add(0, start, key, strand);
        if one_in(3).keeps(key) {
            some.add(0, start, key, strand);
        }
    });
    let (all, some) = (all.finish().unwrap(), some.finish().unwrap());
    for key in 0..1 << 10 {
        let n = if one_in(3).keeps(key) {
            all.lookup(key).len()
        } else {
            0
        };
        assert_eq!(some.lookup(key).len(), n);
    }
}
