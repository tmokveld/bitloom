#![forbid(unsafe_code)]

use bitloom::dna::{PackedDna, PackedDnaView, Record};
use bitloom::kmer::{
    DnaKmer, DnaKmerScanner, DnaKmers, Strand, scan_packed, scan_packed_both, scan_packed_canonical,
};
use bitloom::spaced::{SpacedScanner, StrandPolicy};
use std::cmp::Ordering;
use std::hint::black_box;
use std::time::{Duration, Instant};

const TARGET: Duration = Duration::from_millis(4);

#[derive(Clone, Copy)]
enum Job {
    Ascii(fn(&[u8], &DnaKmerScanner) -> u64),
    Packed(fn(PackedDnaView<'_>, usize) -> u64),
    Build,
}

use Job::{Ascii, Build, Packed};
const SCANS: [(&str, Job); 13] = [
    ("repack", Ascii(|s, scan| repack(s, scan.k()))),
    ("rolling", Ascii(|s, scan| rolling(s, scan.k()))),
    ("fold", Ascii(|s, scan| fold(s, scan.k()))),
    ("batch", Ascii(batch)),
    ("canonical", Ascii(|s, scan| canonical(s, scan.k()))),
    (
        "canonical-fold",
        Ascii(|s, scan| canonical_fold(s, scan.k())),
    ),
    ("canonical-batch", Ascii(canonical_batch)),
    ("both-batch", Ascii(both_batch)),
    ("build", Build),
    (
        "build-forward",
        Ascii(|s, scan| packed(PackedDna::encode(s).view(), scan.k())),
    ),
    ("packed-forward", Packed(packed)),
    ("packed-canonical", Packed(packed_canonical)),
    ("packed-both", Packed(packed_both)),
];

/// Asymmetric masks of weight 22 and span 31. The first is also timed alone.
const MASKS: [&str; 4] = [
    "1101110111011010111011010110111",
    "1110110101111011101101110101101",
    "1011101110110101101111011011011",
    "1111011010110111010111011101101",
];

type MaskScan = fn(Record<'_>, &SpacedScanner) -> u64;

// ASCII and packed records share these, and so do one mask and a set, since
// every further scan takes time to compile.
const MASK_SCANS: [(&str, MaskScan); 3] = [
    ("forward", spaced),
    ("both", spaced_both),
    ("canonical", spaced_canonical),
];

fn spaced(record: Record<'_>, scanner: &SpacedScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan(record, |i, mask, code| {
        sum = sum.wrapping_add(i as u64 ^ mask as u64 ^ code)
    });
    sum
}

fn spaced_both(record: Record<'_>, scanner: &SpacedScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan_both(record, |i, mask, f, r| {
        let codes = f.unwrap_or(0) ^ r.unwrap_or(0);
        sum = sum.wrapping_add(i as u64 ^ mask as u64 ^ codes)
    });
    sum
}

fn spaced_canonical(record: Record<'_>, scanner: &SpacedScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan_canonical(record, StrandPolicy::Both, |i, mask, key, strand| {
        sum = sum.wrapping_add(i as u64 ^ mask as u64 ^ key ^ strand as u64)
    });
    sum
}

fn both_batch(record: &[u8], scanner: &DnaKmerScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan_both(record, |i, f, r| {
        sum = sum.wrapping_add(i as u64 ^ f.bits() ^ r.bits())
    });
    sum
}

fn packed(view: PackedDnaView<'_>, k: usize) -> u64 {
    let mut sum = 0u64;
    scan_packed(view, k, |i, f| sum = sum.wrapping_add(i as u64 ^ f.bits())).unwrap();
    sum
}

fn packed_canonical(view: PackedDnaView<'_>, k: usize) -> u64 {
    let mut sum = 0u64;
    scan_packed_canonical(view, k, |i, key, strand| {
        sum = sum.wrapping_add(i as u64 ^ key.bits() ^ strand as u64)
    })
    .unwrap();
    sum
}

fn packed_both(view: PackedDnaView<'_>, k: usize) -> u64 {
    let mut sum = 0u64;
    scan_packed_both(view, k, |i, f, r| {
        sum = sum.wrapping_add(i as u64 ^ f.bits() ^ r.bits())
    })
    .unwrap();
    sum
}

fn batch(record: &[u8], scanner: &DnaKmerScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan(record, |start, word| {
        sum = sum.wrapping_add(word.bits() ^ start as u64);
    });
    sum
}

fn canonical_batch(record: &[u8], scanner: &DnaKmerScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan_canonical(record, |start, key, strand| {
        sum = sum.wrapping_add(key.bits() ^ start as u64 ^ strand as u64);
    });
    sum
}

fn repack(record: &[u8], k: usize) -> u64 {
    let mut sum = 0u64;
    for (start, bases) in record.windows(k).enumerate() {
        if let Ok(word) = DnaKmer::encode(bases) {
            sum = sum.wrapping_add(word.bits() ^ start as u64);
        }
    }
    sum
}

fn rolling(record: &[u8], k: usize) -> u64 {
    let mut sum = 0u64;
    for (start, word) in DnaKmers::new(record, k).unwrap() {
        sum = sum.wrapping_add(word.bits() ^ start as u64);
    }
    sum
}

fn canonical(record: &[u8], k: usize) -> u64 {
    let mut sum = 0u64;
    for (start, word) in DnaKmers::new(record, k).unwrap() {
        let (key, strand) = word.canonical();
        sum = sum.wrapping_add(key.bits() ^ start as u64 ^ strand as u64);
    }
    sum
}

fn fold(record: &[u8], k: usize) -> u64 {
    DnaKmers::new(record, k)
        .unwrap()
        .fold(0, |sum, (start, word)| {
            sum.wrapping_add(word.bits() ^ start as u64)
        })
}

fn canonical_fold(record: &[u8], k: usize) -> u64 {
    DnaKmers::new(record, k)
        .unwrap()
        .fold(0, |sum, (start, word)| {
            let (key, strand) = word.canonical();
            sum.wrapping_add(key.bits() ^ start as u64 ^ strand as u64)
        })
}

/// The other strand, without the packed reverse operation.
fn complement(record: &[u8]) -> Vec<u8> {
    record
        .iter()
        .rev()
        .map(|byte| match byte.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

// Check complete streams before timing. Read the opposite strand from a
// separately complemented record.
fn validate(record: &[u8], view: PackedDnaView<'_>, scanner: &DnaKmerScanner) -> usize {
    let k = scanner.k();
    let opposite = complement(record);
    let mut pairs = Vec::new();
    let mut scan = DnaKmers::new(record, k).unwrap();
    let mut sum = 0u64;
    for (start, bases) in record.windows(k).enumerate() {
        let Ok(word) = DnaKmer::encode(bases) else {
            continue;
        };
        assert_eq!(scan.next(), Some((start, word)));
        let end = record.len() - start;
        let rc = &opposite[end - k..end];
        let reverse = DnaKmer::encode(rc).unwrap();
        let (key, strand) = match bases
            .iter()
            .map(u8::to_ascii_uppercase)
            .cmp(rc.iter().copied())
        {
            Ordering::Less => (word, Strand::Forward),
            Ordering::Greater => (reverse, Strand::Reverse),
            Ordering::Equal => (word, Strand::Palindrome),
        };
        assert_eq!(word.canonical(), (key, strand));
        sum = sum.wrapping_add(key.bits() ^ start as u64 ^ strand as u64);
        pairs.push((start, word, reverse));
    }
    assert_eq!(scan.next(), None);
    let count = pairs.len();
    let mut expected = pairs.iter().copied();
    scanner.scan_both(record, |i, f, r| {
        assert_eq!(expected.next(), Some((i, f, r)))
    });
    assert_eq!(expected.next(), None);
    let mut expected = pairs.iter().copied();
    scan_packed_both(view, k, |i, f, r| {
        assert_eq!(expected.next(), Some((i, f, r)))
    })
    .unwrap();
    assert_eq!(expected.next(), None);
    let mut expected = pairs.iter().map(|&(i, f, _)| (i, f));
    scan_packed(view, k, |i, f| assert_eq!(expected.next(), Some((i, f)))).unwrap();
    assert_eq!(expected.next(), None);
    let mut expected = pairs.iter().map(|&(i, f, _)| (i, f.canonical()));
    scan_packed_canonical(view, k, |i, key, s| {
        assert_eq!(expected.next(), Some((i, (key, s))))
    })
    .unwrap();
    assert_eq!(expected.next(), None);
    let mut pull = DnaKmers::new(record, k).unwrap();
    let folded = pull.clone().fold(0, |n, hit| {
        assert_eq!(pull.next(), Some(hit));
        n + 1
    });
    assert_eq!(folded, count);
    assert_eq!(pull.next(), None);
    let mut pull = DnaKmers::new(record, k).unwrap();
    scanner.scan(record, |i, word| assert_eq!(pull.next(), Some((i, word))));
    assert_eq!(pull.next(), None);
    let mut keys = DnaKmers::new(record, k)
        .unwrap()
        .map(|(i, word)| (i, word.canonical()));
    scanner.scan_canonical(record, |i, key, strand| {
        assert_eq!(keys.next(), Some((i, (key, strand))));
    });
    assert_eq!(keys.next(), None);
    let forward = repack(record, k);
    assert_eq!(rolling(record, k), forward);
    assert_eq!(fold(record, k), forward);
    assert_eq!(canonical(record, k), sum);
    assert_eq!(canonical_fold(record, k), sum);
    assert_eq!(batch(record, scanner), forward);
    assert_eq!(canonical_batch(record, scanner), sum);
    assert_eq!(packed(view, k), forward);
    assert_eq!(packed_canonical(view, k), sum);
    let both = pairs.iter().fold(0u64, |acc, &(i, f, r)| {
        acc.wrapping_add(i as u64 ^ f.bits() ^ r.bits())
    });
    assert_eq!(packed_both(view, k), both);
    assert_eq!(both_batch(record, scanner), both);
    count
}

// The same for masks, against one window at a time. Returns the number of
// hits of each scan.
fn validate_masks(record: &[u8], packed: Record<'_>, scanner: &SpacedScanner) -> [usize; 3] {
    let opposite = complement(record);
    let mut both = Vec::new();
    for start in 0..record.len() {
        for (i, mask) in scanner.masks().iter().enumerate() {
            let Some(window) = record[start..].get(..mask.span()) else {
                continue;
            };
            let end = record.len() - start;
            let word = |window| mask.encode(window).ok().map(DnaKmer::bits);
            let pair = (word(window), word(&opposite[end - mask.span()..end]));
            if pair != (None, None) {
                both.push((start, i, pair.0, pair.1));
            }
        }
    }
    let forward: Vec<_> = both
        .iter()
        .filter_map(|&(start, i, f, _)| Some((start, i, f?)))
        .collect();
    let canonical: Vec<_> = both
        .iter()
        .filter_map(|&(start, i, f, r)| {
            let (f, r) = (f?, r?);
            let strand = match f.cmp(&r) {
                Ordering::Less => Strand::Forward,
                Ordering::Greater => Strand::Reverse,
                Ordering::Equal => Strand::Palindrome,
            };
            Some((start, i, f.min(r), strand))
        })
        .collect();
    for record in [record.into(), packed] {
        let mut hits = Vec::new();
        scanner.scan(record, |start, i, code| hits.push((start, i, code)));
        assert!(hits == forward);
        let mut hits = Vec::new();
        scanner.scan_both(record, |start, i, f, r| hits.push((start, i, f, r)));
        assert!(hits == both);
        let mut hits = Vec::new();
        scanner.scan_canonical(record, StrandPolicy::Both, |start, i, key, strand| {
            hits.push((start, i, key, strand))
        });
        assert!(hits == canonical);
        let sum = |terms: &mut dyn Iterator<Item = u64>| terms.fold(0, u64::wrapping_add);
        let expected = [
            sum(&mut forward.iter().map(|h| h.0 as u64 ^ h.1 as u64 ^ h.2)),
            sum(&mut both
                .iter()
                .map(|h| h.0 as u64 ^ h.1 as u64 ^ h.2.unwrap_or(0) ^ h.3.unwrap_or(0))),
            sum(&mut canonical
                .iter()
                .map(|h| h.0 as u64 ^ h.1 as u64 ^ h.2 ^ h.3 as u64)),
        ];
        assert_eq!(MASK_SCANS.map(|(_, scan)| scan(record, scanner)), expected);
    }
    [forward.len(), both.len(), canonical.len()]
}

/// Median seconds per pass of each job. `time` takes a job and a number of
/// passes. The order of the jobs rotates from round to round.
fn sample<const N: usize>(time: impl Fn(usize, usize) -> Duration) -> [f64; N] {
    let passes: [usize; N] = std::array::from_fn(|i| {
        let mut n = 1;
        while time(i, n) < TARGET {
            n *= 2;
        }
        n
    });
    let mut samples = [[Duration::ZERO; N]; N];
    for (round, row) in samples.iter_mut().enumerate() {
        for offset in 0..N {
            let i = (round + offset) % N;
            row[i] = time(i, passes[i]);
        }
    }
    std::array::from_fn(|i| {
        let mut times = samples.each_ref().map(|row| row[i]);
        times.sort_unstable();
        times[N / 2].as_secs_f64() / passes[i] as f64
    })
}

fn measure(name: &str, data: &[u8], record_len: usize, k: usize) {
    let scanner = DnaKmerScanner::new(black_box(k)).unwrap();
    let images: Vec<_> = data.chunks(record_len).map(PackedDna::encode).collect();
    let windows: usize = data
        .chunks(record_len)
        .zip(&images)
        .map(|(record, dna)| validate(record, dna.view(), &scanner))
        .sum();
    let seconds = sample::<{ SCANS.len() }>(|i, passes| {
        let start = Instant::now();
        for _ in 0..passes {
            match SCANS[i].1 {
                Ascii(scan) => {
                    for record in black_box(data).chunks(record_len) {
                        black_box(scan(record, &scanner));
                    }
                }
                Packed(scan) => {
                    for dna in black_box(&images) {
                        black_box(scan(dna.view(), scanner.k()));
                    }
                }
                Build => {
                    for record in black_box(data).chunks(record_len) {
                        black_box(PackedDna::encode(record));
                    }
                }
            }
        }
        start.elapsed()
    });
    for ((operation, job), seconds) in SCANS.iter().zip(seconds) {
        let mbases = data.len() as f64 / seconds / 1e6;
        if matches!(job, Build) {
            println!("{name},{k},{operation},{},,{mbases:.1},", data.len());
            continue;
        }
        let mkeys = windows as f64 / seconds / 1e6;
        println!(
            "{name},{k},{operation},{},{windows},{mbases:.1},{mkeys:.1}",
            data.len()
        );
    }
}

fn measure_masks(name: &str, data: &[u8]) {
    const INPUTS: usize = 2;
    const SETS: usize = 2;
    const SCANS: usize = MASK_SCANS.len();
    let dna = PackedDna::encode(data);
    let sets = [&MASKS[..1], &MASKS].map(|set| SpacedScanner::new(set).unwrap());
    let hits = sets
        .each_ref()
        .map(|set| validate_masks(data, dna.view().into(), set));
    let jobs = |i: usize| (i / SCANS / SETS, i / SCANS % SETS, i % SCANS);
    let seconds = sample::<{ INPUTS * SETS * SCANS }>(|i, passes| {
        let (input, set, scan) = jobs(i);
        let start = Instant::now();
        for _ in 0..passes {
            let record = match input {
                0 => black_box(data).into(),
                _ => black_box(&dna).view().into(),
            };
            black_box(MASK_SCANS[scan].1(record, &sets[set]));
        }
        start.elapsed()
    });
    for (i, seconds) in seconds.into_iter().enumerate() {
        let (input, set, scan) = jobs(i);
        println!(
            "{name},{},{}{}-{},{},{},{:.1},{:.1}",
            sets[set].masks()[0].weight(),
            ["", "packed-"][input],
            ["mask", "masks"][set],
            MASK_SCANS[scan].0,
            data.len(),
            hits[set][scan],
            data.len() as f64 / seconds / 1e6,
            hits[set][scan] as f64 / seconds / 1e6,
        );
    }
}

fn main() {
    let mut state = 0x6b6d_6572_u32;
    let mut draw = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state
    };
    let mut data: Vec<u8> = (0..150 * 2048)
        .map(|_| b"ACGT"[(draw() % 4) as usize])
        .collect();
    println!("workload,k,operation,bases,windows,Mbase/s,Mkey/s");
    for k in [1, 15, 31, 32] {
        measure("uniform", &data, data.len(), k);
    }
    measure("reads150", &data, 150, 31);
    measure_masks("uniform", &data);
    for byte in &mut data {
        if draw().is_multiple_of(100) {
            *byte = b'N';
        } else if draw().is_multiple_of(2) {
            *byte = byte.to_ascii_lowercase();
        }
    }
    measure("mixed-n", &data, data.len(), 31);
    measure_masks("mixed-n", &data);
    for (i, byte) in data.iter_mut().enumerate() {
        *byte = b"AT"[i % 2];
    }
    measure("repeat", &data, data.len(), 32);
}
