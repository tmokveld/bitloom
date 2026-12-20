#![forbid(unsafe_code)]

use bitloom::kmer::{DnaKmer, DnaKmers, Strand};
use std::cmp::Ordering;
use std::hint::black_box;
use std::time::{Duration, Instant};

const ROUNDS: usize = 9;
const TARGET: Duration = Duration::from_millis(4);

type Scan = fn(&[u8], usize) -> u64;
const SCANS: [(&str, Scan); 5] = [
    ("repack", repack),
    ("rolling", rolling),
    ("fold", fold),
    ("canonical", canonical),
    ("canonical-fold", canonical_fold),
];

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

// Check complete streams before timing. Read the opposite strand from a
// separately complemented record, not the packed reverse operation.
fn validate(record: &[u8], k: usize) -> usize {
    let opposite: Vec<u8> = record
        .iter()
        .rev()
        .map(|byte| match byte.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect();
    let mut count = 0;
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
        count += 1;
    }
    assert_eq!(scan.next(), None);
    let mut pull = DnaKmers::new(record, k).unwrap();
    let folded = pull.clone().fold(0, |n, hit| {
        assert_eq!(pull.next(), Some(hit));
        n + 1
    });
    assert_eq!(folded, count);
    assert_eq!(pull.next(), None);
    let forward = repack(record, k);
    assert_eq!(rolling(record, k), forward);
    assert_eq!(fold(record, k), forward);
    assert_eq!(canonical(record, k), sum);
    assert_eq!(canonical_fold(record, k), sum);
    count
}

fn measure(name: &str, data: &[u8], record_len: usize, k: usize) {
    let windows: usize = data
        .chunks(record_len)
        .map(|record| validate(record, k))
        .sum();
    let time = |scan: Scan, passes: usize| {
        let start = Instant::now();
        for _ in 0..passes {
            for record in black_box(data).chunks(record_len) {
                black_box(scan(record, black_box(k)));
            }
        }
        start.elapsed()
    };
    let passes = SCANS.map(|(_, scan)| {
        let mut n = 1;
        while time(scan, n) < TARGET {
            n *= 2;
        }
        n
    });
    let mut samples = [[Duration::ZERO; SCANS.len()]; ROUNDS];
    for (round, row) in samples.iter_mut().enumerate() {
        for offset in 0..SCANS.len() {
            let i = (round + offset) % SCANS.len();
            row[i] = time(SCANS[i].1, passes[i]);
        }
    }
    for (i, (operation, _)) in SCANS.iter().enumerate() {
        let mut times = samples.each_ref().map(|row| row[i]);
        times.sort_unstable();
        let seconds = times[ROUNDS / 2].as_secs_f64() / passes[i] as f64;
        let mbases = data.len() as f64 / seconds / 1e6;
        let mkeys = windows as f64 / seconds / 1e6;
        println!(
            "{name},{k},{operation},{},{windows},{mbases:.1},{mkeys:.1}",
            data.len()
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
    for byte in &mut data {
        if draw().is_multiple_of(100) {
            *byte = b'N';
        } else if draw().is_multiple_of(2) {
            *byte = byte.to_ascii_lowercase();
        }
    }
    measure("mixed-n", &data, data.len(), 31);
    for (i, byte) in data.iter_mut().enumerate() {
        *byte = b"AT"[i % 2];
    }
    measure("repeat", &data, data.len(), 32);
}
