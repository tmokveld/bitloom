#![forbid(unsafe_code)]

use bitloom::dna::{PackedDna, PackedDnaView};
use bitloom::kmer::{
    DnaKmer, DnaKmerScanner, DnaKmers, Strand, scan_packed, scan_packed_both, scan_packed_canonical,
};
use std::cmp::Ordering;
use std::hint::black_box;
use std::time::{Duration, Instant};

const ROUNDS: usize = SCANS.len();
const TARGET: Duration = Duration::from_millis(4);

#[derive(Clone, Copy)]
enum Job {
    Ascii(fn(&[u8], &mut DnaKmerScanner) -> u64),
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

fn both_batch(record: &[u8], scanner: &mut DnaKmerScanner) -> u64 {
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

fn batch(record: &[u8], scanner: &mut DnaKmerScanner) -> u64 {
    let mut sum = 0u64;
    scanner.scan(record, |start, word| {
        sum = sum.wrapping_add(word.bits() ^ start as u64);
    });
    sum
}

fn canonical_batch(record: &[u8], scanner: &mut DnaKmerScanner) -> u64 {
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

// Check complete streams before timing. Read the opposite strand from a
// separately complemented record, not the packed reverse operation.
fn validate(record: &[u8], view: PackedDnaView<'_>, scanner: &mut DnaKmerScanner) -> usize {
    let k = scanner.k();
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

fn measure(name: &str, data: &[u8], record_len: usize, k: usize) {
    let mut scanner = DnaKmerScanner::new(black_box(k)).unwrap();
    let images: Vec<_> = data.chunks(record_len).map(PackedDna::encode).collect();
    let windows: usize = data
        .chunks(record_len)
        .zip(&images)
        .map(|(record, dna)| validate(record, dna.view(), &mut scanner))
        .sum();
    let mut time = |job: Job, passes: usize| {
        let start = Instant::now();
        for _ in 0..passes {
            match job {
                Ascii(scan) => {
                    for record in black_box(data).chunks(record_len) {
                        black_box(scan(record, &mut scanner));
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
    for (i, (operation, job)) in SCANS.iter().enumerate() {
        let mut times = samples.each_ref().map(|row| row[i]);
        times.sort_unstable();
        let seconds = times[ROUNDS / 2].as_secs_f64() / passes[i] as f64;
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
