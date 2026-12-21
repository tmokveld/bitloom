mod codes;
pub(crate) mod oracle;
mod packed;
mod scanner;

use crate::kmer::{DnaKmer, DnaKmerScanner, DnaKmers, Error, Strand};
use std::cmp::Ordering;

fn check_word(bases: &[u8]) {
    let k = bases.len();
    let upper = bases.to_ascii_uppercase();
    let reverse = oracle::reverse_complement(&upper);
    let word = DnaKmer::encode(bases).unwrap();
    assert_eq!((word.k(), word.bits()), (k, oracle::pack(bases).unwrap()));
    assert_eq!(DnaKmer::from_bits(word.bits(), k), Ok(word));
    let mut buffer = [0xff; 32];
    assert_eq!(word.decode(&mut buffer), upper);
    assert!(buffer[k..].iter().all(|&b| b == 0xff));
    let rc = word.reverse_complement();
    assert_eq!(rc.decode(&mut buffer), reverse);
    assert_eq!(rc.reverse_complement(), word);
    let (key, strand) = match upper.cmp(&reverse) {
        Ordering::Less => (&upper, Strand::Forward),
        Ordering::Greater => (&reverse, Strand::Reverse),
        Ordering::Equal => (&upper, Strand::Palindrome),
    };
    let (actual, orientation) = word.canonical();
    assert_eq!(orientation, strand);
    assert_eq!(actual.decode(&mut buffer), key);
    assert_eq!(rc.canonical().0, actual);
}

fn check_scan(sequence: &[u8], k: usize) {
    let mut scan = DnaKmers::new(sequence, k).unwrap();
    let starts = sequence.len().saturating_sub(k - 1);
    assert_eq!(scan.size_hint(), (0, Some(starts)));
    let mut expected = oracle::windows(sequence, k);
    scan.clone().fold((), |(), (start, word)| {
        assert_eq!(expected.next(), Some((start, word.bits())), "{sequence:?}");
        assert_eq!(word.k(), k);
        assert_eq!(scan.next(), Some((start, word)), "{sequence:?}");
        assert_eq!(scan.size_hint(), (0, Some(starts - start - 1)));
    });
    assert_eq!(expected.next(), None, "{sequence:?}, k={k}");
    assert_eq!(scan.next(), None, "{sequence:?}, k={k}");
    assert_eq!(scan.size_hint(), (0, Some(0)));
    assert_eq!(scan.next(), None);
}

#[test]
fn encoding_rejects_bad_width_before_inspecting_bases() {
    for k in [0, 33, 64, 256, 257, usize::MAX] {
        let error = Error::InvalidLength { k };
        assert_eq!(DnaKmer::from_bits(u64::MAX, k), Err(error));
        assert_eq!(DnaKmers::new(b"", k).unwrap_err(), error);
        assert_eq!(DnaKmerScanner::new(k).unwrap_err(), error);
        if k <= 257 {
            assert_eq!(DnaKmer::encode(&vec![b'N'; k]), Err(error));
        }
    }
    assert_eq!(
        DnaKmer::encode(b"aT\xffN"),
        Err(Error::InvalidBase {
            position: 2,
            byte: 255
        })
    );
}

#[test]
fn encoding_keeps_leading_zeros_and_rejects_padding() {
    assert_ne!(DnaKmer::encode(b"A"), DnaKmer::encode(b"AA"));
    for k in 1..32 {
        let bits = 1u64 << (2 * k);
        assert_eq!(
            DnaKmer::from_bits(bits, k),
            Err(Error::ExcessBits { bits, k })
        );
        let last = DnaKmer::from_bits(bits - 1, k).unwrap();
        assert_eq!(last.to_string(), "T".repeat(k));
    }
    let last = DnaKmer::from_bits(u64::MAX, 32).unwrap();
    assert_eq!(last, DnaKmer::encode(&[b't'; 32]).unwrap());
    assert_eq!(last.reverse_complement().bits(), 0);
    assert_eq!(DnaKmer::from_bits(1 << 63, 32).unwrap().bits(), 1 << 63);
}

#[test]
fn strand_ties_and_full_width_extremes() {
    for k in 1..=32 {
        let mut bases = [b'A'; 32];
        bases[k - 1] = b'C';
        check_word(&bases[..k]);
        bases[..k / 2].fill(b'G');
        bases[k / 2..k].fill(b'C');
        check_word(&bases[..k]);
        let (_, strand) = DnaKmer::encode(&bases[..k]).unwrap().canonical();
        assert_eq!(strand == Strand::Palindrome, k % 2 == 0);
    }
}

#[test]
fn all_bytes_as_bases_and_run_boundaries() {
    for byte in 0..=255 {
        let mut sequence = [b'T'; 65];
        sequence[32] = byte;
        sequence[33..].fill(b'a');
        let word = &sequence[31..34];
        if oracle::pack(word).is_some() {
            check_word(word);
        } else {
            assert_eq!(
                DnaKmer::encode(word),
                Err(Error::InvalidBase { position: 1, byte })
            );
        }
        for k in [1, 2, 31, 32] {
            check_scan(&sequence, k);
        }
    }
}

#[test]
fn rolling_edges_overlaps_and_adjacent_breaks() {
    for k in 1..=32 {
        for n in [0, k - 1, k, k + 1, 2 * k + 1] {
            check_scan(&[b'T'; 65][..n], k);
        }
        check_scan(b"n\0AacgtNnRytgcaUacgt\xff\n", k);
        check_scan(&[b'N'; 80], k);
        let mut sequence = [b'T'; 98];
        sequence[k] = b'N';
        sequence[2 * k] = b'?';
        sequence[2 * k + 1..].fill(b'A');
        check_scan(&sequence, k);
    }
}

#[test]
fn rolling_resumes_after_short_circuit_and_breaks() {
    let mut scan = DnaKmers::new(b"TTA\0NacgT?", 2).unwrap();
    let tie = scan.find(|(_, word)| word.canonical().1 == Strand::Palindrome);
    assert_eq!(tie, Some((1, DnaKmer::encode(b"TA").unwrap())));

    let ac = DnaKmer::encode(b"AC").unwrap();
    let cg = DnaKmer::encode(b"CG").unwrap();
    let mut rest = scan.map(|(start, word)| (start, word.canonical()));
    assert_eq!(rest.next(), Some((5, (ac, Strand::Forward))));
    assert_eq!(rest.next(), Some((6, (cg, Strand::Palindrome))));
    assert_eq!(rest.next(), Some((7, (ac, Strand::Reverse))));
    assert_eq!(rest.next(), None);
}

#[test]
fn fold_from_each_resumable_cursor() {
    let mut bases = [b'T'; 108];
    bases[34..36].copy_from_slice(b"N?");
    bases[36..72].fill(b'a');
    bases[72] = 255;
    bases[73..104].fill(b'G');
    bases[106] = b'N';
    for k in 1..=32 {
        let expected: Vec<_> = oracle::windows(&bases, k).collect();
        let mut iter = DnaKmers::new(&bases, k).unwrap();
        for skipped in 0..=expected.len() {
            let end = iter.clone().fold(skipped, |j, (pos, word)| {
                assert_eq!((pos, word.bits()), expected[j]);
                j + 1
            });
            assert_eq!(end, expected.len());
            assert_eq!(iter.next().is_some(), skipped < expected.len());
        }
        assert_eq!(iter.fold(17, |n, _| n + 1), 17);
    }
}

fn enumerate(bases: &mut [u8], alphabet: &[u8], mut visit: impl FnMut(&[u8])) {
    for mut rank in 0..alphabet.len().pow(bases.len() as u32) {
        for byte in bases.iter_mut() {
            *byte = alphabet[rank % alphabet.len()];
            rank /= alphabet.len();
        }
        visit(bases);
    }
}

#[test]
fn exhaustive_words_and_broken_runs() {
    for len in 1..=7 {
        enumerate(&mut [0; 7][..len], b"ACGT", check_word);
    }
    for len in 0..=6 {
        enumerate(&mut [0; 6][..len], b"aCgTN", |sequence| {
            for k in 1..=len + 1 {
                check_scan(sequence, k);
            }
        });
    }
}

#[test]
fn randomized_differential_all_widths() {
    let mut state = 0x39d8_024b_u32;
    let mut draw = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state
    };
    for round in 0..64 {
        let mut sequence = [0; 256];
        for byte in &mut sequence {
            *byte = b"ACGTacgt"[(draw() % 8) as usize];
        }
        for k in 1..=32 {
            check_word(&sequence[..k]);
        }
        let threshold = [0, 2, 16, 96][round % 4];
        for byte in &mut sequence {
            if draw() % 256 < threshold {
                *byte = draw() as u8;
            }
        }
        for k in 1..=32 {
            check_scan(&sequence, k);
        }
    }
}
