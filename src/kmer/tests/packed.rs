use super::{DnaKmerScanner, Error, Ordering, Strand, enumerate, oracle};
use crate::dna::{PackedDna, PackedDnaView};
use crate::kmer::{scan_packed, scan_packed_both, scan_packed_canonical};

// Both scanners must match the same complete, ordered byte-window stream.
fn check(view: PackedDnaView<'_>, ascii: &[u8], k: usize) {
    let upper = ascii.to_ascii_uppercase();
    let expected: Vec<_> = oracle::windows(&upper, k)
        .map(|(pos, f)| {
            let bases = &upper[pos..pos + k];
            let rc = oracle::reverse_complement(bases);
            let r = oracle::pack(&rc).unwrap();
            let (key, strand) = match bases.cmp(&rc) {
                Ordering::Less => (f, Strand::Forward),
                Ordering::Greater => (r, Strand::Reverse),
                Ordering::Equal => (f, Strand::Palindrome),
            };
            (pos, f, r, key, strand)
        })
        .collect();
    let mut scanner = DnaKmerScanner::new(k).unwrap();
    for packed in [false, true] {
        let mut answers = expected.iter();
        let forward = |i, w: crate::kmer::DnaKmer| {
            let &(pos, f, ..) = answers.next().unwrap();
            assert_eq!((i, w.k(), w.bits()), (pos, k, f));
        };
        if packed {
            scan_packed(view, k, forward).unwrap();
        } else {
            scanner.scan(ascii, forward);
        }
        assert_eq!(answers.next(), None);
        answers = expected.iter();
        let both = |i, a: crate::kmer::DnaKmer, b: crate::kmer::DnaKmer| {
            let &(pos, f, r, ..) = answers.next().unwrap();
            assert_eq!((i, a.k(), a.bits(), b.k(), b.bits()), (pos, k, f, k, r));
        };
        if packed {
            scan_packed_both(view, k, both).unwrap();
        } else {
            scanner.scan_both(ascii, both);
        }
        assert_eq!(answers.next(), None);
        answers = expected.iter();
        let canonical = |i, w: crate::kmer::DnaKmer, s| {
            let &(pos, _, _, key, strand) = answers.next().unwrap();
            assert_eq!((i, w.k(), w.bits(), s), (pos, k, key, strand));
        };
        if packed {
            scan_packed_canonical(view, k, canonical).unwrap();
        } else {
            scanner.scan_canonical(ascii, canonical);
        }
        assert_eq!(answers.next(), None);
    }
}

#[test]
fn widths_checked_before_empty_or_nonempty_scan() {
    for dna in [PackedDna::default(), PackedDna::encode(&[b'T'; 64])] {
        for k in [0, 33, 64, 256, usize::MAX] {
            let error = Err(Error::InvalidLength { k });
            assert_eq!(scan_packed(dna.view(), k, |_, _| unreachable!()), error);
            assert_eq!(
                scan_packed_both(dna.view(), k, |_, _, _| unreachable!()),
                error
            );
            assert_eq!(
                scan_packed_canonical(dna.view(), k, |_, _, _| unreachable!()),
                error
            );
        }
    }
}

#[test]
fn exhaustive_short_records() {
    for len in 0..=5 {
        enumerate(&mut [0; 5][..len], b"ACgtN", |s| {
            let dna = PackedDna::encode(s);
            for k in 1..=len + 1 {
                check(dna.view(), s, k);
            }
        });
    }
}

#[test]
fn randomized_adjacent_nested_views_all_widths() {
    let mut state = 0x836e_1b89u32;
    let mut draw = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as usize
    };
    for round in 0..64 {
        let mut bytes: [u8; 307] = std::array::from_fn(|_| b"ACGTacgt"[draw() % 8]);
        for b in &mut bytes {
            if draw() % 256 < [0, 3, 17, 100][round % 4] {
                *b = draw() as u8;
            }
        }
        let dna = PackedDna::encode(&bytes);
        let a = draw() % 59;
        let b = bytes.len() - draw() % 49;
        let mid = draw() % (b - a + 1);
        let outer = dna.view().slice(a..b).unwrap();
        for range in [0..mid, mid..b - a] {
            let view = outer.slice(range.clone()).unwrap();
            for k in 1..=32 {
                check(view, &bytes[a..b][range.clone()], k);
            }
        }
    }
}

#[test]
fn shared_bytes_guards_breaks_and_full_width() {
    let mut bytes = vec![b'T'; 8192 + 69];
    bytes[35..68].fill(b'a');
    bytes[128..4096].as_chunks_mut::<2>().0.fill(*b"At");
    for (i, byte) in (0..=255u8).enumerate() {
        bytes[4094 + i] = byte;
    }
    bytes[8193] = b'N';
    let dna = PackedDna::encode(&bytes);
    let empty_runs = PackedDna::encode(&[b'N'; 129]);
    for k in 1..=32 {
        check(empty_runs.view(), &[b'N'; 129], k);
        check(
            dna.view().slice(1..bytes.len() - 2).unwrap(),
            &bytes[1..bytes.len() - 2],
            k,
        );
        for start in 0..8 {
            for n in [0, 1, k - 1, k, k + 1, 31, 32, 33, 63, 64, 65, 95 + k % 32] {
                let span = start..start + n;
                check(dna.view().slice(span.clone()).unwrap(), &bytes[span], k);
            }
        }
    }
}

#[test]
fn independent_bit_origins_no_padding_and_poisoned_neighbors() {
    // Write individual bits from spellings. Leave invalid digits AND all
    // surrounding bits set. The final physical byte is the last byte supplied.
    let mut bytes: [u8; 133] = std::array::from_fn(|i| b"AGCatTg"[i % 7]);
    bytes[63] = 0;
    bytes[65] = 255;
    for p in 16..24 {
        for v in 8..16 {
            let mut payload = [0xffu8; 37];
            let mut validity = [0xffu8; 19];
            for (i, byte) in bytes.iter().enumerate() {
                let pair = match byte.to_ascii_uppercase() {
                    b'A' => [false, false],
                    b'C' => [false, true],
                    b'G' => [true, false],
                    b'T' => [true, true],
                    _ => {
                        validity[(v + i) / 8] -= 2u8.pow(((v + i) % 8) as u32);
                        continue;
                    }
                };
                for (j, one) in pair.into_iter().enumerate() {
                    let bit = p + 2 * i + j;
                    if !one {
                        payload[bit / 8] -= 2u8.pow((7 - bit % 8) as u32);
                    }
                }
            }
            for n in [0usize, 1, 29, 30, 31, 32, 33, 63, 64, 65, 97, 133] {
                let view = PackedDnaView::from_parts(
                    (&payload[..(p + 2 * n).div_ceil(8)], p),
                    Some((&validity[..(v + n).div_ceil(8)], v)),
                    n,
                )
                .unwrap();
                for (i, &b) in bytes[..n].iter().enumerate() {
                    let expected = if b.is_ascii_alphabetic() {
                        b.to_ascii_uppercase()
                    } else {
                        b'N'
                    };
                    assert_eq!(view.get(i), Some(expected));
                }
                let mut words = view.words();
                for chunk in bytes[..n].chunks(32) {
                    let mut f = 0;
                    let mut valid = 0;
                    for (j, &b) in chunk.iter().enumerate() {
                        let digit = oracle::pack(&[b]);
                        f += digit.unwrap_or(3) * 4u64.pow(31 - j as u32);
                        if digit.is_some() {
                            valid += 2u32.pow(j as u32);
                        }
                    }
                    assert_eq!(words.next(), Some((f, valid)));
                }
                assert_eq!(words.next(), None);
                if n == 133 {
                    for k in 1..=32 {
                        check(view, &bytes, k);
                    }
                    check(view.slice(7..104).unwrap(), &bytes[7..104], 32);
                } else {
                    check(view, &bytes[..n], 32);
                }
            }
        }
    }
}
