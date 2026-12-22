use super::{DnaKmerScanner, Ordering, Strand, oracle};

// Compare both callbacks in order, not just the number or sum of keys.
// Determine the orientation from byte spellings, not packed arithmetic.
fn check(scanner: &mut DnaKmerScanner, record: &[u8], k: usize) {
    let mut forward = oracle::windows(record, k);
    scanner.scan(
        record,
        #[inline(never)]
        |pos, word| {
            assert_eq!(word.k(), k);
            assert_eq!(forward.next(), Some((pos, word.bits())), "forward k={k}");
        },
    );
    assert_eq!(forward.next(), None);

    let upper = record.to_ascii_uppercase();
    let mut expected = oracle::windows(record, k);
    scanner.scan_canonical(
        record,
        #[inline(never)]
        |pos, key, strand| {
            let (start, bits) = expected.next().expect("unexpected canonical hit");
            let bases = &upper[start..start + k];
            let reverse = oracle::reverse_complement(bases);
            let (want, direction) = match bases.cmp(&reverse) {
                Ordering::Less => (bits, Strand::Forward),
                Ordering::Greater => (oracle::pack(&reverse).unwrap(), Strand::Reverse),
                Ordering::Equal => (bits, Strand::Palindrome),
            };
            assert_eq!(
                (pos, key.k(), key.bits(), strand),
                (start, k, want, direction)
            );
        },
    );
    assert_eq!(expected.next(), None);
}

#[test]
fn every_byte_in_every_packing_lane() {
    let mut data = [b'a'; 96];
    let mut scan = DnaKmerScanner::new(1).unwrap();
    // Distinct lanes, including bytes with the right low nibble but a
    // wrong full byte. Cycle all 256 inputs through every lane.
    for seed in 0..=255u8 {
        for (i, b) in data[32..64].iter_mut().enumerate() {
            *b = seed.wrapping_add(17u8.wrapping_mul(i as u8));
        }
        check(&mut scan, &data, 1);
    }
}

#[test]
fn every_width_tail_and_break_with_reused_scratch() {
    let mut state = 0x1ad5_d04fu32;
    let data: [u8; 193] = std::array::from_fn(|_| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        b"aCtgGAcT"[state as usize % 8]
    });
    for k in 1..=32 {
        let mut scan = DnaKmerScanner::new(k).unwrap();
        assert_eq!(scan.k(), k);
        for n in [0, k - 1, k, k + 1, 63, 64, 65] {
            check(&mut scan, &data[..n], k);
        }
        for i in 0..64 {
            let mut record = data;
            record[32 + i] = if i % 2 == 0 { 0xff } else { b'N' };
            check(&mut scan, &record[..160 + i % 32], k);
        }
        check(&mut scan, &[b'N'; 97], k);
        check(&mut scan, &[b'T'; 65], k);
    }
}

#[test]
fn mixed_runs_and_sparse_tiles() {
    // Several lifetimes of scratch per record; vary the density of
    // breaks independently of k. Exercise both isolated hits and groups.
    let mut state = 0xa2b3_7ec9u32;
    let mut record = [0; 8437];
    for (i, byte) in record.iter_mut().enumerate() {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        let rate = [0, 1, 5, 17, 63][(i / 163) % 5];
        *byte = if state % 64 < rate {
            (state >> 16) as u8
        } else {
            b"ACGTacgt"[(state >> 8) as usize % 8]
        };
    }
    for k in 1..=32 {
        check(&mut DnaKmerScanner::new(k).unwrap(), &record, k);
    }
}

#[test]
fn chunk_seams_lookahead_and_restarts() {
    const CHUNK: usize = 4096;
    let mut record = [b'A'; 2 * CHUNK + 64];
    record.as_chunks_mut::<2>().0.fill(*b"At");
    record[CHUNK - 33..CHUNK + 32].fill(b't');
    record[2 * CHUNK - 1..=2 * CHUNK].copy_from_slice(b"?\0");
    for k in 1..=32 {
        let mut scan = DnaKmerScanner::new(k).unwrap();
        check(&mut scan, &record, k);
        // No stale validity, lookahead or reverse data from the long call.
        check(&mut scan, &record[..95], k);
        check(&mut scan, &[], k);
        check(&mut scan, &[b'C'; 64], k);
    }
    for k in [1, 15, 16, 31, 32] {
        let mut scan = DnaKmerScanner::new(k).unwrap();
        for starts in [CHUNK - 1, CHUNK, CHUNK + 1] {
            check(&mut scan, &record[..starts + k - 1], k);
        }
    }
}
