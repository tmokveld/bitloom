use super::oracle::{self, code, opposite};
use crate::dna::{PackedDna, Record};
use crate::format::{AcgtLsb, AcgtMsb, ActgLsb, ActgMsb, Format};
use crate::kmer::{Block, CodeScanner, DnaKmer, Strand};
use crate::window::SHORT;

type Hit = (usize, u64, u64);

fn expected<F: Format>(text: &[u8], k: usize) -> Vec<Hit> {
    let windows = text.windows(k).enumerate();
    windows
        .filter_map(|(i, w)| Some((i, code::<F>(w)?, code::<F>(&opposite(w))?)))
        .collect()
}

fn canonical((pos, f, r): Hit) -> (usize, u64, Strand) {
    match f.cmp(&r) {
        std::cmp::Ordering::Less => (pos, f, Strand::Forward),
        std::cmp::Ordering::Equal => (pos, f, Strand::Palindrome),
        std::cmp::Ordering::Greater => (pos, r, Strand::Reverse),
    }
}

// All six scans against the same ordered hits. The callbacks stay calls. The
// scans would otherwise compile them again for every k and start in a tile.
fn check<F: Format>(record: Record<'_>, want: &[Hit], k: usize) {
    let scanner = CodeScanner::new(k).unwrap().format::<F>();
    let forward: Vec<_> = want.iter().map(|h| (h.0, h.1)).collect();
    let keys: Vec<_> = want.iter().map(|&h| canonical(h)).collect();

    let mut got = Vec::new();
    scanner.scan(
        record,
        #[inline(never)]
        |i, f| got.push((i, f)),
    );
    assert_eq!(got, forward, "scan k={k}");
    let mut got = Vec::new();
    scanner.scan_both(
        record,
        #[inline(never)]
        |i, f, r| got.push((i, f, r)),
    );
    assert_eq!(got, want, "scan_both k={k}");
    let mut got = Vec::new();
    scanner.scan_canonical(
        record,
        #[inline(never)]
        |i, key, strand| got.push((i, key, strand)),
    );
    assert_eq!(got, keys, "scan_canonical k={k}");

    let mut got = Vec::new();
    let mut next = 0;
    scanner.blocks(
        record,
        #[inline(never)]
        |block| {
            assert!(block.start() >= next && block.live() != 0);
            next = block.start() + Block::LANES;
            got.extend(block.hits());
            let mut dense = [0; Block::LANES];
            let n = block.compact(&mut dense);
            assert!(block.hits().map(|h| h.1).eq(dense[..n].iter().copied()));
        },
    );
    assert_eq!(got, forward, "blocks k={k}");
    let mut got = Vec::new();
    scanner.blocks_both(
        record,
        #[inline(never)]
        |a, b| {
            assert_eq!((a.start(), a.live()), (b.start(), b.live()));
            got.extend(a.hits().zip(b.hits()).map(|((i, f), (_, r))| (i, f, r)));
        },
    );
    assert_eq!(got, want, "blocks_both k={k}");
    let mut got = Vec::new();
    scanner.blocks_canonical(
        record,
        #[inline(never)]
        |block| got.extend(block.hits()),
    );
    assert!(got.iter().copied().eq(keys.iter().map(|h| (h.0, h.1))));
}

fn every_input<F: Format>(text: &[u8], k: usize) {
    let want = expected::<F>(text, k);
    check::<F>(text.into(), &want, k);
    let dna = PackedDna::encode(text);
    check::<F>((&dna).into(), &want, k);
    if text.iter().all(|b| b"ACGTacgt".contains(b)) {
        check::<F>(Record::Trusted(text), &want, k);
        check::<F>((&PackedDna::encode_trusted(text)).into(), &want, k);
    }
}

fn every_format(text: &[u8], k: usize) {
    every_input::<AcgtMsb>(text, k);
    every_input::<AcgtLsb>(text, k);
    every_input::<ActgMsb>(text, k);
    every_input::<ActgLsb>(text, k);
}

#[test]
fn formats_inputs_and_lengths() {
    let mut draw = oracle::random(0x3c6e_f372);
    for k in 1..=32 {
        for len in [0, k - 1, k, k + 1, 31 + k, 32 + k, 63, 64, 65, 96, 129] {
            let breaks = [0, 0, 3, 40][draw() % 4];
            every_format(&oracle::record(&mut draw, len, breaks), k);
        }
        // On both sides of the limit for short records.
        for len in [SHORT + k - 1, SHORT + k, SHORT + k + 1, SHORT + 32 + k, 300] {
            let breaks = [0, 0, 3, 40][draw() % 4];
            every_format(&oracle::record(&mut draw, len, breaks), k);
        }
    }
}

#[test]
fn buffers_meet_without_a_seam() {
    let mut draw = oracle::random(0x1f83_d9ab);
    for k in [1, 4, 16, 21, 28, 29, 30, 31, 32] {
        for len in [1023 + k, 1024 + k, 1055 + k, 1056 + k, 2047 + k, 2200] {
            for breaks in [0, 1, 40] {
                every_format(&oracle::record(&mut draw, len, breaks), k);
            }
        }
    }
}

#[test]
fn a_constant_k_changes_nothing() {
    // Long enough for whole and partial tiles, and a short record.
    let mut draw = oracle::random(0x9b05_688c);
    let text = oracle::record(&mut draw, 3 * SHORT, 97);
    for text in [&text[..], &text[..SHORT / 2]] {
        for k in 1..=32 {
            let scanner = CodeScanner::new(k).unwrap();
            let mut got = Vec::new();
            scanner.specialize(
                #[inline(always)]
                |scanner| {
                    assert_eq!(scanner.k(), k);
                    scanner.scan_both(
                        text,
                        #[inline(never)]
                        |i, f, r| got.push((i, f, r)),
                    );
                },
            );
            assert_eq!(got, expected::<AcgtMsb>(text, k), "k={k}");
        }
    }
}

#[test]
fn one_break_at_every_offset() {
    let mut draw = oracle::random(0x510e_527f);
    let short = oracle::record(&mut draw, 131, 0);
    let long = oracle::record(&mut draw, 1130, 0);
    // The ends of the long record and the seam between its buffers.
    let offsets = (0..40).chain(980..1130);
    let texts = [
        (short, (0..131).collect()),
        (long, offsets.collect::<Vec<_>>()),
    ];
    for k in [1, 2, 15, 16, 17, 29, 30, 31, 32] {
        for (clean, offsets) in &texts {
            for &i in offsets {
                let mut text = clean.clone();
                text[i] = b"N\0\xffu-"[i % 5];
                every_input::<AcgtMsb>(&text, k);
                every_input::<ActgLsb>(&text, k);
            }
        }
    }
}

#[test]
fn untrusted_bytes_never_panic_as_trusted() {
    let bytes: Vec<u8> = (0..=255).cycle().take(700).collect();
    for k in [1, 21, 32] {
        let mut n = 0;
        CodeScanner::new(k).unwrap().scan(
            Record::Trusted(&bytes),
            #[inline(never)]
            |_, _| n += 1,
        );
        assert_eq!(n, bytes.len() + 1 - k);
    }
}

fn round_trip<F: Format>(word: DnaKmer, text: &[u8]) {
    assert_eq!(word.code::<F>(), code::<F>(text).unwrap());
    assert_eq!(
        DnaKmer::from_code::<F>(word.code::<F>(), word.k()),
        Ok(word)
    );
}

#[test]
fn word_operations_match_spellings() {
    let mut draw = oracle::random(0x9b05_688c);
    let mut words = Vec::new();
    for round in 0..640 {
        let text = oracle::record(&mut draw, 1 + round % 32, 0).to_ascii_uppercase();
        let word = DnaKmer::encode(&text).unwrap();
        round_trip::<AcgtMsb>(word, &text);
        round_trip::<AcgtLsb>(word, &text);
        round_trip::<ActgMsb>(word, &text);
        round_trip::<ActgLsb>(word, &text);
        let mirror: Vec<u8> = text.iter().rev().copied().collect();
        assert_eq!(word.reverse(), DnaKmer::encode(&mirror).unwrap());
        assert_eq!(
            word.complement(),
            DnaKmer::encode(&opposite(&mirror)).unwrap()
        );
        assert_eq!(word.complement().reverse(), word.reverse_complement());
        let bases: Vec<_> = (0..=text.len()).map_while(|i| word.base(i)).collect();
        assert_eq!(bases, text);
        assert_eq!(word.base(usize::MAX), None);
        words.push((text, word));
    }
    for (a, x) in &words[..160] {
        for (b, y) in &words {
            assert_eq!(x.cmp(y), a.cmp(b));
        }
    }
}
