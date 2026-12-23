use super::scan::STEP;
use super::slices::STARTS;
use super::{Error, Mask, SpacedScanner, StrandPolicy};
use crate::dna::{PackedDna, Record};
use crate::format::{AcgtLsb, AcgtMsb, ActgLsb, ActgMsb, Format};
use crate::kmer::Strand;
use crate::kmer::tests::oracle::{self, code, opposite};

type Hit = (usize, usize, Option<u64>, Option<u64>);

// Copy out the kept characters. Nothing here knows about words, planes or
// strands beyond reversing the window's spelling.
fn pick(pattern: &str, window: &[u8]) -> Vec<u8> {
    let kept = pattern.bytes().zip(window).filter(|(m, _)| *m == b'1');
    kept.map(|(_, b)| *b).collect()
}

fn expected<F: Format>(patterns: &[&str], text: &[u8]) -> Vec<Hit> {
    let mut hits = Vec::new();
    for pos in 0..text.len() {
        for (id, pattern) in patterns.iter().enumerate() {
            let Some(window) = text.get(pos..pos + pattern.len()) else {
                continue;
            };
            let forward = code::<F>(&pick(pattern, window));
            let reverse = code::<F>(&pick(pattern, &opposite(window)));
            if forward.is_some() || reverse.is_some() {
                hits.push((pos, id, forward, reverse));
            }
        }
    }
    hits
}

fn canonical(hits: &[Hit], policy: StrandPolicy) -> Vec<(usize, usize, u64, Strand)> {
    let choose = |&(pos, id, f, r): &Hit| {
        let (key, strand) = match (f, r) {
            (Some(f), Some(r)) if f < r => (f, Strand::Forward),
            (Some(f), Some(r)) if f > r => (r, Strand::Reverse),
            (Some(f), Some(_)) => (f, Strand::Palindrome),
            _ if policy == StrandPolicy::Both => return None,
            (Some(f), None) => (f, Strand::Forward),
            (_, r) => (r?, Strand::Reverse),
        };
        Some((pos, id, key, strand))
    };
    hits.iter().filter_map(choose).collect()
}

fn check<F: Format>(scanner: &SpacedScanner<F>, record: Record<'_>, want: &[Hit]) {
    let forward: Vec<_> = want.iter().filter_map(|h| Some((h.0, h.1, h.2?))).collect();
    let mut got = Vec::new();
    scanner.scan(record, |i, id, f| got.push((i, id, f)));
    assert_eq!(got, forward, "scan");
    let mut got = Vec::new();
    scanner.scan_both(record, |i, id, f, r| got.push((i, id, f, r)));
    assert_eq!(got, want, "scan_both");

    // Blocks group starts by mask, so restore the order of the scan. Those of
    // each mask are in order.
    let mut ends = vec![0; scanner.masks().len()];
    let mut after = |id: usize, start| {
        assert!(start >= core::mem::replace(&mut ends[id], start + 8));
    };
    let mut got = Vec::new();
    scanner.blocks(record, |id, block| {
        assert_ne!(block.live(), 0);
        after(id, block.start());
        got.extend(block.hits().map(|(i, f)| (i, id, f)));
    });
    got.sort();
    assert_eq!(got, forward, "blocks");
    let mut got = Vec::new();
    ends.fill(0);
    let mut after = |id: usize, start| {
        assert!(start >= core::mem::replace(&mut ends[id], start + 8));
    };
    scanner.blocks_both(record, |id, a, b| {
        assert_eq!(a.start(), b.start());
        after(id, a.start());
        for j in 0..8 {
            let lane = |x: &crate::kmer::Block| (x.live() >> j & 1 != 0).then(|| x.codes()[j]);
            if lane(a).or(lane(b)).is_some() {
                got.push((a.start() + j, id, lane(a), lane(b)));
            }
        }
    });
    got.sort();
    assert_eq!(got, want, "blocks_both");

    for policy in [StrandPolicy::Both, StrandPolicy::Either] {
        let keys = canonical(want, policy);
        let mut got = Vec::new();
        scanner.scan_canonical(record, policy, |i, id, key, s| got.push((i, id, key, s)));
        assert_eq!(got, keys, "scan_canonical {policy:?}");
        let mut got = Vec::new();
        scanner.blocks_canonical(record, policy, |id, block| {
            assert_ne!(block.live(), 0);
            got.extend(block.hits().map(|(i, key)| (i, id, key)));
        });
        got.sort();
        assert!(got.iter().copied().eq(keys.iter().map(|h| (h.0, h.1, h.2))));
    }
}

fn every_input<F: Format>(patterns: &[&str], text: &[u8]) {
    for scanner in every_way::<F>(patterns) {
        inputs(&scanner, patterns, text);
    }
}

// The scanner that this CPU gets, and the others that the build has.
fn every_way<F: Format>(patterns: &[&str]) -> Vec<SpacedScanner<F>> {
    let scanner = SpacedScanner::new(patterns).unwrap().format::<F>();
    #[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2"))]
    return vec![scanner.clone().extracting(true), scanner.extracting(false)];
    #[cfg(not(all(feature = "simd", target_arch = "x86_64", target_feature = "bmi2")))]
    vec![scanner]
}

fn inputs<F: Format>(scanner: &SpacedScanner<F>, patterns: &[&str], text: &[u8]) {
    let want = expected::<F>(patterns, text);
    check(scanner, text.into(), &want);
    let dna = PackedDna::encode(text);
    check(scanner, (&dna).into(), &want);
    if text.iter().all(|b| b"ACGTacgt".contains(b)) {
        check(scanner, Record::Trusted(text), &want);
    }
    // A view with both planes at an odd origin.
    let cut = 3.min(text.len());
    let view = dna.view().slice(cut..text.len()).unwrap();
    check(scanner, view.into(), &expected::<F>(patterns, &text[cut..]));
}

fn every_format(patterns: &[&str], text: &[u8]) {
    every_input::<AcgtMsb>(patterns, text);
    every_input::<AcgtLsb>(patterns, text);
    every_input::<ActgMsb>(patterns, text);
    every_input::<ActgLsb>(patterns, text);
}

fn pattern(draw: &mut impl FnMut() -> usize, span: usize, weight: usize) -> String {
    let mut mask = vec![b'0'; span];
    for _ in 0..weight {
        mask[draw() % span] = b'1';
    }
    String::from_utf8(mask).unwrap()
}

#[test]
fn every_short_mask_on_every_short_record() {
    let mut masks = Vec::new();
    for span in 1..=4 {
        for bits in 1..1 << span {
            masks.push(format!("{bits:0span$b}"));
        }
    }
    let masks: Vec<&str> = masks.iter().map(String::as_str).collect();
    for len in 0..=5u32 {
        for index in 0..5usize.pow(len) {
            let digit = |i| b"AcGTN"[index / 5usize.pow(i) % 5];
            let text: Vec<u8> = (0..len).map(digit).collect();
            for scanner in every_way::<AcgtMsb>(&masks) {
                check(
                    &scanner,
                    text.as_slice().into(),
                    &expected::<AcgtMsb>(&masks, &text),
                );
            }
        }
    }
}

#[test]
fn random_masks_spans_and_breaks() {
    let mut draw = oracle::random(0xbb67_ae85);
    for span in [
        1, 2, 7, 15, 16, 17, 28, 29, 30, 31, 32, 33, 34, 47, 63, 64, 65, 96, 97, 130,
    ] {
        for (round, breaks) in [0, 2, 9, 60].into_iter().enumerate() {
            let weight = 1 + draw() % 32;
            let mask = pattern(&mut draw, span, weight);
            let len = span + [0, 1, 31, 90 + draw() % 90][round];
            every_format(&[&mask], &oracle::record(&mut draw, len, breaks));
        }
    }
}

#[test]
fn sets_with_mixed_spans_duplicates_and_many_masks() {
    let mut draw = oracle::random(0xa54f_f53a);
    for (count, widest) in [
        (2, 32),
        (3, 32),
        (4, 90),
        (9, 31),
        (16, 40),
        (17, 32),
        (21, 70),
        // Around the 64 masks whose hits share a word.
        (64, 31),
        (65, 31),
        (130, 12),
    ] {
        let mut masks: Vec<String> = Vec::new();
        for i in 0..count {
            if i % 5 == 4 {
                masks.push(masks[i - 3].clone());
            } else {
                let span = 1 + draw() % widest;
                masks.push(pattern(&mut draw, span, 22));
            }
        }
        let masks: Vec<&str> = masks.iter().map(String::as_str).collect();
        for breaks in [0, 4, 30] {
            every_input::<AcgtMsb>(&masks, &oracle::record(&mut draw, 230, breaks));
            every_input::<AcgtLsb>(&masks, &oracle::record(&mut draw, 77, breaks));
        }
    }
}

#[test]
fn sets_of_masks_that_fit_a_word() {
    // Spans up to 32, whose windows one word holds, with skipped bases at
    // either end, all 32 bases kept, and one to nine masks. The records end
    // around a tile of 32 starts and around the 1024 starts of a chunk.
    let full = "1".repeat(32);
    let ends = format!("1{}1", "0".repeat(30));
    let masks = [
        "1101110111011010111011010110111",
        full.as_str(),
        "00110100",
        ends.as_str(),
        "0111011011101101011011110110100",
        "1",
        "10111011101101011011110110111011",
        "011101110110101111011011011100",
        "11110110101101110101110111011",
    ];
    let mut draw = oracle::random(0x428a_2f98);
    for count in 1..=masks.len() {
        let masks = &masks[masks.len() - count..];
        for len in [0, 1, 27, 28, 31, 32, 33, 62, 63, 64, 65, 95, 160] {
            for breaks in [0, 1, 5] {
                every_format(masks, &oracle::record(&mut draw, len, breaks));
            }
        }
    }
    // Larger sets go through eight masks at a time and then the rest, which has
    // its own loop for each length.
    for count in 10..=16 {
        let masks: Vec<&str> = masks.iter().copied().cycle().take(count).collect();
        for breaks in [0, 1] {
            every_format(&masks, &oracle::record(&mut draw, 130, breaks));
        }
    }
    for starts in [1023, 1024, 1025] {
        every_input::<AcgtMsb>(&masks, &oracle::record(&mut draw, starts + 31, 0));
        every_input::<ActgLsb>(&masks, &oracle::record(&mut draw, starts + 31, 3));
    }
    every_input::<ActgMsb>(&masks, &oracle::record(&mut draw, 2049 + 31, 3));
}

#[test]
fn one_break_under_a_set_at_every_position() {
    // Around the end of a chunk of 1024 starts, and at the end of the record.
    let mut draw = oracle::random(0x7137_4491);
    let masks = [
        "1101",
        "0010110",
        "1111011101110010111001011011111",
        "10010",
    ];
    for (len, breaks) in [(100, 0..100), (1080, 1020..1060)] {
        let clean = oracle::record(&mut draw, len, 0);
        for i in breaks {
            let mut text = clean.clone();
            text[i] = b'n';
            every_input::<AcgtMsb>(&masks, &text);
        }
    }
}

#[test]
fn one_break_under_every_position() {
    let mut draw = oracle::random(0x1f83_d9ab);
    let clean = oracle::record(&mut draw, 150, 0);
    let wide = "110010000000000000000000000000000000000000110100001";
    for mask in ["1101", "0010110", "1111011101110010111001011011111", wide] {
        for i in 0..clean.len() {
            let mut text = clean.clone();
            text[i] = b'n';
            every_input::<AcgtMsb>(&[mask], &text);
        }
    }
}

#[test]
fn buffers_meet_without_a_seam() {
    // Starts just before and after a buffer moves on. It does so at `STEP`
    // unless the longest mask is wider, as the last one is.
    let mut draw = oracle::random(0x510e_527f);
    for span in [4, 32, STARTS + 1, STEP + STARTS / 2] {
        let mask = pattern(&mut draw, span, 24);
        let step = STEP.max(span).next_multiple_of(STARTS);
        for starts in [step - 1, step, step + 1, step + STARTS, step + STARTS + 1] {
            for breaks in [0, 1] {
                let text = oracle::record(&mut draw, starts + span - 1, breaks);
                every_input::<AcgtMsb>(&["1101", &mask], &text);
                every_input::<ActgLsb>(&[&mask], &text);
            }
        }
    }
}

#[test]
fn one_break_around_a_buffer_seam() {
    let mut draw = oracle::random(0xa54f_f53a);
    let mask = pattern(&mut draw, 40, 24);
    let clean = oracle::record(&mut draw, STEP + STARTS, 0);
    for i in STEP - 4..STEP + 44 {
        let mut text = clean.clone();
        text[i] = b'n';
        every_input::<AcgtMsb>(&[&mask], &text);
    }
}

#[test]
fn chunk_seams_of_wide_windows() {
    let mut draw = oracle::random(0x5be0_cd19);
    let wide = pattern(&mut draw, 140, 32);
    let masks = ["1101", wide.as_str()];
    for len in [4095, 4096, 4097, 4096 + 139, 4096 + 140, 8192 + 200] {
        every_input::<AcgtMsb>(&masks, &oracle::record(&mut draw, len, 1));
    }
}

#[test]
fn strands_exchange_on_the_reverse_complement() {
    let mut draw = oracle::random(0x6a09_e667);
    for span in [5, 31, 32, 50] {
        let mask = pattern(&mut draw, span, 20);
        let scanner = SpacedScanner::new([&mask]).unwrap();
        let text = oracle::record(&mut draw, 300, 5);
        let collect = |text: &[u8]| {
            let mut hits = Vec::new();
            scanner.scan_both(text, |pos, _, f, r| hits.push((pos, f, r)));
            hits
        };
        let mirrored: Vec<_> = collect(&opposite(&text))
            .into_iter()
            .rev()
            .map(|(pos, f, r)| (text.len() - span - pos, r, f))
            .collect();
        assert_eq!(collect(&text), mirrored);
    }
}

#[test]
fn full_weight_equals_contiguous_words() {
    let mut draw = oracle::random(0x3c6e_f372);
    let text = oracle::record(&mut draw, 500, 3);
    for k in [1, 21, 32] {
        let mut spaced = Vec::new();
        let scanner = SpacedScanner::new(["1".repeat(k)]).unwrap();
        scanner.scan_both(&text, |pos, _, f, r| {
            spaced.push((pos, f.unwrap(), r.unwrap()))
        });
        let mut words = Vec::new();
        let scanner = crate::kmer::CodeScanner::new(k).unwrap();
        scanner.scan_both(&text, |pos, f, r| words.push((pos, f, r)));
        assert_eq!(spaced, words);
    }
}

#[test]
fn masks_parse_print_encode_and_decode() {
    assert_eq!(Mask::new(""), Err(Error::EmptyMask));
    assert_eq!(Mask::new("0*0"), Err(Error::NoBases));
    let invalid = |position, byte| Err(Error::InvalidMask { position, byte });
    assert_eq!(Mask::new("10201"), invalid(2, b'2'));
    assert_eq!(Mask::new([b'1', 0xff]), invalid(1, 0xff));
    let weight = 33;
    assert_eq!(
        Mask::new("1".repeat(33)),
        Err(Error::TooManyBases { weight })
    );
    assert_eq!(SpacedScanner::new([""; 0]).err(), Some(Error::NoMasks));
    assert!(SpacedScanner::new(["1", "x"]).is_err());

    let mask = Mask::new("*1011").unwrap();
    assert_eq!(mask.to_string(), "01011");
    assert_eq!(format!("{mask:>7}"), "  01011");
    assert_eq!(mask.reversed().to_string(), "11010");
    assert!(!mask.is_symmetric() && !Mask::new("10").unwrap().is_symmetric());
    assert!(
        ["1", "1001", "010", "11011"]
            .iter()
            .all(|m| Mask::new(m).unwrap().is_symmetric())
    );
    let word = mask.encode(b"NcNgT").unwrap();
    assert_eq!(word.to_string(), "CGT");
    assert_eq!(mask.decode(word).unwrap(), "-C-GT");
    assert_eq!(Mask::new("1").unwrap().decode(word), None);
    let position = 3;
    assert_eq!(
        mask.encode(b"ACGNA"),
        Err(Error::InvalidBase {
            position,
            byte: b'N'
        })
    );
    assert_eq!(
        mask.encode(b"ACG"),
        Err(Error::WindowLength { len: 3, span: 5 })
    );
}

#[test]
fn a_sparse_mask_far_wider_than_the_record_tail() {
    // Only the ends are kept, 70,000 positions apart.
    let mut mask = vec![b'0'; 70_001];
    (mask[0], mask[70_000]) = (b'1', b'1');
    let mut draw = oracle::random(0xcafe_f00d);
    let text = oracle::record(&mut draw, 70_101, 6);
    let scanner = SpacedScanner::new([&mask]).unwrap();
    let digit = |i: usize| code::<AcgtMsb>(&text[i..=i]);
    let want: Vec<_> = (0..101)
        .filter_map(|i| Some((i, digit(i)? * 4 + digit(i + 70_000)?)))
        .collect();
    let dna = PackedDna::encode(&text);
    for record in [Record::Ascii(&text), Record::from(&dna)] {
        let mut got = Vec::new();
        scanner.scan(record, |pos, _, code| got.push((pos, code)));
        assert_eq!(got, want);
    }
}
