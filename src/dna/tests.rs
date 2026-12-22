use super::{PackedDna, PackedDnaView};

fn normalized(byte: u8) -> u8 {
    match byte.to_ascii_uppercase() {
        b @ (b'A' | b'C' | b'G' | b'T') => b,
        _ => b'N',
    }
}

fn check(view: PackedDnaView<'_>, input: &[u8]) {
    assert_eq!(view.len(), input.len());
    assert_eq!(view.is_empty(), input.is_empty());
    let mut buf = vec![0xcc; input.len() + 1];
    let expected: Vec<_> = input.iter().copied().map(normalized).collect();
    assert_eq!(view.decode(&mut buf).unwrap(), expected);
    assert_eq!(buf[input.len()], 0xcc);
    if !input.is_empty() {
        buf.fill(0xcc);
        assert!(view.decode(&mut buf[..input.len() - 1]).is_none());
        assert!(buf.iter().all(|&b| b == 0xcc));
    }
    for (i, &b) in expected.iter().enumerate() {
        assert_eq!(view.get(i), Some(b));
        assert_eq!(view.is_valid(i), b != b'N');
    }
    for i in [input.len(), usize::MAX] {
        assert_eq!(view.get(i), None);
        assert!(!view.is_valid(i));
    }
}

fn check_image(dna: &PackedDna, input: &[u8]) {
    assert_eq!(dna.len(), input.len());
    assert_eq!(dna.is_empty(), input.is_empty());
    let mut codes = vec![0u8; input.len().div_ceil(4)];
    let mut bits = vec![0u8; input.len().div_ceil(8)];
    let mut broken = false;
    for (i, &b) in input.iter().enumerate() {
        if let Some(digit) = b"ACGT".iter().position(|&x| x == normalized(b)) {
            codes[i / 4] += digit as u8 * [64, 16, 4, 1][i % 4];
            bits[i / 8] += 2u8.pow((i % 8) as u32);
        } else {
            broken = true;
        }
    }
    assert_eq!(dna.payload(), codes);
    assert_eq!(dna.validity(), broken.then_some(bits.as_slice()));
    check(dna.view(), input);
    let restored = PackedDnaView::from_parts(
        (dna.payload(), 0),
        dna.validity().map(|v| (v, 0)),
        dna.len(),
    )
    .unwrap();
    check(restored, input);
}

#[test]
fn every_byte_in_every_lane_and_partial_word() {
    let mut dna = PackedDna::default();
    for seed in 0..=255u8 {
        // A block of 128, one of 32 and a tail.
        let bytes: [u8; 175] = std::array::from_fn(|i| seed.wrapping_add((i * 17) as u8));
        dna.repack(&bytes);
        check_image(&dna, &bytes);
        every_format(&bytes);
    }
    let mut bytes: [u8; 130] = std::array::from_fn(|i| b"AtgcCatG"[i % 8]);
    for n in 0..=bytes.len() {
        dna.repack(&bytes[..n]);
        check_image(&dna, &bytes[..n]);
        if n != 0 {
            let old = bytes[n - 1];
            bytes[n - 1] = 0xff;
            dna.repack(&bytes[..n]);
            check_image(&dna, &bytes[..n]);
            bytes[n - 1] = old;
        }
    }
    for record in [b"aCgTN\0\xfftC".as_slice(), &[b'N'; 97], b"A", b"AN", b""] {
        dna.repack(record);
        check_image(&dna, record);
    }
}

#[test]
fn breaks_across_full_blocks_and_overlapping_tails() {
    let mut dna = PackedDna::default();
    let mut bytes: [u8; 191] = std::array::from_fn(|i| b"tGCaCT"[i % 6]);
    for n in 128..=bytes.len() {
        for i in [0, 63, 64, 127, n - 32, n - 1] {
            let old = bytes[i];
            bytes[i] = 0xff;
            dna.repack(&bytes[..n]);
            check_image(&dna, &bytes[..n]);
            bytes[i] = old;
        }
        dna.repack(&bytes[..n]);
        check_image(&dna, &bytes[..n]);
    }
}

#[test]
fn nested_ranges_are_relative_and_bounded() {
    let input = b"tttACGNaTg?GtcTT";
    let dna = PackedDna::encode(input);
    let root = dna.view();
    for a in 0..=input.len() {
        for b in a..=input.len() {
            let outer = root.slice(a..b).unwrap();
            for i in 0..=b - a {
                for j in i..=b - a {
                    check(outer.slice(i..j).unwrap(), &input[a + i..a + j]);
                }
            }
            assert!(outer.slice(0..b - a + 1).is_none());
            assert!(outer.slice(b - a + 1..b - a + 1).is_none());
            assert!(outer.slice(usize::MAX..usize::MAX).is_none());
            assert!(outer.slice((b - a + 1)..0).is_none());
        }
    }
}

#[test]
fn external_bounds_split_pairs_and_hidden_digits() {
    let bytes = [0xff, 0x7f];
    let part = |p, v, n| PackedDnaView::from_parts((&bytes, p), Some((&[0x40], v)), n);
    check(part(7, 6, 2).unwrap(), b"GN");
    check(part(16, 8, 0).unwrap(), b"");
    check(part(15, 7, 0).unwrap(), b"");
    for (p, v, n) in [
        (17, 0, 0),
        (0, 9, 0),
        (15, 0, 1),
        (14, 8, 1),
        (7, 0, 5),
        (0, 7, 2),
        (usize::MAX, 0, 1),
        (0, usize::MAX, 1),
        (0, 0, usize::MAX),
        (4, 0, usize::MAX / 2),
    ] {
        assert!(part(p, v, n).is_none());
    }
    assert!(PackedDnaView::from_parts((&[0], 0), Some((&[], 0)), 1).is_none());
    check(
        PackedDnaView::from_parts((&bytes, 7), None, 4).unwrap(),
        b"GTTT",
    );
}

fn formats<F: crate::format::Format>(text: &[u8]) {
    use super::{pack_codes, pack_codes_trusted};
    use crate::kmer::tests::oracle::code;
    let n = text.len();
    let (mut codes, mut valid) = (vec![0xa5; n.div_ceil(4)], vec![0x5a; n.div_ceil(8)]);
    let clean = pack_codes::<F>(text, &mut codes, &mut valid);
    assert_eq!(clean, text.iter().all(|b| code::<F>(&[*b]).is_some()));
    for (i, four) in text.chunks(4).enumerate() {
        // A break has code zero, as have the pairs after the end.
        let bases = [0, 1, 2, 3].map(|j| match four.get(j) {
            Some(b) if code::<F>(&[*b]).is_some() => *b,
            _ => b'A',
        });
        assert_eq!(u64::from(codes[i]), code::<F>(&bases).unwrap());
    }
    for i in 0..8 * valid.len() {
        let live = text.get(i).is_some_and(|b| code::<F>(&[*b]).is_some());
        assert_eq!(valid[i / 8] >> (i % 8) & 1 != 0, live);
    }
    let dna = PackedDna::encode(text);
    assert_eq!(
        PackedDna::from_codes::<F>(&codes, Some(&valid), n),
        Some(dna.clone())
    );
    // Neither the unused bits nor the digits of breaks may leak through.
    let mut noisy = (codes.clone(), valid.clone());
    for i in 0..4 * codes.len() {
        if i >= n || valid[i / 8] >> (i % 8) & 1 == 0 {
            let place = if crate::format::lsb::<F>() {
                i % 4
            } else {
                3 - i % 4
            };
            noisy.0[i / 4] |= 3 << (2 * place);
        }
    }
    if !n.is_multiple_of(8) {
        noisy.1[n / 8] |= 0xff << (n % 8);
    }
    assert_eq!(
        PackedDna::from_codes::<F>(&noisy.0, Some(&noisy.1), n),
        Some(dna.clone())
    );
    if clean {
        let mut trusted = vec![0xa5; n.div_ceil(4)];
        pack_codes_trusted::<F>(text, &mut trusted);
        assert_eq!(trusted, codes);
        assert_eq!(
            PackedDna::from_codes::<F>(&codes, None, n),
            Some(dna.clone())
        );
        assert_eq!(PackedDna::encode_trusted(text), dna);
    }
    if n > 0 {
        let short = &codes[..codes.len() - 1];
        assert_eq!(PackedDna::from_codes::<F>(short, None, n), None);
        let short = &valid[..valid.len() - 1];
        assert_eq!(PackedDna::from_codes::<F>(&codes, Some(short), n), None);
    }
}

fn every_format(text: &[u8]) {
    use crate::format::{AcgtLsb, AcgtMsb, ActgLsb, ActgMsb};
    formats::<AcgtMsb>(text);
    formats::<AcgtLsb>(text);
    formats::<ActgMsb>(text);
    formats::<ActgLsb>(text);
}

#[test]
fn codes_in_every_format() {
    use crate::kmer::tests::oracle::{random, record};
    let mut draw = random(0x428a_2f98);
    for len in (0..=140).chain([255, 256, 257, 1000]) {
        for breaks in [0, 6, 120] {
            every_format(&record(&mut draw, len, breaks));
        }
    }
    // One break at every offset. The first may start the flags anywhere.
    let mut dna = PackedDna::default();
    let mut text = record(&mut draw, 300, 0);
    for i in 0..text.len() {
        let base = std::mem::replace(&mut text[i], b'N');
        every_format(&text);
        check_image(&PackedDna::encode(&text), &text);
        dna.repack(&text);
        check_image(&dna, &text);
        text[i] = base;
    }
}

#[test]
fn repacking_mixes_trusted_and_checked_records() {
    let mut dna = PackedDna::encode(b"ACNNGTACG");
    dna.repack_trusted(b"ttgca");
    assert_eq!(dna, PackedDna::encode(b"TTGCA"));
    assert_eq!(dna.validity(), None);
    dna.repack(b"N");
    assert_eq!(dna, PackedDna::encode(b"N"));
    dna.repack_trusted(b"");
    assert_eq!(dna, PackedDna::default());
}

#[test]
#[should_panic(expected = "codes has 1 bytes instead of 2")]
fn code_buffers_must_fit() {
    super::pack_codes_trusted::<crate::format::AcgtMsb>(b"ACGTA", &mut [0]);
}
