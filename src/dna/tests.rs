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
        let bytes: [u8; 64] = std::array::from_fn(|i| seed.wrapping_add((i * 17) as u8));
        dna.repack(&bytes);
        check_image(&dna, &bytes);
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
