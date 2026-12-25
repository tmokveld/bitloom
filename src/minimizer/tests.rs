use super::lanes::{CHUNK, MAX_W, PER};
use super::{CanonicalMinimizerScanner, Error, MinimizerScanner};
use crate::dna::{PackedDna, PackedDnaView, Record};
use crate::kmer::tests::oracle::{opposite, pack, random, record};
use crate::kmer::{DnaKmer, Strand};

/// Shapes that both scanners support, with every way to hold a word and windows
/// around the size of a vector.
const SHAPES: [(usize, usize); 13] = [
    (1, 1),
    (3, 3),
    (5, 7),
    (15, 11),
    (16, 8),
    (16, 16),
    (17, 1),
    (17, 9),
    (19, 5),
    (21, 11),
    (31, 19),
    (32, 2),
    (32, 32),
];

// The definition from the module documentation. Hashes come from the spelling of
// each k-mer, windows are searched one by one. Nothing here is shared with the
// loop, not even the constants.
fn rank(halves: [u64; 2]) -> u64 {
    let modulus = 1u64 << 32;
    let [low, high] = halves;
    let x = (low ^ 0x5bd1_e995) * 0x9e37_79b1 % modulus;
    ((x ^ high) * 0x85eb_ca77 % modulus) >> 16
}

/// The code of a spelling as its last 16 bases and those before.
fn halves(bases: &[u8]) -> Option<[u64; 2]> {
    let (high, low) = bases.split_at(bases.len().saturating_sub(16));
    Some([pack(low)?, pack(high)?])
}

fn expected(text: &[u8], k: usize, w: usize, canonical: bool) -> Vec<usize> {
    let rank = |bases: &[u8]| {
        let mut x = halves(bases)?;
        if canonical {
            let y = halves(&opposite(bases))?;
            x = [x[0].min(y[0]), x[1].min(y[1])];
        }
        Some(rank(x))
    };
    let ranks: Vec<_> = text.windows(k).map(rank).collect();
    let mut starts: Vec<usize> = Vec::new();
    for (first, window) in ranks.windows(w).enumerate() {
        let Some(window) = window.iter().copied().collect::<Option<Vec<_>>>() else {
            continue;
        };
        let least = window.iter().min().unwrap();
        let bases = &text[first..first + k + w - 1];
        let high = bases.iter().filter(|x| b"GTgt".contains(x)).count();
        let at = if canonical && 2 * high < bases.len() {
            window.iter().rposition(|x| x == least)
        } else {
            window.iter().position(|x| x == least)
        };
        let start = first + at.unwrap();
        if starts.last() != Some(&start) {
            starts.push(start);
        }
    }
    starts
}

struct Scanners(MinimizerScanner, Option<CanonicalMinimizerScanner>);

impl Scanners {
    fn new(k: usize, w: usize) -> Self {
        let canonical = CanonicalMinimizerScanner::new(k, w);
        assert_eq!(canonical.is_ok(), (k + w).is_multiple_of(2));
        Self(MinimizerScanner::new(k, w).unwrap(), canonical.ok())
    }

    /// Compare all hits of one record with those of `text`, from the loop with lanes
    /// and, if the record is short, from the one without.
    fn check(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        for price in [0, 1 << 16] {
            self.0.0.selector.price = price;
            if let Some(scanner) = &mut self.1 {
                scanner.0.selector.price = price;
            }
            self.check_loop(record, text, want);
        }
    }

    fn check_loop(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        let (k, w) = (self.0.k(), self.0.w());
        let context = || format!("k {k}, w {w}, {} bases, {record:.60?}", text.len());
        let narrow = |starts: &[usize]| starts.iter().map(|x| *x as u32).collect::<Vec<_>>();
        let word = |start: usize| DnaKmer::encode(&text[start..start + k]).unwrap();

        let mut starts = Vec::new();
        self.0.scan(record, |start, x| {
            assert_eq!(x, word(start));
            starts.push(start);
        });
        assert_eq!(starts, want[0], "forward, {}", context());
        // Earlier contents remain.
        let mut starts = vec![7];
        self.0.positions(record, &mut starts);
        assert_eq!(starts[0], 7);
        assert_eq!(starts[1..], narrow(&want[0]), "forward, {}", context());

        let Some(scanner) = &mut self.1 else { return };
        let mut starts = Vec::new();
        scanner.scan(record, |start, key, strand| {
            assert_eq!((key, strand), word(start).canonical());
            starts.push(start);
        });
        assert_eq!(starts, want[1], "canonical, {}", context());
        let mut starts = Vec::new();
        scanner.positions(record, &mut starts);
        assert_eq!(starts, narrow(&want[1]), "canonical, {}", context());
    }

    /// Compare ASCII and packed input with the definition.
    fn check_text(&mut self, text: &[u8]) {
        let (k, w) = (self.0.k(), self.0.w());
        let want = [
            expected(text, k, w, false),
            match self.1 {
                Some(_) => expected(text, k, w, true),
                None => Vec::new(),
            },
        ];
        self.check(text.into(), text, &want);
        let packed = PackedDna::encode(text);
        if packed.validity().is_none() {
            self.check(Record::Trusted(text), text, &want);
        }
        self.check((&packed).into(), text, &want);
    }
}

/// Texts with many equal ranks: runs of one base and tandem repeats.
fn repeats(draw: &mut impl FnMut() -> usize, len: usize) -> Vec<u8> {
    let mut text = record(draw, len, 0);
    let mut start = 0;
    while start < len {
        let (unit, end) = (1 + draw() % 9, len.min(start + 20 + draw() % 200));
        for i in start + unit..end {
            text[i] = text[i - unit];
        }
        start = end + draw() % 50;
    }
    text
}

#[test]
fn lengths_and_shapes() {
    let mut draw = random(0x6d2b_79f5);
    for (k, w) in SHAPES {
        let mut scanners = Scanners::new(k, w);
        // Up to several groups of windows in each stretch.
        let last = k + w + 8 * 20;
        for len in 0..last {
            // All lengths around the first windows and one in three after them.
            if len > k + w + 20 && len % 3 != 0 {
                continue;
            }
            let text = record(&mut draw, len, 0);
            scanners.check_text(&text);
            scanners.check_text(&repeats(&mut draw, len));
        }
    }
}

#[test]
fn every_length_of_kmer_and_window() {
    let mut draw = random(0x1b87_3593);
    for k in 1..=32 {
        for w in [1, 2, 7, 8, 9, 10] {
            Scanners::new(k, w).check_text(&repeats(&mut draw, 300));
        }
    }
    for w in (1..=40).chain([63, 64, 65, 127, 128, MAX_W - 1, MAX_W]) {
        for k in [3, 16, 17] {
            Scanners::new(k, w).check_text(&repeats(&mut draw, 3 * w + 200));
        }
    }
}

#[test]
fn breaks() {
    let mut draw = random(0x85eb_ca6b);
    for (k, w) in SHAPES {
        let mut scanners = Scanners::new(k, w);
        let len = 2 * (k + w) + 70;
        let clean = record(&mut draw, len, 0);
        for at in 0..len {
            let mut text = clean.clone();
            text[at] = b'N';
            scanners.check_text(&text);
        }
        for breaks in [1, 4, 30] {
            for _ in 0..8 {
                let len = draw() % 700;
                scanners.check_text(&record(&mut draw, len, breaks));
            }
        }
        scanners.check_text(&[b'N'; 300]);
    }
}

// The smallest rank there is must not hide a break in the same window. That shows
// only where every window of its k-mer has a break.
#[test]
fn rank_zero_between_breaks() {
    let mut draw = random(0x9e37_79b9);
    let mut buffer = [0; 32];
    let word = DnaKmer::from_bits(0x5bd1_e995, 16).unwrap();
    let word = word.decode(&mut buffer);
    for (k, w) in [(16, 8), (17, 9)] {
        let mut scanners = Scanners::new(k, w);
        let (start, end) = (60, 60 + k);
        // Few or many G and T around it, for both ways to settle ties.
        for bases in [b"AC", b"GT"] {
            let mut text: Vec<_> = (0..120).map(|_| bases[draw() % 2]).collect();
            text[start..end].fill(b'A');
            text[end - 16..end].copy_from_slice(word);
            for canonical in [false, true] {
                assert!(expected(&text, k, w, canonical).contains(&start));
            }
            for before in 1..=w {
                for after in 0..w {
                    let mut text = text.clone();
                    text[start - before] = b'N';
                    text[end + after] = b'N';
                    scanners.check_text(&text);
                }
            }
        }
    }
}

#[test]
fn chunks() {
    let mut draw = random(0xc2b2_ae35);
    // The last selects every k-mer.
    for (k, w) in [(5, 7), (21, 11), (17, 1)] {
        let mut scanners = Scanners::new(k, w);
        let span = k + w - 1;
        // The longest record for the loop without lanes and one more window.
        for windows in [PER, PER + 1] {
            scanners.check_text(&repeats(&mut draw, windows + span - 1));
        }
        // The last window of a chunk, the first of the next and a few more.
        for windows in [CHUNK - 1, CHUNK, CHUNK + 1, CHUNK + 9, 2 * CHUNK + 1] {
            scanners.check_text(&repeats(&mut draw, windows + span - 1));
        }
        // A break in one chunk only, near its end and near the start of the next.
        for at in [
            CHUNK - 1,
            CHUNK + span - 2,
            CHUNK + span - 1,
            CHUNK + span + 40,
        ] {
            let mut text = record(&mut draw, 2 * CHUNK + 300, 0);
            text[at] = b'-';
            scanners.check_text(&text);
        }
        // One start for many windows on both sides of a seam.
        let mut text = vec![b'A'; CHUNK + 500];
        text[CHUNK + 5..CHUNK + 5 + k].copy_from_slice(&record(&mut draw, k, 0));
        scanners.check_text(&text);
    }
}

#[test]
fn views_at_every_offset() {
    let mut draw = random(0x27d4_eb2f);
    let text = {
        let mut text = repeats(&mut draw, 420);
        text[200] = b'N';
        text[203] = b'N';
        text
    };
    let whole = PackedDna::encode(&text);
    for (k, w) in [(3, 3), (15, 11), (21, 11), (32, 2)] {
        let mut scanners = Scanners::new(k, w);
        for start in 0..12 {
            // With breaks, without them and with breaks right outside.
            for range in [
                start..400 + start,
                start..190 + start.min(10),
                204..390 + start,
            ] {
                let part = &text[range.clone()];
                let want = [false, true]
                    .map(|both| expected(part, k, w, both && (k + w).is_multiple_of(2)));
                scanners.check(whole.view().slice(range).unwrap().into(), part, &want);
            }
        }
        // Planes with origins of their own, a pair across two bytes, other digits
        // under clear flags and set bits around the view.
        let part = &text[150..330];
        let want = [false, true].map(|both| expected(part, k, w, both));
        for dp in 0..8 {
            for dv in 0..8 {
                let mut payload = vec![u8::MAX; (dp + 2 * part.len()).div_ceil(8)];
                let mut validity = vec![u8::MAX; (dv + part.len()).div_ceil(8)];
                for (i, base) in part.iter().enumerate() {
                    let digit = b"ACGT".iter().position(|x| *x == base.to_ascii_uppercase());
                    let digit = digit.unwrap_or(i % 4);
                    for (bit, value) in [(dp + 2 * i, digit >> 1), (dp + 2 * i + 1, digit & 1)] {
                        payload[bit / 8] &= !(usize::from(value == 0) << (7 - bit % 8)) as u8;
                    }
                    if *base == b'N' {
                        validity[(dv + i) / 8] &= !(1 << ((dv + i) % 8));
                    }
                }
                let flags = Some((&validity[..], dv));
                let view = PackedDnaView::from_parts((&payload, dp), flags, part.len());
                scanners.check(view.unwrap().into(), part, &want);
            }
        }
    }
}

#[test]
fn both_strands_agree() {
    let mut draw = random(0x1656_67b1);
    for (k, w) in SHAPES {
        let mut scanner = CanonicalMinimizerScanner::new(k, w).unwrap();
        for breaks in [0, 1] {
            let mut text = repeats(&mut draw, 2000);
            if breaks > 0 {
                text[700] = b'N';
            }
            let mut forward = Vec::new();
            scanner.scan(&text, |start, key, strand| {
                forward.push((start, key, strand))
            });
            let mut reverse = Vec::new();
            scanner.scan(&opposite(&text), |start, key, strand| {
                let strand = match strand {
                    Strand::Forward => Strand::Reverse,
                    Strand::Reverse => Strand::Forward,
                    Strand::Palindrome => Strand::Palindrome,
                };
                reverse.push((text.len() - k - start, key, strand));
            });
            reverse.reverse();
            assert_eq!(forward, reverse, "k {k}, w {w}");
        }
    }
}

#[cfg(target_pointer_width = "64")]
#[test]
#[should_panic(expected = "at most u32::MAX bases")]
fn positions_need_32_bits() {
    let len = u32::MAX as usize + 1;
    // Zero pages, which nothing reads.
    let payload = vec![0; len / 4];
    let view = PackedDnaView::from_parts((&payload, 0), None, len).unwrap();
    let mut scanner = MinimizerScanner::new(21, 11).unwrap();
    scanner.positions(view, &mut Vec::new());
}

// Selected k-mers may be stored, so they must not change from version to version.
#[test]
fn order_is_fixed() {
    let text = b"GATTACACATTAGCCGTATCGGATCCTTGACAGTACGGTTAACCGATCGTAGCTAGGCTTAACGGCAT";
    let mut starts = [Vec::new(), Vec::new()];
    MinimizerScanner::new(21, 11)
        .unwrap()
        .positions(text, &mut starts[0]);
    CanonicalMinimizerScanner::new(21, 11)
        .unwrap()
        .positions(text, &mut starts[1]);
    let forward = vec![3, 11, 22, 23, 25, 27, 33, 41];
    let canonical = vec![2, 11, 19, 25, 35, 37, 41];
    assert_eq!(starts, [forward, canonical]);
}

#[test]
fn shapes_are_checked() {
    let forward = |k, w| MinimizerScanner::new(k, w).err();
    let canonical = |k, w| CanonicalMinimizerScanner::new(k, w).err();
    for k in [0, 33, 256 + 21, usize::MAX] {
        assert_eq!(forward(k, 11), Some(Error::InvalidLength { k }));
        assert_eq!(canonical(k, 0), Some(Error::InvalidLength { k }));
    }
    for w in [0, MAX_W + 1, 65536 + 11, usize::MAX] {
        assert_eq!(forward(21, w), Some(Error::InvalidWindow { w }));
        assert_eq!(canonical(21, w), Some(Error::InvalidWindow { w }));
    }
    assert_eq!(forward(15, 10), None);
    assert_eq!(canonical(15, 10), Some(Error::EvenWindow { k: 15, w: 10 }));
    assert!(
        Error::EvenWindow { k: 15, w: 10 }
            .to_string()
            .contains("odd")
    );

    let scanner = CanonicalMinimizerScanner::new(31, 19).unwrap();
    let copy = scanner.clone();
    assert_eq!((copy.k(), copy.w()), (31, 19));
    assert_eq!(
        format!("{copy:?}"),
        "CanonicalMinimizerScanner { k: 31, w: 19, .. }"
    );
    fn threads<T: Send + Sync>(_: T) {}
    threads(scanner);
}
