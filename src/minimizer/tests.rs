use super::{CanonicalMinimizerScanner, Error, MinimizerScanner};
use crate::dna::{PackedDna, PackedDnaView, Record};
use crate::kmer::tests::oracle::{opposite, random, record};
use crate::kmer::{DnaKmer, Strand};
use crate::select::oracle::{self, planes, repeats};
use crate::select::{CHUNK, MAX_W, PER};
use core::cmp::Ordering;

/// Every way to hold a word, windows around the size of a vector, and odd and even
/// numbers of bases per window.
const SHAPES: [(usize, usize); 31] = [
    (1, 1),
    (1, 2),
    (2, 3),
    (3, 3),
    (4, 1),
    (5, 6),
    (5, 7),
    (15, 10),
    (15, 11),
    (16, 8),
    (16, 9),
    (16, 16),
    (17, 1),
    (17, 9),
    (17, 10),
    (19, 5),
    (19, 10),
    (21, 11),
    (31, 19),
    (31, 40),
    (32, 2),
    (32, 32),
    // More where k-mers have parts: up to 14 of them, and above 16 bases each.
    (6, 1),
    (7, 2),
    (10, 5),
    (11, 6),
    (31, 4),
    (31, 9),
    (31, 11),
    (32, 14),
    (32, 15),
];

/// Whether k-mers are ranked by their parts.
const ORDERS: [bool; 2] = [false, true];

/// The ranks of all k-mers: the smallest of their parts. These have the fewest bases, but
/// at least five, with which one can start at every `w`th base and the last one ends the
/// k-mer.
fn ranks(text: &[u8], k: usize, w: usize, canonical: bool, modulo: bool) -> Vec<Option<u64>> {
    let fits = |t: &usize| (k - t).is_multiple_of(w);
    let t = if modulo {
        (5..k).find(fits).unwrap_or(k)
    } else {
        k
    };
    let parts: Vec<_> = text
        .windows(t)
        .map(|x| oracle::rank(x, canonical))
        .collect();
    let kmers = text.windows(k).enumerate().map(|(start, bases)| {
        // A break can be between the parts.
        let whole = bases.iter().all(|x| b"ACGTacgt".contains(x));
        let parts = parts[start..=start + k - t].iter().step_by(w);
        parts.copied().min()?.filter(|_| whole)
    });
    kmers.collect()
}

pub(crate) fn expected(
    text: &[u8],
    (k, w): (usize, usize),
    canonical: bool,
    modulo: bool,
) -> Vec<usize> {
    let ranks = ranks(text, k, w, canonical, modulo);
    let mut starts: Vec<usize> = Vec::new();
    for (first, window) in ranks.windows(w).enumerate() {
        let Some(window) = window.iter().copied().collect::<Option<Vec<_>>>() else {
            continue;
        };
        let least = window.iter().min().unwrap();
        let bases = text[first..first + k + w - 1].to_ascii_uppercase();
        let high = bases.iter().filter(|x| b"GT".contains(x)).count();
        let left = match (2 * high).cmp(&bases.len()) {
            Ordering::Less => false,
            Ordering::Equal => bases <= opposite(&bases),
            Ordering::Greater => true,
        };
        let at = if canonical && !left {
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

fn canonical(k: usize, w: usize, modulo: bool) -> CanonicalMinimizerScanner {
    let new = if modulo {
        CanonicalMinimizerScanner::modulo
    } else {
        CanonicalMinimizerScanner::new
    };
    new(k, w).unwrap()
}

struct Scanners(MinimizerScanner, CanonicalMinimizerScanner, bool);

impl Scanners {
    fn new((k, w): (usize, usize), modulo: bool) -> Self {
        let new = if modulo {
            MinimizerScanner::modulo
        } else {
            MinimizerScanner::new
        };
        Self(new(k, w).unwrap(), canonical(k, w, modulo), modulo)
    }

    fn expected(&self, text: &[u8]) -> [Vec<usize>; 2] {
        let shape = (self.0.k(), self.0.w());
        [false, true].map(|canonical| expected(text, shape, canonical, self.2))
    }

    /// Compare all hits of one record with those of `text`, from the loop with lanes
    /// and, if the record is short, from the one without.
    fn check(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        for price in [0, 1 << 16] {
            self.0.0.selector.price = Some(price);
            self.1.0.selector.price = Some(price);
            self.check_loop(record, text, want);
        }
    }

    fn check_loop(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        let (k, w) = (self.0.k(), self.0.w());
        let context = || {
            format!(
                "k {k}, w {w}, modulo {}, {} bases, {record:.60?}",
                self.2,
                text.len()
            )
        };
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
        let added = self.0.append_positions(record, &mut starts).unwrap();
        assert_eq!(added, narrow(&want[0]), "forward, {}", context());
        assert_eq!(starts[0], 7);
        assert_eq!(starts.len(), 1 + want[0].len());

        let mut starts = Vec::new();
        self.1.scan(record, |start, key, strand| {
            assert_eq!((key, strand), word(start).canonical());
            starts.push(start);
        });
        assert_eq!(starts, want[1], "canonical, {}", context());
        let mut starts = vec![7];
        let added = self.1.append_positions(record, &mut starts).unwrap();
        assert_eq!(added, narrow(&want[1]), "canonical, {}", context());
        assert_eq!(starts[0], 7);
        assert_eq!(starts.len(), 1 + want[1].len());
    }

    /// Compare ASCII and packed input with the definition.
    fn check_text(&mut self, text: &[u8]) {
        let want = self.expected(text);
        self.check(text.into(), text, &want);
        let packed = PackedDna::encode(text);
        if packed.validity().is_none() {
            self.check(Record::Trusted(text), text, &want);
        }
        self.check((&packed).into(), text, &want);
    }
}

/// Every shape, and once more with parts if its k-mers have several.
fn shapes(shapes: &[(usize, usize)]) -> Vec<((usize, usize), bool)> {
    let both = |&shape| ORDERS.map(|modulo| (shape, modulo));
    let all = shapes.iter().flat_map(both);
    all.filter(|((k, w), modulo)| !modulo || *k >= w + 5)
        .collect()
}

#[test]
fn lengths_and_shapes() {
    let mut draw = random(0x6d2b_79f5);
    for ((k, w), modulo) in shapes(&SHAPES) {
        let mut scanners = Scanners::new((k, w), modulo);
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
            Scanners::new((k, w), false).check_text(&repeats(&mut draw, 300));
        }
        // All that have parts, and one more.
        for w in 1..=k.max(6) - 4 {
            Scanners::new((k, w), true).check_text(&repeats(&mut draw, 300));
        }
    }
    for w in (1..=40).chain([63, 64, 65, 127, 128, MAX_W - 1, MAX_W]) {
        for k in [3, 16, 17] {
            for modulo in ORDERS {
                Scanners::new((k, w), modulo).check_text(&repeats(&mut draw, 3 * w + 200));
            }
        }
    }
}

#[test]
fn breaks() {
    let mut draw = random(0x85eb_ca6b);
    for ((k, w), modulo) in shapes(&SHAPES) {
        let mut scanners = Scanners::new((k, w), modulo);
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
    // In the last two it is one of two parts, which have 16 and 17 bases.
    for (k, w, modulo) in [
        (16, 8, false),
        (17, 9, false),
        (31, 15, true),
        (32, 15, true),
    ] {
        let mut scanners = Scanners::new((k, w), modulo);
        let (start, end) = (60, 60 + k);
        // Few or many G and T around it, for both ways to settle ties.
        for bases in [b"AC", b"GT"] {
            let mut text: Vec<_> = (0..120).map(|_| bases[draw() % 2]).collect();
            text[start..end].fill(b'A');
            text[end - 16..end].copy_from_slice(word);
            assert!(scanners.expected(&text).iter().all(|x| x.contains(&start)));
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
    for ((k, w), modulo) in shapes(&[(5, 7), (15, 10), (21, 11), (17, 1), (32, 15)]) {
        let mut scanners = Scanners::new((k, w), modulo);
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
    for (shape, modulo) in shapes(&[(3, 3), (15, 10), (15, 11), (21, 11), (32, 2)]) {
        let mut scanners = Scanners::new(shape, modulo);
        for start in 0..12 {
            // With breaks, without them and with breaks right outside.
            for range in [
                start..400 + start,
                start..190 + start.min(10),
                204..390 + start,
            ] {
                let part = &text[range.clone()];
                let want = scanners.expected(part);
                scanners.check(whole.view().slice(range).unwrap().into(), part, &want);
            }
        }
        // Planes with origins of their own.
        let part = &text[150..330];
        let want = scanners.expected(part);
        for dp in 0..8 {
            for dv in 0..8 {
                let (payload, validity) = planes(part, dp, dv);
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
    for ((k, w), modulo) in shapes(&SHAPES) {
        let mut scanner = canonical(k, w, modulo);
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
                    Strand::Tie => Strand::Tie,
                };
                reverse.push((text.len() - k - start, key, strand));
            });
            reverse.reverse();
            // Only a window that is its own reverse complement can select another
            // start, with the same key.
            let mut windows = text.windows(k + w - 1);
            if !windows.any(|x| opposite(x).eq_ignore_ascii_case(x)) {
                assert_eq!(forward, reverse, "k {k}, w {w}");
            }
            let keys = [forward, reverse].map(|hits| {
                let mut keys: Vec<_> = hits.into_iter().map(|(_, key, _)| key).collect();
                keys.dedup();
                keys
            });
            assert_eq!(keys[0], keys[1], "k {k}, w {w}");
        }
    }
}

// As many G and T as A and C, equal k-mers, and a window that differs from its
// reverse complement in one pair of bases or in none.
#[test]
fn draws_at_every_depth() {
    let mut draw = random(0x52dc_e729);
    // The comparison takes 32 pairs at a time. Two shapes leave one for the end.
    let shapes = shapes(&[
        (1, 2),
        (4, 5),
        (15, 10),
        (16, 49),
        (3, 64),
        (5, 62),
        (19, 50),
        (31, 100),
        (5, MAX_W),
        // With parts of 5, 11 and 17 bases.
        (15, 2),
        (31, 10),
        (32, 15),
    ]);
    for ((k, w), modulo) in shapes {
        let mut scanners = Scanners::new((k, w), modulo);
        let half = (k + w - 1) / 2;
        // Few different k-mers, so that some are equal.
        for unit in [b"AT", b"AC"] {
            let mut text: Vec<_> = (0..half).map(|i| unit[i % 2]).collect();
            text.extend(opposite(&text));
            assert!(opposite(&text) == text);
            let mut differ = 0;
            for depth in 0..=half {
                for pair in [b"AG", b"GA", b"CT", b"TC"] {
                    let mut text = text.clone();
                    if depth < half {
                        text[depth] = pair[0];
                        text[2 * half - 1 - depth] = pair[1];
                    }
                    let forward = expected(&text, (k, w), true, modulo);
                    let mut other = expected(&opposite(&text), (k, w), true, modulo);
                    other.iter_mut().for_each(|start| *start = w - 1 - *start);
                    differ += usize::from(forward != other);
                    scanners.check_text(&text);
                    // Next to other windows, in another lane or past the first chunk.
                    let before = record(&mut draw, 1 + depth % 70, 0);
                    let after = record(&mut draw, 90, 0);
                    scanners.check_text(&[before, text, after].concat());
                }
            }
            // The one that is its own reverse complement, if it has equal k-mers.
            assert!(differ <= 4);
        }
    }
}

#[cfg(target_pointer_width = "64")]
#[test]
fn positions_need_32_bits() {
    let len = u32::MAX as usize + 1;
    // Zero pages, which nothing reads.
    let payload = vec![0; len / 4];
    let view = PackedDnaView::from_parts((&payload, 0), None, len).unwrap();
    let mut out = vec![7];
    let mut scanner = MinimizerScanner::new(21, 11).unwrap();
    let error = Err(super::RecordTooLong { len });
    assert_eq!(scanner.append_positions(view, &mut out), error);
    assert_eq!(out, [7]);
    let mut syncmer = crate::syncmer::CanonicalSyncmerScanner::closed(9, 5).unwrap();
    assert_eq!(syncmer.append_positions(view, &mut out), error);
    assert_eq!(out, [7]);
    assert_eq!(scanner.append_positions(b"N", &mut out).unwrap(), &[]);
    assert_eq!(out, [7]);
}

// Selected k-mers may be stored, so they must not change from version to version.
#[test]
fn order_is_fixed() {
    let text = b"GATTACACATTAGCCGTATCGGATCCTTGACAGTACGGTTAACCGATCGTAGCTAGGCTTAACGGCAT";
    let mut starts = [Vec::new(), Vec::new()];
    MinimizerScanner::new(21, 11)
        .unwrap()
        .append_positions(text, &mut starts[0])
        .unwrap();
    CanonicalMinimizerScanner::new(21, 11)
        .unwrap()
        .append_positions(text, &mut starts[1])
        .unwrap();
    let forward = vec![3, 11, 22, 23, 25, 27, 33, 41];
    let canonical = vec![2, 11, 19, 25, 35, 37, 41];
    assert_eq!(starts, [forward, canonical]);

    let mut starts = [Vec::new(), Vec::new()];
    MinimizerScanner::modulo(21, 11)
        .unwrap()
        .append_positions(text, &mut starts[0])
        .unwrap();
    CanonicalMinimizerScanner::modulo(21, 11)
        .unwrap()
        .append_positions(text, &mut starts[1])
        .unwrap();
    let forward = vec![4, 12, 23, 24, 31, 40, 41];
    let canonical = vec![9, 12, 23, 28, 39, 40, 41];
    assert_eq!(starts, [forward, canonical]);

    // An even number of bases per window, with equal k-mers in draws: some take the
    // leftmost, some the rightmost, some are their own reverse complement.
    let text = [
        &b"GATTACACAT"[..],
        &b"AG".repeat(15),
        b"CCATTGACC",
        &b"CT".repeat(14),
        b"GGAC",
        &b"AT".repeat(13),
        b"GCCGTACG",
    ];
    let mut starts = Vec::new();
    CanonicalMinimizerScanner::new(15, 10)
        .unwrap()
        .append_positions(&text.concat(), &mut starts)
        .unwrap();
    let canonical = [
        9, 11, 13, 15, 17, 27, 33, 37, 46, 55, 57, 59, 61, 55, 64, 71, 73, 76, 80, 81, 82, 83, 93,
    ];
    assert_eq!(starts, canonical);

    let mut starts = Vec::new();
    CanonicalMinimizerScanner::modulo(15, 10)
        .unwrap()
        .append_positions(&text.concat(), &mut starts)
        .unwrap();
    let canonical = [
        3, 6, 7, 8, 10, 12, 14, 16, 18, 27, 28, 37, 47, 48, 58, 60, 62, 63, 65, 69, 79, 80, 81, 82,
        83, 93, 94, 95, 96,
    ];
    assert_eq!(starts, canonical);
}

#[test]
fn shapes_are_checked() {
    let forward = |k, w| {
        let error = MinimizerScanner::new(k, w).err();
        assert_eq!(MinimizerScanner::modulo(k, w).err(), error);
        error
    };
    let canonical = |k, w| {
        let error = CanonicalMinimizerScanner::new(k, w).err();
        assert_eq!(CanonicalMinimizerScanner::modulo(k, w).err(), error);
        error
    };
    for k in [0, 33, 256 + 21, usize::MAX] {
        assert_eq!(forward(k, 11), Some(Error::InvalidLength { k }));
        assert_eq!(canonical(k, 0), Some(Error::InvalidLength { k }));
    }
    for w in [0, MAX_W + 1, 65536 + 11, usize::MAX] {
        assert_eq!(forward(21, w), Some(Error::InvalidWindow { w }));
        assert_eq!(canonical(21, w), Some(Error::InvalidWindow { w }));
    }
    assert_eq!(forward(15, 10), None);
    assert_eq!(canonical(15, 10), None);

    let scanner = CanonicalMinimizerScanner::new(31, 19).unwrap();
    let copy = scanner.clone();
    assert_eq!((copy.k(), copy.w()), (31, 19));
    assert_eq!(
        format!("{copy:?}"),
        "CanonicalMinimizerScanner { k: 31, w: 19, t: 31, .. }"
    );
    let copy = CanonicalMinimizerScanner::modulo(31, 19).unwrap().clone();
    assert_eq!(
        format!("{copy:?}"),
        "CanonicalMinimizerScanner { k: 31, w: 19, t: 12, .. }"
    );
    fn threads<T: Send + Sync>(_: T) {}
    threads(scanner);
}
