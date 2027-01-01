use super::{CanonicalSyncmerScanner, Error, SyncmerScanner};
use crate::dna::{PackedDna, PackedDnaView, Record};
use crate::kmer::tests::oracle::{opposite, random, record};
use crate::kmer::{DnaKmer, Strand};
use crate::select::oracle::{planes, rank, repeats};
use crate::select::{CHUNK, PER};

/// Every way to hold an s-mer with k-mers of both kinds, and windows around the size of
/// a vector.
const SHAPES: [(usize, usize); 25] = [
    (2, 1),
    (3, 1),
    (3, 2),
    (4, 1),
    (7, 3),
    (8, 1),
    (9, 1),
    (10, 2),
    (15, 5),
    (15, 10),
    (16, 8),
    (17, 1),
    (17, 16),
    (19, 17),
    (20, 16),
    (21, 11),
    (21, 12),
    (24, 16),
    (24, 17),
    (31, 15),
    (31, 17),
    (32, 1),
    (32, 2),
    (32, 16),
    (32, 31),
];

const RULES: [bool; 2] = [false, true];

fn is_shape(k: usize, s: usize, open: bool) -> bool {
    !open || (k - s).is_multiple_of(2)
}

/// The definition, for every k-mer by itself.
fn is_kept(kmer: &[u8], s: usize, open: bool, canonical: bool) -> bool {
    let ranks = kmer.windows(s).map(|x| rank(x, canonical));
    let Some(ranks) = ranks.collect::<Option<Vec<_>>>() else {
        return false;
    };
    let least = *ranks.iter().min().unwrap();
    if open {
        ranks[ranks.len() / 2] == least
    } else {
        ranks[0] == least || *ranks.last().unwrap() == least
    }
}

pub(crate) fn expected(text: &[u8], k: usize, s: usize, open: bool) -> [Vec<usize>; 2] {
    [false, true].map(|canonical| {
        let kmers = text.windows(k).enumerate();
        let kept = kmers.filter(|(_, kmer)| is_kept(kmer, s, open, canonical));
        kept.map(|(start, _)| start).collect()
    })
}

struct Scanners(SyncmerScanner, CanonicalSyncmerScanner);

impl Scanners {
    fn new(k: usize, s: usize, open: bool) -> Self {
        if open {
            let canonical = CanonicalSyncmerScanner::open(k, s).unwrap();
            Self(SyncmerScanner::open(k, s).unwrap(), canonical)
        } else {
            let canonical = CanonicalSyncmerScanner::closed(k, s).unwrap();
            Self(SyncmerScanner::closed(k, s).unwrap(), canonical)
        }
    }

    /// Compare all hits of one record with those of `text`, from the loop with lanes
    /// and, if the record is short, from the one without.
    fn check(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        for price in [0, 1 << 16] {
            self.0.0.scan.selector.price = Some(price);
            self.1.0.scan.selector.price = Some(price);
            self.check_loop(record, text, want);
        }
    }

    fn check_loop(&mut self, record: Record<'_>, text: &[u8], want: &[Vec<usize>; 2]) {
        let k = self.0.k();
        let context = format!("{:?}, {} bases, {record:.60?}", self.0, text.len());
        let narrow = |starts: &[usize]| starts.iter().map(|x| *x as u32).collect::<Vec<_>>();
        let word = |start: usize| DnaKmer::encode(&text[start..start + k]).unwrap();

        let mut starts = Vec::new();
        self.0.scan(record, |start, x| {
            assert_eq!(x, word(start));
            starts.push(start);
        });
        assert_eq!(starts, want[0], "forward, {context}");
        // Earlier contents remain.
        let mut starts = vec![7];
        let added = self.0.append_positions(record, &mut starts).unwrap();
        assert_eq!(added, narrow(&want[0]), "forward, {context}");
        assert_eq!(starts[0], 7);
        assert_eq!(starts.len(), 1 + want[0].len());

        let mut starts = Vec::new();
        self.1.scan(record, |start, key, strand| {
            assert_eq!((key, strand), word(start).canonical());
            starts.push(start);
        });
        assert_eq!(starts, want[1], "canonical, {context}");
        let mut starts = vec![7];
        let added = self.1.append_positions(record, &mut starts).unwrap();
        assert_eq!(added, narrow(&want[1]), "canonical, {context}");
        assert_eq!(starts[0], 7);
        assert_eq!(starts.len(), 1 + want[1].len());
    }

    /// Compare ASCII and packed input with the definition.
    fn check_text(&mut self, text: &[u8]) {
        let want = expected(text, self.0.k(), self.0.s(), self.0.0.open);
        self.check(text.into(), text, &want);
        let packed = PackedDna::encode(text);
        if packed.validity().is_none() {
            self.check(Record::Trusted(text), text, &want);
        }
        self.check((&packed).into(), text, &want);
    }
}

/// Run `f` for both rules with each shape.
fn each(shapes: &[(usize, usize)], mut f: impl FnMut(Scanners, usize, usize)) {
    for &(k, s) in shapes {
        for open in RULES.into_iter().filter(|open| is_shape(k, s, *open)) {
            f(Scanners::new(k, s, open), k, s);
        }
    }
}

#[test]
fn lengths_and_shapes() {
    let mut draw = random(0x3c6e_f372);
    each(&SHAPES, |mut scanners, k, _| {
        // Up to several groups of windows in each stretch.
        for len in 0..k + 8 * 20 {
            // All lengths around the first windows and one in three after them.
            if len > k + 20 && len % 3 != 0 {
                continue;
            }
            let text = record(&mut draw, len, 0);
            scanners.check_text(&text);
            scanners.check_text(&repeats(&mut draw, len));
        }
    });
}

#[test]
fn every_shape() {
    let mut draw = random(0xa54f_f53a);
    for k in 2..=DnaKmer::MAX_K {
        for s in 1..k {
            each(&[(k, s)], |mut scanners, _, _| {
                scanners.check_text(&repeats(&mut draw, 260));
            });
        }
    }
}

#[test]
fn breaks() {
    let mut draw = random(0x510e_527f);
    each(&SHAPES, |mut scanners, k, _| {
        let len = 2 * k + 70;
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
    });
}

// A break and the smallest rank there is look alike in the loop. So put an s-mer with
// that rank where it counts, and a break everywhere around it.
#[test]
fn rank_zero_and_breaks() {
    let mut draw = random(0x9b05_688c);
    let mut buffer = [0; 32];
    let word = DnaKmer::from_bits(0x5bd1_e995, 16).unwrap();
    let word = word.decode(&mut buffer);
    each(
        &[(18, 16), (20, 16), (24, 16), (32, 16)],
        |mut scanners, k, s| {
            for place in [0, (k - s) / 2, k - s] {
                let start = 40;
                let mut text = record(&mut draw, 120, 0);
                text[start + place..][..s].copy_from_slice(word);
                assert_eq!(rank(word, false), Some(0));
                assert_eq!(rank(word, true), Some(0));
                let counts = if scanners.0.0.open {
                    place == (k - s) / 2
                } else {
                    place != (k - s) / 2
                };
                for starts in expected(&text, k, s, scanners.0.0.open) {
                    assert!(!counts || starts.contains(&start));
                }
                for at in start - 2..start + k + 2 {
                    let mut text = text.clone();
                    text[at] = b'N';
                    scanners.check_text(&text);
                }
            }
        },
    );
}

#[test]
fn chunks() {
    let mut draw = random(0x1f83_d9ab);
    each(
        &[(7, 3), (21, 11), (21, 17), (32, 1)],
        |mut scanners, k, _| {
            // The longest record for the loop without lanes and one more window. Then the
            // last window of a chunk, the first of the next and a few more.
            for windows in [PER, PER + 1, CHUNK - 1, CHUNK, CHUNK + 1, CHUNK + 9] {
                scanners.check_text(&repeats(&mut draw, windows + k - 1));
            }
            scanners.check_text(&repeats(&mut draw, 2 * CHUNK + k));
            // Every k-mer is a hit, also on both sides of a seam.
            scanners.check_text(&vec![b'A'; CHUNK + 50]);
            // A break in one chunk only, near its end and near the start of the next.
            for at in [CHUNK - 1, CHUNK + k - 2, CHUNK + k - 1, CHUNK + k + 40] {
                let mut text = record(&mut draw, CHUNK + 300, 0);
                text[at] = b'-';
                scanners.check_text(&text);
            }
        },
    );
}

#[test]
fn views_at_every_offset() {
    let mut draw = random(0x5be0_cd19);
    let mut text = repeats(&mut draw, 420);
    text[200] = b'N';
    text[203] = b'N';
    let whole = PackedDna::encode(&text);
    each(
        &[(3, 1), (15, 10), (21, 11), (24, 17)],
        |mut scanners, k, s| {
            let open = scanners.0.0.open;
            for start in 0..12 {
                // With breaks, without them and with breaks right outside.
                for range in [
                    start..400 + start,
                    start..190 + start.min(10),
                    204..390 + start,
                ] {
                    let part = &text[range.clone()];
                    let want = expected(part, k, s, open);
                    scanners.check(whole.view().slice(range).unwrap().into(), part, &want);
                }
            }
            // Planes with origins of their own.
            let part = &text[150..330];
            let want = expected(part, k, s, open);
            for dp in 0..8 {
                for dv in 0..8 {
                    let (payload, validity) = planes(part, dp, dv);
                    let flags = Some((&validity[..], dv));
                    let view = PackedDnaView::from_parts((&payload, dp), flags, part.len());
                    scanners.check(view.unwrap().into(), part, &want);
                }
            }
        },
    );
}

#[test]
fn both_strands_agree() {
    let mut draw = random(0xcbbb_9d5d);
    each(&SHAPES, |mut scanners, k, _| {
        for breaks in [0, 1] {
            // With k-mers that are their own reverse complement.
            let mut text = [repeats(&mut draw, 2000), b"AT".repeat(40)].concat();
            if breaks > 0 {
                text[700] = b'N';
            }
            let mut forward = Vec::new();
            let scanner = &mut scanners.1;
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
            assert_eq!(forward, reverse, "{scanner:?}");
        }
    });
}

// Of any `k - s` k-mers in a row without a break, one is a closed syncmer.
#[test]
fn closed_leaves_no_large_gaps() {
    let mut draw = random(0x629a_292a);
    for (k, s) in SHAPES {
        let Scanners(mut forward, mut canonical) = Scanners::new(k, s, false);
        for i in 0..20 {
            let text = if i % 2 == 0 {
                record(&mut draw, 3000, 0)
            } else {
                repeats(&mut draw, 3000)
            };
            let mut starts = [Vec::new(), Vec::new()];
            forward.append_positions(&text, &mut starts[0]).unwrap();
            canonical.append_positions(&text, &mut starts[1]).unwrap();
            for starts in starts {
                let mut next = 0;
                for start in starts.into_iter().chain([(text.len() + 1 - k) as u32]) {
                    assert!(start - next < (k - s) as u32, "k {k}, s {s}, {start}");
                    next = start + 1;
                }
            }
        }
    }
}

/// All words of `n` bases.
fn words(n: usize) -> impl Iterator<Item = Vec<u8>> {
    let base = |code: usize, i| b"ACGT"[code >> (2 * i) & 3];
    (0..1 << (2 * n)).map(move |code| (0..n).rev().map(|i| base(code, i)).collect())
}

/// The most bases that any sequence can have without a break and without a hit, on one strand
/// and canonical. There have to be limits.
fn longest_gaps(k: usize, s: usize, open: bool) -> [usize; 2] {
    let Scanners(mut forward, mut canonical) = Scanners::new(k, s, open);
    let mut hits = [Vec::new(), Vec::new()];
    for word in words(k) {
        for hits in &mut hits {
            hits.push(false);
        }
        forward.scan(&word, |_, _| *hits[0].last_mut().unwrap() = true);
        canonical.scan(&word, |_, _, _| *hits[1].last_mut().unwrap() = true);
    }
    hits.map(|hits| {
        // Whether a gap can end with these `k - 1` bases, for longer and longer gaps.
        let mut ends = vec![true; hits.len() / 4];
        let mut gap = k - 2;
        while ends.contains(&true) {
            gap += 1;
            let mut next = vec![false; ends.len()];
            for (code, _) in hits.iter().enumerate().filter(|(_, hit)| !**hit) {
                next[code % ends.len()] |= ends[code / 4];
            }
            ends = next;
        }
        gap
    })
}

// The claims of `docs/proofs/gaps.md`, for all sequences there are.
#[test]
fn longest_gaps_are_as_claimed() {
    for (k, s, gaps, enough) in [
        (3, 1, [8, 4], [9, 5]),
        (5, 1, [16, 8], [17, 9]),
        (4, 2, [14, 10], [34, 22]),
        (6, 2, [38, 26], [66, 42]),
        (7, 3, [54, 46], [259, 131]),
    ] {
        let closed = longest_gaps(k, s, false);
        assert_eq!(closed, [2 * k - s - 2; 2], "closed, k {k}, s {s}");
        assert_eq!(longest_gaps(k, s, true), gaps, "open, k {k}, s {s}");
        let claimed = [false, true].map(|canonical| {
            let mut ranks: Vec<_> = words(s).map(|word| rank(&word, canonical)).collect();
            ranks.sort_unstable();
            ranks.dedup();
            ranks.len() * (k - s) + s
        });
        assert_eq!(claimed, enough, "open, k {k}, s {s}");
    }
}

// Kept k-mers may be stored, so they must not change from version to version.
#[test]
fn order_is_fixed() {
    let starts = |(k, s): (usize, usize), open, text: &[u8]| {
        let Scanners(mut forward, mut canonical) = Scanners::new(k, s, open);
        let mut starts = [Vec::new(), Vec::new()];
        forward.append_positions(text, &mut starts[0]).unwrap();
        canonical.append_positions(text, &mut starts[1]).unwrap();
        starts
    };
    let text = b"GATTACACATTAGCCGTATCGGATCCTTGACAGTACGGTTAACCGATCGTAGCTAGGCTTAACGGCAT";
    let forward = vec![0, 6, 12, 22, 25, 27, 37, 47];
    let canonical = vec![2, 3, 12, 22, 23, 25, 28, 29, 37, 47];
    assert_eq!(starts((21, 11), false, text), [forward, canonical]);
    let (forward, canonical) = (vec![5, 11, 17, 32, 42], vec![8, 17, 34, 42]);
    assert_eq!(starts((21, 11), true, text), [forward, canonical]);

    // Repeats, where several s-mers of a k-mer have the smallest rank.
    let text = [
        &b"GATTACACAT"[..],
        &b"AG".repeat(15),
        b"CCATTGACC",
        &b"AAC".repeat(10),
        b"GGAC",
        &b"AT".repeat(13),
        b"GCCGTACG",
    ]
    .concat();
    let closed = [
        &[2, 3][..],
        &(8..=25).collect::<Vec<_>>(),
        &[27, 29, 34, 37, 40, 41, 46, 47, 48, 50, 51, 53, 54, 56, 57],
        &[59, 60, 62, 63, 65, 66, 71],
    ]
    .concat();
    let forward = [&closed[..], &[74], &(79..=98).collect::<Vec<_>>()].concat();
    let canonical = [&closed[..], &[72, 73, 75], &(80..=98).collect::<Vec<_>>()].concat();
    assert_eq!(starts((15, 10), false, &text), [forward, canonical]);
    let forward = vec![
        3, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32, 44, 48, 51, 54, 57, 60, 63, 69, 73, 80, 82,
        84, 86, 88, 90, 92, 94, 101,
    ];
    let canonical = vec![
        3, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 34, 44, 48, 51, 54, 57, 60, 63, 69, 73, 79, 83,
        84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 98,
    ];
    assert_eq!(starts((15, 9), true, &text), [forward, canonical]);
}

#[test]
fn shapes_are_checked() {
    let errors = |k, s| {
        [
            SyncmerScanner::closed(k, s).err(),
            CanonicalSyncmerScanner::closed(k, s).err(),
            SyncmerScanner::open(k, s).err(),
            CanonicalSyncmerScanner::open(k, s).err(),
        ]
    };
    for k in [0, 33, 256 + 21, usize::MAX] {
        for s in [0, 1, 11, k] {
            assert_eq!(errors(k, s), [Some(Error::InvalidLength { k }); 4]);
        }
    }
    for (k, s) in [
        (1, 0),
        (1, 1),
        (21, 0),
        (21, 21),
        (21, 22),
        (32, usize::MAX),
    ] {
        assert_eq!(errors(k, s), [Some(Error::InvalidPart { k, s }); 4]);
    }
    for (k, s) in [(2, 1), (21, 12), (32, 31)] {
        let error = Some(Error::NoMiddle { k, s });
        assert_eq!(errors(k, s), [None, None, error, error]);
    }
    for (k, s) in [(3, 1), (21, 11), (32, 30)] {
        assert_eq!(errors(k, s), [None; 4]);
    }

    let mut scanner = CanonicalSyncmerScanner::open(31, 19).unwrap();
    let mut copy = scanner.clone();
    assert_eq!((copy.k(), copy.s()), (31, 19));
    assert_eq!(
        format!("{copy:?}"),
        "CanonicalSyncmerScanner { k: 31, s: 19, open: true, .. }"
    );
    let mut starts = Vec::new();
    copy.append_positions(&[b'A'; 40], &mut starts).unwrap();
    assert_eq!(starts.len(), 10);
    // A copy gives the same words, not only the same starts.
    let text = record(&mut random(0x428a_2f98), 500, 3);
    let hits = [&mut scanner, &mut copy].map(|scanner| {
        let mut hits = Vec::new();
        scanner.scan(&text, |start, key, strand| hits.push((start, key, strand)));
        hits
    });
    assert!(!hits[0].is_empty());
    assert_eq!(hits[0], hits[1]);
    fn threads<T: Send + Sync>(_: T) {}
    threads(scanner);
}
