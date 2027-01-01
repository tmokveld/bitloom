//! A table made directly from spellings. Compare the whole stream of query seeds,
//! also when a list is empty, and every hit in insertion order.
use super::{
    MinimizerRule::*, ReadError, SeedIndex, SeedIndexBuilder, SeedMethod, SeedSpec, SyncmerRule::*,
};
use crate::dna::{PackedDna, Record};
use crate::kmer::Strand::{self, *};
use crate::kmer::tests::oracle::{opposite, pack, random, record};
use crate::postings::{self, Hit, MANY, Postings, PostingsBuilder};
use crate::sample::Sample;
use crate::spaced::StrandPolicy::{Both, Either};
use crate::{minimizer, syncmer};
use std::collections::BTreeMap;

pub(super) type Seeds = Vec<(usize, u64, Strand)>;

pub(super) fn seeds(spec: &SeedSpec, text: &[u8]) -> Seeds {
    let k = spec.k();
    let mut seeds = Seeds::new();
    let mut add = |pos, f: Option<u64>, r: Option<u64>| {
        let (key, strand) = match (f, r) {
            (None, None) => return,
            (Some(key), None) => (key, Forward),
            (None, Some(key)) => (key, Reverse),
            (Some(f), Some(r)) if f < r => (f, Forward),
            (Some(f), Some(r)) if f > r => (r, Reverse),
            (Some(key), Some(_)) => (key, Tie),
        };
        if spec.sampling().is_none_or(|s| s.keeps(key)) {
            seeds.push((pos, key, strand));
        }
    };
    let (starts, canonical) = match *spec.method() {
        SeedMethod::Kmers { canonical, .. } => (
            text.windows(k).enumerate().map(|(i, _)| i).collect(),
            canonical,
        ),
        SeedMethod::Minimizers {
            w, rule, canonical, ..
        } => (
            minimizer::tests::expected(text, (k, w), canonical, rule == Modulo),
            canonical,
        ),
        SeedMethod::Syncmers {
            s, rule, canonical, ..
        } => {
            let mut both = syncmer::tests::expected(text, k, s, rule == Open);
            (std::mem::take(&mut both[usize::from(canonical)]), canonical)
        }
        SeedMethod::Spaced { ref mask, policy } => {
            let pick = |window: &[u8]| {
                pack(
                    &mask
                        .offsets()
                        .iter()
                        .map(|&i| window[i])
                        .collect::<Vec<_>>(),
                )
            };
            for (pos, window) in text.windows(mask.span()).enumerate() {
                let f = pick(window);
                let r = policy.and_then(|_| pick(&opposite(window)));
                if policy != Some(Both) || f.is_some() && r.is_some() {
                    add(pos, f, r);
                }
            }
            return seeds;
        }
    };
    for pos in starts {
        let word = &text[pos..pos + k];
        let reverse = if canonical {
            pack(&opposite(word))
        } else {
            None
        };
        add(pos, pack(word), reverse);
    }
    seeds
}

fn check(spec: SeedSpec, text: &[u8]) {
    let mut reference = BTreeMap::<u64, Vec<Hit>>::new();
    let mut builder = SeedIndexBuilder::new(spec.clone());
    let reverse = opposite(text);
    let packed = PackedDna::encode(&reverse);
    let records = [(2, text), (4, b""), (5, b"NN"), (8, &reverse[1..])];
    for (id, seq) in records {
        if id == 8 {
            builder.add(id, packed.view().slice(1..packed.len()).unwrap());
        } else {
            builder.add(id, seq);
        }
        for (start, key, strand) in seeds(&spec, seq) {
            reference.entry(key).or_default().push(Hit {
                record: id,
                start,
                strand,
            });
        }
    }
    let built = builder.finish().unwrap();
    let metadata = b"\0\xffbitseed\0\x01";
    let mut bytes = Vec::new();
    built.write_to(&mut bytes, metadata).unwrap();
    let (loaded, extra) = SeedIndex::read_from_checked(&bytes[..], &spec).unwrap();
    assert_eq!(extra, metadata);
    let mut saved = Vec::new();
    loaded.write_to(&mut saved, &extra).unwrap();
    assert_eq!(bytes, saved);
    let novel = record(&mut random(974), MANY + 1, 0);
    for index in [&built, &loaded] {
        assert_eq!(index.spec(), &spec);
        assert_eq!(index.postings().k(), spec.k());
        assert_eq!(
            index.postings().len(),
            reference.values().map(Vec::len).sum::<usize>()
        );
        for (&key, hits) in &reference {
            assert!(index.postings().lookup(key).eq(hits.iter().copied()));
        }
        let mut query = index.query();
        for seq in [text, b"", b"NNN", &novel, &reverse, &text[1..]] {
            let mut padded = vec![b'N'; 3];
            padded.extend_from_slice(seq);
            let packed = PackedDna::encode(&padded);
            let view = packed.view().slice(3..padded.len()).unwrap();
            let expected = seeds(&spec, seq);
            let mut inputs = vec![Record::Ascii(seq), view.into()];
            if seq == novel {
                inputs.push(Record::Trusted(seq));
            }
            for input in inputs {
                let mut calls = 0;
                query.lookup(input, |pos, key, strand, hits| {
                    assert_eq!((pos, key, strand), expected[calls], "{spec}");
                    let want = reference.get(&key).map_or(&[][..], Vec::as_slice);
                    assert_eq!(hits.len(), want.len());
                    assert!(hits.eq(want.iter().copied()), "{spec}");
                    calls += 1;
                });
                assert_eq!(calls, expected.len(), "{spec}");
            }
        }
    }
}

#[test]
fn methods_against_bytes() {
    let mut text = b"agcgCGGNATATATNACNTG\xff".to_vec();
    text.extend(record(&mut random(123), MANY * 2 + 1, 2));
    text.extend_from_slice(&[b'T'; 32]);
    let mut specs = vec![
        SeedSpec::kmers(5).unwrap(),
        SeedSpec::kmers(32).unwrap(),
        SeedSpec::canonical_kmers(2).unwrap(),
        SeedSpec::canonical_kmers(32).unwrap(),
        SeedSpec::spaced("11*1").unwrap(),
        SeedSpec::canonical_spaced("1101", Both).unwrap(),
        SeedSpec::canonical_spaced("1101", Either).unwrap(),
        SeedSpec::canonical_spaced("10", Either).unwrap(),
        SeedSpec::canonical_minimizers(3, 3, Standard).unwrap(),
        SeedSpec::minimizers(1, crate::select::MAX_W, Modulo).unwrap(),
    ];
    for rule in [Standard, Modulo] {
        specs.push(SeedSpec::minimizers(10, 5, rule).unwrap());
        specs.push(SeedSpec::canonical_minimizers(10, 5, rule).unwrap());
    }
    for rule in [Closed, Open] {
        specs.push(SeedSpec::syncmers(9, 5, rule).unwrap());
        specs.push(SeedSpec::canonical_syncmers(9, 5, rule).unwrap());
    }
    for spec in specs {
        check(spec.clone(), &text);
        check(spec.sample(Sample::one_in(3).unwrap()), &text);
    }
}

#[test]
fn lookup_batches() {
    let k = 7;
    let text = record(&mut random(18), 2 * MANY + k, 0);
    let mut builder = SeedIndexBuilder::new(SeedSpec::canonical_kmers(k).unwrap());
    builder.add(9, &text);
    let index = builder.finish().unwrap();
    let mut query = index.query();
    let mut retained = Vec::new();
    for count in [MANY, MANY + 1, MANY - 1, 2 * MANY, 0, 2 * MANY + 1, 1] {
        let mut calls = 0;
        query.lookup(&text[..count + k - 1], |start, _, strand, hits| {
            assert_eq!(start, calls);
            retained.push((start, strand, hits));
            calls += 1;
        });
        assert_eq!(calls, count);
    }
    drop(query);
    for (start, strand, mut hits) in retained {
        assert!(hits.any(|hit| hit
            == Hit {
                record: 9,
                start,
                strand
            }));
    }
    fn shared<T: Send + Sync>() {}
    shared::<SeedIndex>();
}

#[test]
fn seed_dimensions() {
    for spec in [
        SeedSpec::kmers(21).unwrap(),
        SeedSpec::canonical_minimizers(21, 11, Modulo).unwrap(),
        SeedSpec::syncmers(21, 15, Open).unwrap(),
    ] {
        assert_eq!((spec.k(), spec.weight(), spec.span()), (21, 21, 21));
    }
    let spec = SeedSpec::canonical_spaced("011010", Either)
        .unwrap()
        .sample(Sample::one_in(2).unwrap());
    assert_eq!((spec.k(), spec.weight(), spec.span()), (3, 3, 6));
    let (loaded, _) = SeedIndex::read_from(&save(&spec)[..]).unwrap();
    assert_eq!((loaded.postings().k(), loaded.spec().span()), (3, 6));
}

#[test]
fn constructors_check_settings() {
    assert!(SeedSpec::kmers(0).is_err());
    assert!(SeedSpec::canonical_kmers(33).is_err());
    assert!(SeedSpec::minimizers(7, crate::select::MAX_W + 1, Standard).is_err());
    assert!(SeedSpec::canonical_minimizers(7, 0, Modulo).is_err());
    assert!(SeedSpec::syncmers(5, 5, Closed).is_err());
    assert!(SeedSpec::canonical_syncmers(5, 2, Open).is_err());
    assert!(SeedSpec::spaced("").is_err());
    assert!(SeedSpec::canonical_spaced("0x", Both).is_err());
}

#[test]
#[should_panic(expected = "the records are not in order")]
fn empty_records_count_too() {
    let mut builder = SeedIndexBuilder::new(SeedSpec::kmers(3).unwrap());
    builder.add(2, b"");
    builder.add(2, b"ACGT");
}

fn save(spec: &SeedSpec) -> Vec<u8> {
    let mut bytes = Vec::new();
    let mut builder = SeedIndexBuilder::new(spec.clone());
    builder.add(0, b"ACGTGCTCAGAGACTCAGAGGA");
    builder.finish().unwrap().write_to(&mut bytes, b"").unwrap();
    bytes
}

#[test]
fn mismatch_before_tables() {
    let standard = SeedSpec::canonical_minimizers(10, 5, Standard).unwrap();
    let modulo = SeedSpec::canonical_minimizers(10, 5, Modulo).unwrap();
    let mut specs = vec![
        standard.clone(),
        modulo.clone(),
        SeedSpec::minimizers(10, 5, Standard).unwrap(),
        SeedSpec::canonical_minimizers(10, 6, Standard).unwrap(),
        SeedSpec::canonical_minimizers(11, 5, Standard).unwrap(),
        SeedSpec::canonical_syncmers(10, 6, Open).unwrap(),
        SeedSpec::canonical_syncmers(10, 6, Closed).unwrap(),
        SeedSpec::kmers(10).unwrap(),
        SeedSpec::canonical_kmers(10).unwrap(),
        SeedSpec::spaced("1101").unwrap(),
        SeedSpec::canonical_spaced("1101", Both).unwrap(),
        SeedSpec::canonical_spaced("1101", Either).unwrap(),
        SeedSpec::canonical_spaced("1011", Both).unwrap(),
    ];
    for n in [1, 2, 3, 1000, 1 << 32, u64::MAX] {
        specs.push(standard.clone().sample(Sample::one_in(n).unwrap()));
    }
    for spec in &specs {
        let bytes = save(spec);
        for expected in &specs {
            let mut input = &bytes[..];
            let result = SeedIndex::read_from_checked(&mut input, expected);
            if spec == expected {
                assert_eq!(result.unwrap().0.spec(), spec);
                assert!(input.is_empty());
            } else {
                let error = result.unwrap_err();
                assert!(error.to_string().contains(&spec.to_string()));
                assert!(
                    matches!(error, ReadError::Mismatch { expected: wanted, found } if wanted == *expected && found == *spec)
                );
                assert!(!input.is_empty());
            }
        }
    }
    // A matching scanner finds all four keys. Raw lookups with the other rule
    // find none, although the key width, window and record are identical.
    let text = b"ACGTGCTCAGAGACTCAGAGGA";
    let index = SeedIndex::read_from(&save(&standard)[..]).unwrap().0;
    let mut count = 0;
    index
        .query()
        .lookup(text, |_, _, _, hits| count += hits.len());
    assert_eq!(count, 4);
    assert!(
        seeds(&modulo, text)
            .iter()
            .all(|&(_, key, _)| index.postings().lookup(key).len() == 0)
    );
}

#[test]
fn fixed_prefix_and_streams() {
    // Independently written prefix of a sampled spaced index, followed by user bytes.
    let prefix =
        b"bitseed\0\x01\0\0\0\x06\x02\x03\0\x04\0\0\0\0\0\0\0\x55\x55\x55\x55\x55\x55\x55\x551101";
    let spec = SeedSpec::canonical_spaced("11*1", Either)
        .unwrap()
        .sample(Sample::one_in(3).unwrap());
    let index = SeedIndexBuilder::new(spec.clone()).finish().unwrap();
    let mut stream = Vec::new();
    index.write_to(&mut stream, b"\xff\0").unwrap();
    let next = SeedSpec::kmers(3).unwrap();
    stream.extend(save(&next));
    let mut input = &stream[..];
    let (raw, combined) = Postings::read_from(&mut input).unwrap();
    assert!(raw.is_empty());
    assert_eq!(combined, [&prefix[..], b"\xff\0"].concat());
    assert_eq!(SeedIndex::read_from(&mut input).unwrap().0.spec(), &next);
    assert!(input.is_empty());
    let mut input = &stream[..];
    let (loaded, bytes) = SeedIndex::read_from(&mut input).unwrap();
    assert_eq!(loaded.spec(), &spec);
    assert_eq!(bytes, b"\xff\0");
    assert_eq!(SeedIndex::read_from(&mut input).unwrap().0.spec(), &next);
    assert!(input.is_empty());

    // Pin the tags independently of the decoder, including a window wider than a byte.
    let cases = [
        (SeedSpec::kmers(3).unwrap(), 1, 0, 0),
        (
            SeedSpec::canonical_minimizers(3, 2, Standard).unwrap(),
            2,
            1,
            2,
        ),
        (
            SeedSpec::minimizers(3, crate::select::MAX_W, Modulo).unwrap(),
            3,
            0,
            crate::select::MAX_W,
        ),
        (SeedSpec::canonical_syncmers(3, 2, Closed).unwrap(), 4, 1, 2),
        (SeedSpec::syncmers(3, 1, Open).unwrap(), 5, 0, 1),
    ];
    for (spec, tag, strand, parameter) in cases {
        let (_, metadata) = Postings::read_from(&save(&spec)[..]).unwrap();
        let mut want = b"bitseed\0\x01\0\0\0".to_vec();
        want.extend([tag, strand, 3, 0]);
        want.extend((parameter as u64).to_le_bytes());
        want.extend([0; 8]);
        assert_eq!(metadata, want);
    }
}

#[test]
fn missing_and_invalid_settings() {
    let raw = PostingsBuilder::new(3).unwrap().finish().unwrap();
    // Recompute checksums for malformed settings so the specification reader sees them.
    let read = |metadata: &[u8]| {
        let mut input = Vec::new();
        raw.write_to(&mut input, metadata).unwrap();
        SeedIndex::read_from(&input[..])
    };
    for missing in [&b""[..], b"canonical minimizers, k=3, w=5", b"bitseed!"] {
        assert!(matches!(read(missing), Err(ReadError::MissingSpec)));
    }
    assert!(matches!(
        read(b"bitseed\0\x02\0\0\0"),
        Err(ReadError::Version(2))
    ));
    let spec = SeedSpec::spaced("1101").unwrap();
    let (_, bytes) = Postings::read_from(&save(&spec)[..]).unwrap();
    for len in 8..bytes.len() {
        assert!(
            matches!(read(&bytes[..len]), Err(ReadError::InvalidSpec)),
            "length {len}"
        );
    }
    for (at, value) in [
        (12, 0),
        (12, 7),
        (13, 3),
        (14, 4),
        (15, 1),
        (16, 0),
        (16, 5),
        (23, 255),
        (32, b'0'),
        (34, b'1'),
        (34, b'*'),
    ] {
        let mut bad = bytes.clone();
        bad[at] = value;
        assert!(
            matches!(read(&bad), Err(ReadError::InvalidSpec)),
            "byte {at}"
        );
    }
    let mut bad = bytes;
    bad[24..32].copy_from_slice(&(u64::MAX - 1).to_le_bytes());
    assert!(matches!(read(&bad), Err(ReadError::InvalidSpec)));
    for (kind, parameter) in [(1, 1u64), (2, 0), (3, u64::MAX), (4, 3), (5, 2)] {
        bad[12] = kind;
        bad[16..24].copy_from_slice(&parameter.to_le_bytes());
        bad[24..32].fill(0);
        assert!(matches!(read(&bad), Err(ReadError::InvalidSpec)));
    }
    let mut damaged = save(&spec);
    damaged.pop();
    assert!(matches!(
        SeedIndex::read_from(&damaged[..]),
        Err(ReadError::Postings(postings::ReadError::Damaged))
    ));
}
