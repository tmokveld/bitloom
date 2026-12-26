//! Time lookups in postings: `postings-bench minimizers|all MBASES|FILE [OTHER]`.
//!
//! The library before and after a change, the `HashMap` that its documentation showed before
//! there were postings, and variants that are not in the library, in turn. Prints
//! tab-separated medians in ns per key. All must give the same digest of all hits.
//!
//! The target is a random sequence with repeats, or a file with bases only. Keys come from
//! simulated reads: hits from the target, misses from another sequence.
#![deny(unsafe_code)]

mod next;

use bitloom::hash::{Mix, mix64};
use bitloom::kmer::{CodeScanner, Strand};
use bitloom::minimizer::CanonicalMinimizerScanner;
use next::lines::{Narrow, Wide};
use next::seven::Seven;
use next::{Builder, Index, Table, library};
use std::collections::HashMap;
use std::hint::black_box;
use std::time::Instant;

const KEYS: usize = 1_000_000;
const ROUNDS: usize = 5;

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        (mix64(self.0) % n as u64) as usize
    }
}

/// Random bases in which stretches occur again with up to 2% of other bases, most of them
/// once and some of them often. `percent` of the bases are copies.
fn genome(len: usize, percent: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng(seed);
    let mut bases: Vec<u8> = (0..len).map(|_| b"ACGT"[rng.below(4)]).collect();
    let mut copied = 0;
    while copied < len / 100 * percent {
        let size = 500 + rng.below(4_000);
        let from = rng.below(len - size);
        let copies = if rng.below(8) == 0 {
            2 + rng.below(28)
        } else {
            1
        };
        for _ in 0..copies {
            let to = rng.below(len - size);
            bases.copy_within(from..from + size, to);
            for _ in 0..size / 50 {
                bases[to + rng.below(size)] = b"ACGT"[rng.below(4)];
            }
            copied += size;
        }
    }
    bases
}

fn scan(all: bool, record: &[u8], mut visit: impl FnMut(usize, u64, Strand)) {
    if all {
        CodeScanner::new(31).unwrap().scan_canonical(record, visit);
    } else {
        CanonicalMinimizerScanner::new(21, 11)
            .unwrap()
            .scan(record, |start, key, strand| {
                visit(start, key.bits(), strand)
            });
    }
}

/// Keys of reads of 10,000 bases with 50 random bases in each.
fn reads(all: bool, source: &[u8], seed: u64) -> Vec<u64> {
    let (mut keys, mut rng) = (Vec::new(), Rng(seed));
    while keys.len() < KEYS {
        let start = rng.below(source.len() - 10_000);
        let mut read = source[start..start + 10_000].to_vec();
        for _ in 0..50 {
            read[rng.below(10_000)] = b"ACGT"[rng.below(4)];
        }
        scan(all, &read, |_, key, _| keys.push(key));
    }
    keys
}

macro_rules! version {
    ($name:ident, $lib:ident) => {
        mod $name {
            use $lib::kmer::Strand;
            use $lib::postings::{Hit, Postings, PostingsBuilder};

            fn digest(h: Hit) -> u64 {
                (h.record as u64) << 40 ^ (h.start as u64) << 2 ^ h.strand as u64
            }

            pub fn build(all: bool, records: std::slice::Chunks<'_, u8>) -> Postings {
                const STRANDS: [Strand; 3] = [Strand::Forward, Strand::Reverse, Strand::Palindrome];
                let mut builder = PostingsBuilder::new(if all { 31 } else { 21 }).unwrap();
                for (id, record) in records.enumerate() {
                    super::scan(all, record, |start, key, strand| {
                        builder.add(id, start, key, STRANDS[strand as usize])
                    });
                }
                builder.finish().unwrap()
            }

            #[inline(never)]
            pub fn single(postings: &Postings, keys: &[u64]) -> u64 {
                let mut sum = 0u64;
                for &key in keys {
                    for h in postings.lookup(key) {
                        sum = sum.wrapping_add(digest(h));
                    }
                }
                sum
            }

            #[inline(never)]
            pub fn calls(postings: &Postings, keys: &[u64], size: usize) -> u64 {
                let mut sum = 0u64;
                for keys in keys.chunks(size) {
                    postings.lookup_all(keys, |_, hits| {
                        for h in hits {
                            sum = sum.wrapping_add(digest(h));
                        }
                    });
                }
                sum
            }
        }
    };
}
version!(old, before);
version!(new, bitloom);

type Map = HashMap<u64, Vec<(u32, u32, Strand)>, Mix>;
type Lookup<'a> = Box<dyn Fn(&[u64]) -> u64 + 'a>;
type Run<'a> = (String, Lookup<'a>);

#[inline(never)]
fn map_single(map: &Map, keys: &[u64]) -> u64 {
    keys.iter()
        .filter_map(|key| map.get(key))
        .flatten()
        .fold(0, |sum, h| {
            sum.wrapping_add(u64::from(h.0) << 40 ^ u64::from(h.1) << 2 ^ h.2 as u64)
        })
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let all = args[0] == "all";
    let load = |arg: &String, seed| match arg.parse::<usize>() {
        // As many keys with several seeds as in chr20 for all 31-mers and in chr1 for minimizers.
        Ok(mbases) => genome(mbases * 1_000_000, if all { 7 } else { 13 }, seed),
        Err(_) => std::fs::read(arg).unwrap(),
    };
    let target = load(&args[1], 1);
    let near = reads(all, &target, 7);
    let far = match args.get(2) {
        Some(file) => reads(all, &load(file, 2), 8),
        None => reads(all, &genome(20_000_000, 0, 2), 8),
    };
    let size = target.len().div_ceil(24);
    let mut builder = Builder::new(if all { 31 } else { 21 });
    for (id, record) in target.chunks(size).enumerate() {
        scan(all, record, |start, key, strand| {
            builder.add(id, start, key, strand)
        });
    }
    let input = builder.finish();
    let start = Instant::now();
    let old = old::build(all, target.chunks(size));
    let middle = start.elapsed();
    let new = new::build(all, target.chunks(size));
    let built = start.elapsed();
    println!(
        "#\t{} seeds, build {:.2} and {:.2} s",
        new.len(),
        middle.as_secs_f64(),
        (built - middle).as_secs_f64()
    );
    let mut map = Map::with_hasher(Mix);
    for (id, record) in target.chunks(size).enumerate() {
        scan(all, record, |start, key, strand| {
            map.entry(key)
                .or_default()
                .push((id as u32, start as u32, strand))
        });
    }
    drop(target);
    let count = |key: u64| new.lookup(key).len();
    let mixed: Vec<_> = near
        .iter()
        .copied()
        .filter(|&key| count(key) <= 32)
        .collect();
    let hits: Vec<_> = near
        .into_iter()
        .filter(|&key| (1..=32).contains(&count(key)))
        .collect();
    let misses: Vec<_> = far.into_iter().filter(|&key| count(key) == 0).collect();
    // What the library chooses for these seeds, and seven slots for both.
    let wide = all.then(|| library::<Wide>(&input));
    let narrow = (!all).then(|| library::<Narrow>(&input));
    let seven = Seven::index(&input, 60);
    drop(input);
    let mut runs: Vec<Run> = vec![
        ("HashMap".into(), Box::new(|k| map_single(&map, k))),
        ("before lookup".into(), Box::new(|k| old::single(&old, k))),
        ("after lookup".into(), Box::new(|k| new::single(&new, k))),
    ];
    for size in [25, 100, 300, 1_600, usize::MAX] {
        let name = if size == usize::MAX {
            "all".into()
        } else {
            size.to_string()
        };
        let (old, new) = (&old, &new);
        runs.push((
            format!("before {name}"),
            Box::new(move |k| old::calls(old, k, size)),
        ));
        runs.push((
            format!("after {name}"),
            Box::new(move |k| new::calls(new, k, size)),
        ));
    }
    let sets = [("hits", &hits), ("misses", &misses), ("mixed", &mixed)];
    let share = |list: bool| match (&wide, &narrow) {
        (Some(index), _) => shares(index, &sets, list),
        (_, Some(index)) => shares(index, &sets, list),
        _ => unreachable!(),
    };
    let seeds: usize = hits.iter().map(|&key| count(key)).sum();
    println!(
        "#\tlists {:.1?}% of the keys, spilled {:.1?}%, {:.2} seeds per hit",
        share(true),
        share(false),
        seeds as f64 / hits.len() as f64
    );
    if let Some(index) = &wide {
        runs.extend(variants("lines", index));
    }
    if let Some(index) = &narrow {
        runs.extend(variants("lines", index));
    }
    if let Some(index) = &seven {
        runs.extend(variants("seven", index));
    }
    // On Linux, how much of the memory is in huge pages.
    if let Ok(memory) = std::fs::read_to_string("/proc/self/smaps_rollup") {
        for line in memory
            .lines()
            .filter(|line| line.starts_with("Rss") || line.starts_with("AnonHuge"))
        {
            println!("#\t{line}");
        }
    }
    time(args[0].as_str(), &runs, &sets);
}

fn shares<T: Table>(index: &Index<T>, sets: &[(&str, &Vec<u64>)], list: bool) -> Vec<f64> {
    sets.iter()
        .map(|(_, keys)| {
            let paths = keys.iter().map(|&key| index.path(key));
            100.0 * paths.filter(|p| if list { p.1 } else { p.0 }).count() as f64
                / keys.len() as f64
        })
        .collect()
}

/// What is not in the library. A star marks prefetches.
fn variants<'a, T: Table>(name: &str, index: &'a Index<T>) -> Vec<Run<'a>> {
    let runs: Vec<(&str, Lookup<'a>)> = vec![
        ("single", Box::new(|k| index.single(k))),
        ("blocks 64", Box::new(|k| index.blocks::<64>(k))),
        ("rounds 64", Box::new(|k| index.smooth::<64>(k))),
        ("rounds 128", Box::new(|k| index.smooth::<128>(k))),
        ("rounds 256", Box::new(|k| index.smooth::<256>(k))),
        ("rounds 512", Box::new(|k| index.smooth::<512>(k))),
        ("*rounds 64", Box::new(|k| index.smooth_fetch::<64>(k))),
        ("*rounds 128", Box::new(|k| index.smooth_fetch::<128>(k))),
        ("*rounds 256", Box::new(|k| index.smooth_fetch::<256>(k))),
        ("*window 16", Box::new(|k| index.window::<16>(k))),
        ("*window 32", Box::new(|k| index.window::<32>(k))),
        ("*window 64", Box::new(|k| index.window::<64>(k))),
    ];
    runs.into_iter()
        .map(|(what, run)| (format!("{name} {what}"), run))
        .collect()
}

fn time(seeds: &str, runs: &[Run], sets: &[(&str, &Vec<u64>)]) {
    let mut times = vec![vec![Vec::new(); sets.len()]; runs.len()];
    let mut sums = vec![vec![0; sets.len()]; runs.len()];
    for round in 0..ROUNDS {
        for at in 0..runs.len() {
            // There and back, so that none always follows the same one.
            let run = if round % 2 == 0 {
                at
            } else {
                runs.len() - 1 - at
            };
            for (set, (_, keys)) in sets.iter().enumerate() {
                let start = Instant::now();
                sums[run][set] = black_box((runs[run].1)(black_box(keys)));
                times[run][set].push(start.elapsed().as_nanos() as f64 / keys.len() as f64);
            }
        }
    }
    assert!(
        sums.iter().all(|sum| *sum == sums[0]),
        "answers differ: {sums:x?}"
    );
    for ((name, _), times) in runs.iter().zip(&mut times) {
        for (times, (set, _)) in times.iter_mut().zip(sets) {
            times.sort_by(f64::total_cmp);
            println!("{seeds}\t{name}\t{set}\t{:.2}", times[ROUNDS / 2]);
        }
    }
}
