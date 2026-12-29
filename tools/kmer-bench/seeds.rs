#![forbid(unsafe_code)]

use bitloom::minimizer::{CanonicalMinimizerScanner, MinimizerScanner};
use bitloom::syncmer::{CanonicalSyncmerScanner, SyncmerScanner};
use std::cmp::Ordering;
use std::hint::black_box;
use std::time::Instant;

mod shared;
use shared::{complement, records, sample};

/// Lengths of k-mers and s-mers, and k-mers per window of a minimizer. The hash takes
/// another path above 16 bases. The first window has an even number of bases, so that
/// its strands can draw, and the second an odd one.
const SHAPES: [(usize, usize, usize); 2] = [(15, 5, 10), (31, 21, 11)];

#[derive(Clone, Copy)]
enum Rule {
    /// The smallest of `w` k-mers, ranked by their parts of `t` bases.
    Minimizer { t: usize, w: usize },
    /// The first or the last s-mer is the smallest.
    Closed { s: usize },
    /// The middle one is.
    Open { s: usize },
}

type Scan = Box<dyn FnMut(&[u8], &mut Vec<u32>)>;

struct Job {
    operation: &'static str,
    rule: Rule,
    canonical: bool,
    scan: Scan,
}

fn jobs(k: usize, s: usize, w: usize) -> [Job; 8] {
    macro_rules! job {
        ($operation:literal, $rule:expr, $canonical:literal, $scanner:expr) => {{
            let mut scanner = $scanner.unwrap();
            Job {
                operation: $operation,
                rule: $rule,
                canonical: $canonical,
                scan: Box::new(move |record, out| {
                    scanner.append_positions(record, out).unwrap();
                }),
            }
        }};
    }
    let whole = Rule::Minimizer { t: k, w };
    // At least five bases, with a multiple of `w` left.
    let t = (5..=k).find(|t| (k - t).is_multiple_of(w)).unwrap();
    let parts = Rule::Minimizer { t, w };
    let (closed, open) = (Rule::Closed { s }, Rule::Open { s });
    let [k, s, w] = black_box([k, s, w]);
    [
        job!(
            "minimizer-forward",
            whole,
            false,
            MinimizerScanner::new(k, w)
        ),
        job!(
            "minimizer-canonical",
            whole,
            true,
            CanonicalMinimizerScanner::new(k, w)
        ),
        job!(
            "modulo-forward",
            parts,
            false,
            MinimizerScanner::modulo(k, w)
        ),
        job!(
            "modulo-canonical",
            parts,
            true,
            CanonicalMinimizerScanner::modulo(k, w)
        ),
        job!(
            "closed-forward",
            closed,
            false,
            SyncmerScanner::closed(k, s)
        ),
        job!(
            "closed-canonical",
            closed,
            true,
            CanonicalSyncmerScanner::closed(k, s)
        ),
        job!("open-forward", open, false, SyncmerScanner::open(k, s)),
        job!(
            "open-canonical",
            open,
            true,
            CanonicalSyncmerScanner::open(k, s)
        ),
    ]
}

/// The last 16 bases of a word and those before.
fn halves(word: &[u8]) -> Option<[u32; 2]> {
    let code = |bases: &[u8]| {
        bases.iter().try_fold(0, |code, base| {
            let digit = b"ACGT".iter().position(|x| x == base)?;
            Some(code << 2 | digit as u32)
        })
    };
    let (high, low) = word.split_at(word.len().saturating_sub(16));
    Some([code(low)?, code(high)?])
}

/// The documented order: the rank of every word of `len` bases without a break.
fn ranks(record: &[u8], opposite: &[u8], len: usize, canonical: bool) -> Vec<Option<u32>> {
    let rank = |start: usize| {
        let [mut low, mut high] = halves(&record[start..start + len])?;
        if canonical {
            let end = record.len() - start;
            let [x, y] = halves(&opposite[end - len..end])?;
            (low, high) = (low.min(x), high.min(y));
        }
        let x = (low ^ 0x5bd1_e995).wrapping_mul(0x9e37_79b1) ^ high;
        Some(x.wrapping_mul(0x85eb_ca77) >> 16)
    };
    (0..(record.len() + 1).saturating_sub(len))
        .map(rank)
        .collect()
}

/// The hits by the documented rule, from one window at a time.
fn expected(record: &[u8], k: usize, rule: Rule, canonical: bool) -> Vec<u32> {
    let record = record.to_ascii_uppercase();
    let opposite = complement(&record);
    let (len, bases) = match rule {
        Rule::Minimizer { t, w } => (t, k + w - 1),
        Rule::Closed { s } | Rule::Open { s } => (s, k),
    };
    let ranks = ranks(&record, &opposite, len, canonical);
    let mut hits = Vec::new();
    for (first, window) in ranks.windows(bases - len + 1).enumerate() {
        // Its words cover the whole window, so they also find every break.
        let Some(&least) = window.iter().min().filter(|least| least.is_some()) else {
            continue;
        };
        let last = window.len() - 1;
        let start = match rule {
            Rule::Minimizer { w, .. } => {
                // Word `i` is a part of k-mer `i` modulo `w`.
                let mut kmers =
                    (0..w).filter(|&i| window[i..].iter().step_by(w).any(|x| *x == least));
                let end = record.len() - first;
                let strands = (&record[first..first + bases], &opposite[end - bases..end]);
                let high = strands.0.iter().filter(|x| b"GT".contains(x)).count();
                let left = match (2 * high).cmp(&bases) {
                    Ordering::Less => false,
                    Ordering::Equal => strands.0 <= strands.1,
                    Ordering::Greater => true,
                };
                let kmer = if left || !canonical {
                    kmers.next()
                } else {
                    kmers.next_back()
                };
                first + kmer.unwrap()
            }
            Rule::Closed { .. } if window[0] == least || window[last] == least => first,
            Rule::Open { .. } if window[last / 2] == least => first,
            _ => continue,
        } as u32;
        // Several windows in a row can select the same k-mer.
        if hits.last() != Some(&start) {
            hits.push(start);
        }
    }
    hits
}

fn measure(name: &str, data: &[u8], record_len: usize, (k, s, w): (usize, usize, usize)) {
    let mut jobs = jobs(k, s, w);
    let mut out = Vec::new();
    // Hits of each job. All are checked before the clock starts.
    let hits = jobs.each_mut().map(|job| {
        let mut hits = 0;
        for record in data.chunks(record_len) {
            out.clear();
            (job.scan)(record, &mut out);
            let expected = expected(record, k, job.rule, job.canonical);
            assert!(out == expected, "{name} {k} {}", job.operation);
            hits += out.len();
        }
        hits
    });
    let seconds: [f64; 8] = sample(|i, passes| {
        let start = Instant::now();
        for _ in 0..passes {
            for record in black_box(data).chunks(record_len) {
                out.clear();
                (jobs[i].scan)(record, &mut out);
                black_box(&out);
            }
        }
        start.elapsed()
    });
    for ((job, hits), seconds) in jobs.iter().zip(hits).zip(seconds) {
        println!(
            "{name},{k},{},{},{hits},{:.1},{:.1}",
            job.operation,
            data.len(),
            data.len() as f64 / seconds / 1e6,
            hits as f64 / seconds / 1e6,
        );
    }
}

fn main() {
    let [uniform, mixed] = records();
    println!("workload,k,operation,bases,hits,Mbase/s,Mkey/s");
    for shape in SHAPES {
        measure("uniform", &uniform, uniform.len(), shape);
        measure("reads150", &uniform, 150, shape);
        measure("mixed-n", &mixed, mixed.len(), shape);
    }
}
