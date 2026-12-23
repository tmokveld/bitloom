//! Bitloom side of the comparison. Same names, sinks and protocol as the C++
//! worker. The sinks use unsafe code, as the C++ ones do. The library has none.
mod reg;

use bitloom::dna::{PackedDna, Record, pack_codes, pack_codes_trusted};
use bitloom::format::*;
use bitloom::kmer::{Block, CodeScanner};
use bitloom::spaced::{SpacedScanner, StrandPolicy};
use reg::Reg;
use std::arch::asm;
use std::cell::UnsafeCell;
use std::io::BufRead;
use std::time::Instant;

pub const SUM: u8 = 0;
pub const BARRIER: u8 = 1;
pub const WRITE: u8 = 2;

#[repr(align(64))]
struct Ring(UnsafeCell<[u64; (1 << 13) + 8]>);
unsafe impl Sync for Ring {}
// A vector that starts at the last word fits.
static RING: Ring = Ring(UnsafeCell::new([0; (1 << 13) + 8]));

struct Out<const MODE: u8> {
    acc: u64,
    vec: Reg,
    at: usize,
    ring: *mut u64,
}

impl<const MODE: u8> Out<MODE> {
    #[inline(always)]
    fn new() -> Self {
        Self {
            acc: 0,
            vec: reg::zero(),
            at: 0,
            ring: RING.0.get().cast(),
        }
    }
    #[inline(always)]
    fn one(&mut self, v: u64) {
        unsafe {
            match MODE {
                SUM => self.acc = self.acc.wrapping_add(v),
                BARRIER => asm!("/* {} */", in(reg) v, options(nomem, nostack, preserves_flags)),
                _ => {
                    *self.ring.add(self.at & 8191) = v;
                    self.at += 1;
                }
            }
        }
    }
    #[inline(always)]
    fn vec(&mut self, v: Reg) {
        match MODE {
            SUM => self.vec = reg::add(self.vec, v),
            BARRIER => reg::keep(v),
            _ => {
                unsafe { reg::store(self.ring.add(self.at & 8191), v) };
                self.at += reg::LANES;
            }
        }
    }
    // Dead lanes are cleared, as in the C++ worker.
    #[inline(always)]
    fn block(&mut self, block: &Block) {
        for i in (0..8).step_by(reg::LANES) {
            let mut v = unsafe { reg::load(block.codes().as_ptr().add(i)) };
            if !block.is_full() {
                v = reg::live(v, u64::from(block.live()) >> i);
            }
            self.vec(v);
        }
    }
    #[inline(always)]
    fn done(self) -> u64 {
        unsafe { asm!("/* {} */", in(reg) self.ring, options(nostack, preserves_flags)) };
        reg::sum(self.vec).wrapping_add(self.acc)
    }
}

type Case<'a> = (String, Box<dyn Fn() -> u64 + 'a>);

fn name(family: &str, strand: &str, input: &str, call: &str, mode: u8) -> String {
    let sink = ["sum", "barrier", "write"][mode as usize];
    format!("{family}.{strand}.{input}.{call}.{sink}")
}

type Inputs<'a> = [(&'static str, Record<'a>); 4];

/// k is a constant here. FISK takes it at run time and selects one of 32
/// loops, each with its own constant, so that its speed is the same either
/// way. Build with `runtime-k` to hide k from the compiler. Report both.
#[inline(always)]
fn scanner<const K: usize>() -> CodeScanner {
    CodeScanner::new(if cfg!(feature = "runtime-k") {
        std::hint::black_box(K)
    } else {
        K
    })
    .unwrap()
}

fn kmers<'a, F: Format, const M: u8>(cases: &mut Vec<Case<'a>>, tag: &str, inputs: Inputs<'a>) {
    kmers_of::<F, M, 21>(cases, tag, inputs);
    kmers_of::<F, M, 31>(cases, tag, inputs);
}

fn kmers_of<'a, F: Format, const M: u8, const K: usize>(
    cases: &mut Vec<Case<'a>>,
    tag: &str,
    inputs: Inputs<'a>,
) {
    {
        let family = format!("k{K}{tag}");
        for (input, r) in inputs {
            let mut add =
                |strand, call, run| cases.push((name(&family, strand, input, call, M), run));
            add(
                "forward",
                "word",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.scan(
                        r,
                        #[inline(always)]
                        |_, a| o.one(a),
                    );
                    o.done()
                }) as Box<dyn Fn() -> u64>,
            );
            add(
                "both",
                "word",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.scan_both(
                        r,
                        #[inline(always)]
                        |_, a, b| {
                            o.one(a);
                            o.one(b)
                        },
                    );
                    o.done()
                }),
            );
            add(
                "canonical",
                "word",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.scan_canonical(
                        r,
                        #[inline(always)]
                        |_, a, _| o.one(a),
                    );
                    o.done()
                }),
            );
            add(
                "forward",
                "block",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.blocks(
                        r,
                        #[inline(always)]
                        |a| o.block(a),
                    );
                    o.done()
                }),
            );
            add(
                "both",
                "block",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.blocks_both(
                        r,
                        #[inline(always)]
                        |a, b| {
                            o.block(a);
                            o.block(b)
                        },
                    );
                    o.done()
                }),
            );
            add(
                "canonical",
                "block",
                Box::new(move || {
                    let (mut o, s) = (Out::<M>::new(), scanner::<K>().format::<F>());
                    s.blocks_canonical(
                        r,
                        #[inline(always)]
                        |a| o.block(a),
                    );
                    o.done()
                }),
            );
        }
    }
}

fn spaced<'a, F: Format, const M: u8>(
    cases: &mut Vec<Case<'a>>,
    family: &str,
    tag: &str,
    inputs: Inputs<'a>,
    s: &'a SpacedScanner<F>,
) {
    let family = format!("{family}{tag}");
    for (input, r) in inputs {
        let mut add = |strand, call, run| cases.push((name(&family, strand, input, call, M), run));
        add(
            "forward",
            "word",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.scan(
                    r,
                    #[inline(always)]
                    |_, _, a| o.one(a),
                );
                o.done()
            }) as Box<dyn Fn() -> u64>,
        );
        add(
            "both",
            "word",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.scan_both(
                    r,
                    #[inline(always)]
                    |_, _, a, b| {
                        if let Some(a) = a {
                            o.one(a)
                        }
                        if let Some(b) = b {
                            o.one(b)
                        }
                    },
                );
                o.done()
            }),
        );
        add(
            "canonical",
            "word",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.scan_canonical(
                    r,
                    StrandPolicy::Both,
                    #[inline(always)]
                    |_, _, a, _| o.one(a),
                );
                o.done()
            }),
        );
        add(
            "forward",
            "block",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.blocks(
                    r,
                    #[inline(always)]
                    |_, a| o.block(a),
                );
                o.done()
            }),
        );
        add(
            "both",
            "block",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.blocks_both(
                    r,
                    #[inline(always)]
                    |_, a, b| {
                        o.block(a);
                        o.block(b)
                    },
                );
                o.done()
            }),
        );
        add(
            "canonical",
            "block",
            Box::new(move || {
                let mut o = Out::<M>::new();
                s.blocks_canonical(
                    r,
                    StrandPolicy::Both,
                    #[inline(always)]
                    |_, a| o.block(a),
                );
                o.done()
            }),
        );
    }
}

fn packing<'a, F: Format>(cases: &mut Vec<Case<'a>>, tag: &str, text: &'a [u8]) {
    for n in [150, 4096, text.len()] {
        let sizes = (n.div_ceil(4), n.div_ceil(8));
        cases.push((format!("pack{n}{tag}.ascii.checked"), Box::new(move || {
            thread_local!(static OUT: UnsafeCell<(Vec<u8>, Vec<u8>)> = const { UnsafeCell::new((Vec::new(), Vec::new())) });
            OUT.with(|out| {
                let (codes, valid) = unsafe { &mut *out.get() };
                let mut sum = 0u64;
                for read in text.chunks_exact(n) {
                    codes.resize(sizes.0, 0);
                    valid.resize(sizes.1, 0);
                    pack_codes::<F>(read, codes, valid);
                    unsafe { asm!("/* {} {} */", in(reg) codes.as_ptr(), in(reg) valid.as_ptr(), options(nostack, preserves_flags)) };
                    // Digits of breaks are unspecified in both libraries.
                    sum += u64::from(valid[0]) + if valid[0] == 255 { u64::from(codes[0]) } else { 0 };
                }
                sum
            })
        })));
        cases.push((format!("pack{n}{tag}.ascii.trusted"), Box::new(move || {
            thread_local!(static OUT: UnsafeCell<Vec<u8>> = const { UnsafeCell::new(Vec::new()) });
            OUT.with(|out| {
                let codes = unsafe { &mut *out.get() };
                let mut sum = 0u64;
                for read in text.chunks_exact(n) {
                    codes.resize(sizes.0, 0);
                    pack_codes_trusted::<F>(read, codes);
                    unsafe { asm!("/* {} */", in(reg) codes.as_ptr(), options(nostack, preserves_flags)) };
                    sum += u64::from(codes[0]);
                }
                sum
            })
        })));
    }
}

fn owner<'a>(cases: &mut Vec<Case<'a>>, text: &'a [u8]) {
    for n in [150, 4096, text.len()] {
        for trusted in [false, true] {
            let tail = if trusted { "trusted" } else { "checked" };
            let dna = UnsafeCell::new(PackedDna::default());
            cases.push((format!("pack{n}.ascii.{tail}+owned"), Box::new(move || {
                let dna = unsafe { &mut *dna.get() };
                let mut sum = 0u64;
                for read in text.chunks_exact(n) {
                    if trusted { dna.repack_trusted(read) } else { dna.repack(read) }
                    unsafe { asm!("/* {} */", in(reg) dna.payload().as_ptr(), options(nostack, preserves_flags)) };
                    sum += u64::from(dna.payload()[0]);
                }
                sum
            })));
        }
    }
}

fn lengths<'a>(cases: &mut Vec<Case<'a>>, text: &'a [u8], dnas: &'a [Vec<PackedDna>]) {
    for (n, dnas) in LENGTHS.into_iter().zip(dnas) {
        for packed in [false, true] {
            let tail = if packed { "packed" } else { "ascii" };
            // Inlined like every other case, and like FISK's.
            cases.push((
                format!("len{n}-{tail}.forward.write"),
                reads(
                    text,
                    n,
                    packed.then_some(dnas),
                    #[inline(always)]
                    move |r: Record<'_>, o: &mut Out<WRITE>| {
                        scanner::<31>().scan(
                            r,
                            #[inline(always)]
                            |_, a| o.one(a),
                        )
                    },
                ),
            ));
            cases.push((
                format!("len{n}-{tail}.canonical.write"),
                reads(
                    text,
                    n,
                    packed.then_some(dnas),
                    #[inline(always)]
                    move |r: Record<'_>, o: &mut Out<WRITE>| {
                        scanner::<31>().scan_canonical(
                            r,
                            #[inline(always)]
                            |_, a, _| o.one(a),
                        )
                    },
                ),
            ));
        }
    }
}

fn reads<'a>(
    text: &'a [u8],
    n: usize,
    dnas: Option<&'a Vec<PackedDna>>,
    scan: impl Fn(Record<'_>, &mut Out<WRITE>) + 'a,
) -> Box<dyn Fn() -> u64 + 'a> {
    Box::new(move || {
        let mut o = Out::<WRITE>::new();
        match dnas {
            Some(dnas) => {
                for dna in dnas {
                    scan(dna.into(), &mut o)
                }
            }
            None => {
                for read in text.chunks_exact(n) {
                    scan(read.into(), &mut o)
                }
            }
        }
        o.done()
    })
}

const LENGTHS: [usize; 5] = [33, 64, 150, 1000, 262144];
const SPANS: [usize; 10] = [8, 16, 24, 32, 33, 40, 57, 64, 96, 128];

fn sweep(span: usize) -> String {
    let w = 32.min(span.min(2).max((2 * span).div_ceil(3)));
    let mut m = vec![b'0'; span];
    m[0] = b'1';
    for i in 0..w * usize::from(w > 1) {
        m[(i * (span - 1) + (w - 1) / 2) / (w - 1)] = b'1';
    }
    m[span - 1] = b'1';
    String::from_utf8(m).unwrap()
}

fn spans<'a>(cases: &mut Vec<Case<'a>>, dna: &'a PackedDna) {
    for span in SPANS {
        let s = SpacedScanner::new([sweep(span)]).unwrap();
        let t = s.clone();
        cases.push((
            format!("span{span}.forward.write"),
            Box::new(move || {
                let mut o = Out::<WRITE>::new();
                s.scan(
                    dna,
                    #[inline(always)]
                    |_, _, a| o.one(a),
                );
                o.done()
            }),
        ));
        cases.push((
            format!("span{span}.canonical.write"),
            Box::new(move || {
                let mut o = Out::<WRITE>::new();
                t.scan_canonical(
                    dna,
                    StrandPolicy::Both,
                    #[inline(always)]
                    |_, _, a, _| o.one(a),
                );
                o.done()
            }),
        ));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let [_, group, filter, sample, rounds] = args.as_slice() else {
        panic!("GROUP FILTER SAMPLE_US ROUNDS")
    };
    let (sample, rounds): (f64, usize) = (
        sample.parse::<f64>().unwrap() * 1e3,
        rounds.parse().unwrap(),
    );
    let mut lines = std::io::stdin().lock().lines().map(Result::unwrap);
    let text = lines.next().unwrap().into_bytes();
    let masks: Vec<String> = lines.collect();
    let (ck, un) = (PackedDna::encode(&text), PackedDna::encode_trusted(&text));
    let inputs: Inputs = [
        ("ascii.checked", (&text).into()),
        ("ascii.trusted", Record::Trusted(&text)),
        ("packed.checked", (&ck).into()),
        ("packed.trusted", (&un).into()),
    ];
    if group == "info" {
        println!("{}", bitloom::backend());
        println!("reads blocks {} bytes at a time", 8 * reg::LANES);
        return;
    }
    let count = if group == "one" { 1 } else { masks.len() };
    let msb = SpacedScanner::new(&masks[..count]).unwrap();
    let lsb = msb.clone().format::<AcgtLsb>();
    let dnas: Vec<Vec<_>> = LENGTHS
        .iter()
        .map(|&n| text.chunks_exact(n).map(PackedDna::encode).collect())
        .collect();
    let mut cases = Vec::new();
    match group.as_str() {
        "kmers" => {
            kmers::<AcgtMsb, SUM>(&mut cases, "", inputs);
            kmers::<AcgtMsb, BARRIER>(&mut cases, "", inputs);
            kmers::<AcgtMsb, WRITE>(&mut cases, "", inputs);
            kmers::<AcgtLsb, SUM>(&mut cases, "-lsb", inputs);
            kmers::<AcgtLsb, BARRIER>(&mut cases, "-lsb", inputs);
            kmers::<AcgtLsb, WRITE>(&mut cases, "-lsb", inputs);
        }
        "one" | "set" => {
            spaced::<AcgtMsb, SUM>(&mut cases, group, "", inputs, &msb);
            spaced::<AcgtMsb, BARRIER>(&mut cases, group, "", inputs, &msb);
            spaced::<AcgtMsb, WRITE>(&mut cases, group, "", inputs, &msb);
            spaced::<AcgtLsb, SUM>(&mut cases, group, "-lsb", inputs, &lsb);
            spaced::<AcgtLsb, BARRIER>(&mut cases, group, "-lsb", inputs, &lsb);
            spaced::<AcgtLsb, WRITE>(&mut cases, group, "-lsb", inputs, &lsb);
        }
        "other" => {
            packing::<AcgtMsb>(&mut cases, "", &text);
            packing::<AcgtLsb>(&mut cases, "-lsb", &text);
            packing::<ActgMsb>(&mut cases, "-actg", &text);
            packing::<ActgLsb>(&mut cases, "-actg-lsb", &text);
            owner(&mut cases, &text);
            lengths(&mut cases, &text, &dnas);
            spans(&mut cases, &ck);
        }
        _ => panic!("unknown group"),
    }
    // Trusted input must not have breaks.
    let broken = text.iter().any(|b| !b"ACGTacgt".contains(b));
    cases.retain(|c| c.0.contains(filter.as_str()) && !(broken && c.0.contains("trusted")));
    if cfg!(feature = "halves") {
        cases.retain(|c| c.0.contains(".block."));
    }
    let mut ns = vec![Vec::new(); cases.len()];
    let mut state = vec![(1u64, 0u64); cases.len()];
    for round in 0..rounds {
        for (i, (_, run)) in cases.iter().enumerate() {
            loop {
                let (passes, sum) = &mut state[i];
                let start = Instant::now();
                for _ in 0..*passes {
                    *sum = run();
                }
                let d = start.elapsed().as_nanos() as f64;
                if round == 0 && d < sample {
                    *passes =
                        (*passes + 1).max((*passes as f64 * (1.2 * sample / d).min(16.0)) as u64);
                    continue;
                }
                ns[i].push(d / *passes as f64);
                break;
            }
        }
    }
    for ((case, times), state) in cases.iter().zip(&mut ns).zip(&state) {
        times.sort_by(f64::total_cmp);
        let method = if case.0.contains(".block.") {
            format!("{}-byte reads", 8 * reg::LANES)
        } else {
            "bitloom".into()
        };
        println!(
            "{},{method},{:.1},{:.1},{}",
            case.0,
            times[0],
            times[times.len() / 2],
            state.1
        );
    }
}
