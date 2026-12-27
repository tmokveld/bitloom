//! The records and the clock of both benchmarks.

use std::time::Duration;

const TARGET: Duration = Duration::from_millis(4);

/// `uniform` and `mixed-n` of the same length.
pub fn records() -> [Vec<u8>; 2] {
    let mut state = 0x6b6d_6572_u32;
    let mut draw = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state
    };
    let uniform: Vec<u8> = (0..150 * 2048)
        .map(|_| b"ACGT"[(draw() % 4) as usize])
        .collect();
    let mut mixed = uniform.clone();
    for byte in &mut mixed {
        if draw().is_multiple_of(100) {
            *byte = b'N';
        } else if draw().is_multiple_of(2) {
            *byte = byte.to_ascii_lowercase();
        }
    }
    [uniform, mixed]
}

/// The other strand, without the packed reverse operation.
pub fn complement(record: &[u8]) -> Vec<u8> {
    record
        .iter()
        .rev()
        .map(|byte| match byte.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Median seconds per pass of each job. `time` takes a job and a number of
/// passes. The order of the jobs rotates from round to round.
pub fn sample<const N: usize>(mut time: impl FnMut(usize, usize) -> Duration) -> [f64; N] {
    let passes: [usize; N] = std::array::from_fn(|i| {
        let mut n = 1;
        while time(i, n) < TARGET {
            n *= 2;
        }
        n
    });
    let mut samples = [[Duration::ZERO; N]; N];
    for (round, row) in samples.iter_mut().enumerate() {
        for offset in 0..N {
            let i = (round + offset) % N;
            row[i] = time(i, passes[i]);
        }
    }
    std::array::from_fn(|i| {
        let mut times = samples.each_ref().map(|row| row[i]);
        times.sort_unstable();
        times[N / 2].as_secs_f64() / passes[i] as f64
    })
}
