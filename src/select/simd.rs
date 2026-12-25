//! Eight lanes at once, with the `simd` feature.

use super::lanes::{ROOM, append_each};
use wide::{u8x16, u16x8, u32x8};

pub(super) type V = u32x8;
/// Positions of eight elements.
pub(super) type P = u16x8;

#[inline(always)]
pub(super) const fn splat(x: u32) -> V {
    V::from_array([x; 8])
}

/// The low halves of all lanes.
#[inline(always)]
pub(super) fn positions(x: V) -> P {
    let x = x.to_array();
    let mut out = [0; 8];
    let mut i = 0;
    while i < 8 {
        out[i] = x[i] as u16;
        i += 1;
    }
    P::from_array(out)
}

/// For each set of lanes to drop, where the bytes of the others come from.
const KEEP: [[u8; 16]; 256] = {
    let mut table = [[0; 16]; 256];
    let mut drop = 0;
    while drop < 256 {
        let (mut lane, mut n) = (0, 0);
        while lane < 8 {
            if drop >> lane & 1 == 0 {
                table[drop][2 * n] = 2 * lane;
                table[drop][2 * n + 1] = 2 * lane + 1;
                n += 1;
            }
            lane += 1;
        }
        drop += 1;
    }
    table
};

/// How many lanes remain. Not every processor can count bits quickly.
const KEPT: [u8; 256] = {
    let mut table = [0; 256];
    let mut drop = 0;
    while drop < 256 {
        table[drop] = (drop as u8).count_zeros() as u8;
        drop += 1;
    }
    table
};

/// Rows become columns.
#[inline(always)]
fn transpose(rows: [P; 8]) -> [P; 8] {
    // Each round interleaves the first half with the second.
    #[inline(always)]
    fn round(x: [P; 8]) -> [P; 8] {
        [
            x[0].interleave_low(x[4]),
            x[0].interleave_high(x[4]),
            x[1].interleave_low(x[5]),
            x[1].interleave_high(x[5]),
            x[2].interleave_low(x[6]),
            x[2].interleave_high(x[6]),
            x[3].interleave_low(x[7]),
            x[3].interleave_high(x[7]),
        ]
    }
    round(round(round(rows)))
}

/// Append the lanes of `x` that are not in `drop` to `out[..n]` and return the
/// new `n`. All of the eight values from `n` on are overwritten.
#[inline(always)]
fn keep(x: P, drop: u8, out: &mut [u16; ROOM], n: usize) -> usize {
    let bytes = x.to_array().map(u16::to_le_bytes);
    let bytes = u8x16::from_array(*bytes.as_flattened().first_chunk().unwrap());
    let kept = bytes.shuffle(u8x16::from_array(KEEP[usize::from(drop)]));
    let out = out[n..].first_chunk_mut::<8>().unwrap();
    for (out, bytes) in out.iter_mut().zip(kept.to_array().as_chunks().0) {
        *out = u16::from_le_bytes(*bytes);
    }
    n + usize::from(KEPT[usize::from(drop)])
}

/// See [`append_each`].
#[inline(always)]
pub(super) fn append_columns<const REPEATS: bool, const ZEROS: bool>(
    last: P,
    rows: [P; 8],
    out: &mut [[u16; ROOM]; 8],
    n: &mut [usize; 8],
) {
    if cfg!(all(target_feature = "sse2", not(target_feature = "ssse3"))) {
        // There is no instruction for the shuffle in `keep`.
        return append_each::<REPEATS, ZEROS>(last.to_array(), rows.map(|x| x.to_array()), out, n);
    }
    // Comparing rows finds the repetitions of all columns at once.
    const BITS: [P; 8] = {
        let mut bits = [P::from_array([0; 8]); 8];
        let mut i = 0;
        while i < 8 {
            bits[i] = P::from_array([1 << i; 8]);
            i += 1;
        }
        bits
    };
    let mut drop = P::ZERO;
    let mut before = last;
    let mut i = 0;
    while i < 8 {
        let mut same = P::ZERO;
        if REPEATS {
            same = before.simd_eq(rows[i]);
        }
        if ZEROS {
            same |= rows[i].simd_eq(P::ZERO);
        }
        drop |= same & BITS[i];
        before = rows[i];
        i += 1;
    }
    let drop = drop.to_array();
    let columns = transpose(rows);
    let mut i = 0;
    while i < 8 {
        n[i] = keep(columns[i], drop[i] as u8, &mut out[i], n[i]);
        i += 1;
    }
}
