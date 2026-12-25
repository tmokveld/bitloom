//! What the tests of minimizers and syncmers have in common. Hashes come from the
//! spelling of each word. Nothing here is shared with the loops, not even the constants.

use crate::kmer::tests::oracle::{opposite, pack, record};

/// The order from the documentation of minimizers.
fn hash([low, high]: [u64; 2]) -> u64 {
    let modulus = 1u64 << 32;
    let x = (low ^ 0x5bd1_e995) * 0x9e37_79b1 % modulus;
    ((x ^ high) * 0x85eb_ca77 % modulus) >> 16
}

/// The code of a spelling as its last 16 bases and those before.
fn halves(bases: &[u8]) -> Option<[u64; 2]> {
    let (high, low) = bases.split_at(bases.len().saturating_sub(16));
    Some([pack(low)?, pack(high)?])
}

/// The rank of a word, unless it has a break.
pub(crate) fn rank(bases: &[u8], canonical: bool) -> Option<u64> {
    let mut x = halves(bases)?;
    if canonical {
        let y = halves(&opposite(bases))?;
        x = [x[0].min(y[0]), x[1].min(y[1])];
    }
    Some(hash(x))
}

/// Texts with many equal ranks: runs of one base and tandem repeats.
pub(crate) fn repeats(draw: &mut impl FnMut() -> usize, len: usize) -> Vec<u8> {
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

/// Both planes of a record with `N` as the only break, from bits `dp` and `dv` on. Some
/// pairs are across two bytes. There are other digits under clear flags and set bits
/// around the record.
pub(crate) fn planes(text: &[u8], dp: usize, dv: usize) -> (Vec<u8>, Vec<u8>) {
    let mut payload = vec![u8::MAX; (dp + 2 * text.len()).div_ceil(8)];
    let mut validity = vec![u8::MAX; (dv + text.len()).div_ceil(8)];
    for (i, base) in text.iter().enumerate() {
        let digit = b"ACGT".iter().position(|x| *x == base.to_ascii_uppercase());
        let digit = digit.unwrap_or(i % 4);
        for (bit, value) in [(dp + 2 * i, digit >> 1), (dp + 2 * i + 1, digit & 1)] {
            payload[bit / 8] &= !(usize::from(value == 0) << (7 - bit % 8)) as u8;
        }
        if *base == b'N' {
            validity[(dv + i) / 8] &= !(1 << ((dv + i) % 8));
        }
    }
    (payload, validity)
}
