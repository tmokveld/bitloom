use crate::format::{Encoding, Format, Layout};

// Work on spellings, not rolling words. Compute each place independently so
// a production shift, mask or reset error cannot propagate into the oracle.
pub(crate) fn pack(bases: &[u8]) -> Option<u64> {
    let mut bits = 0;
    for (place, byte) in bases.iter().rev().enumerate() {
        let digit = match byte.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        bits += digit * 4u64.pow(place as u32);
    }
    Some(bits)
}

pub(crate) fn reverse_complement(uppercase: &[u8]) -> Vec<u8> {
    uppercase
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => panic!("not uppercase DNA"),
        })
        .collect()
}

pub(crate) fn windows(sequence: &[u8], k: usize) -> impl Iterator<Item = (usize, u64)> {
    sequence
        .windows(k)
        .enumerate()
        .filter_map(|(start, bases)| Some((start, pack(bases)?)))
}

/// The code of a spelling in any format, one independent place at a time.
pub(crate) fn code<F: Format>(bases: &[u8]) -> Option<u64> {
    let digits: &[u8; 4] = match F::ENCODING {
        Encoding::Acgt => b"ACGT",
        Encoding::Actg => b"ACTG",
    };
    let mut code = 0;
    for (i, byte) in bases.iter().enumerate() {
        let digit = digits
            .iter()
            .position(|d| *d == byte.to_ascii_uppercase())?;
        let place = match F::LAYOUT {
            Layout::Msb => bases.len() - 1 - i,
            Layout::Lsb => i,
        };
        code += digit as u64 * 4u64.pow(place as u32);
    }
    Some(code)
}

/// The opposite strand, with every other byte turned into N.
pub(crate) fn opposite(bases: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for base in bases {
        out.insert(
            0,
            match base.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            },
        );
    }
    out
}

/// Deterministic noise for test records.
pub(crate) fn random(mut state: u32) -> impl FnMut() -> usize {
    move || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as usize
    }
}

/// A record with `breaks` in 256 bytes replaced by arbitrary values.
pub(crate) fn record(draw: &mut impl FnMut() -> usize, len: usize, breaks: usize) -> Vec<u8> {
    let mut byte = || {
        if draw() % 256 < breaks {
            (draw() >> 8) as u8
        } else {
            b"ACGTacgt"[draw() % 8]
        }
    };
    (0..len).map(|_| byte()).collect()
}
