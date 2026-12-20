// Work on spellings, not rolling words. Compute each place independently so
// a production shift, mask or reset error cannot propagate into the oracle.
pub(super) fn pack(bases: &[u8]) -> Option<u64> {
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

pub(super) fn reverse_complement(uppercase: &[u8]) -> Vec<u8> {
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

pub(super) fn windows(sequence: &[u8], k: usize) -> impl Iterator<Item = (usize, u64)> {
    sequence
        .windows(k)
        .enumerate()
        .filter_map(|(start, bases)| Some((start, pack(bases)?)))
}
