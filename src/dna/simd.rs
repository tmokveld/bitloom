use wide::u8x16;

// Each group of four bases contributes one high-pair-first payload byte;
// each group of eight contributes one low-bit-first validity byte.
#[inline]
fn weighted(input: [u8; 16]) -> (u8x16, u8x16) {
    let x = u8x16::from_array(input) | u8x16::splat(32);
    let (digits, live) = if cfg!(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "ssse3",
        target_feature = "simd128"
    )) {
        let index = x & u8x16::splat(15);
        let bases = u8x16::from_array(*b"\0a\0ct\0\0g\0\0\0\0\0\0\0\0");
        let codes = u8x16::from_array([0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0]);
        // Check the whole byte, not just the low nibble. Unused table
        // entries are zero and can never equal x after setting bit five.
        let live = x.simd_eq(bases.shuffle(index));
        (live & codes.shuffle(index), live)
    } else {
        // Baseline x86-64 has vector compares but no byte shuffle.
        let a = x.simd_eq(u8x16::splat(b'a'));
        let c = x.simd_eq(u8x16::splat(b'c'));
        let g = x.simd_eq(u8x16::splat(b'g'));
        let t = x.simd_eq(u8x16::splat(b't'));
        let low = (c | t) & u8x16::splat(1);
        let high = (g | t) & u8x16::splat(2);
        (low | high, a | c | g | t)
    };
    let pairs = u8x16::from_array([64, 16, 4, 1, 64, 16, 4, 1, 64, 16, 4, 1, 64, 16, 4, 1]);
    let flags = u8x16::from_array([1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128]);
    (digits * pairs, live & flags)
}

#[inline]
fn adjacent(a: u8x16, b: u8x16) -> u8x16 {
    let (a, b) = (a.to_array(), b.to_array());
    let even = u8x16::from_array([
        a[0], a[2], a[4], a[6], a[8], a[10], a[12], a[14], b[0], b[2], b[4], b[6], b[8], b[10],
        b[12], b[14],
    ]);
    let odd = u8x16::from_array([
        a[1], a[3], a[5], a[7], a[9], a[11], a[13], a[15], b[1], b[3], b[5], b[7], b[9], b[11],
        b[13], b[15],
    ]);
    even + odd
}

#[inline]
pub(super) fn pack(bytes: &[u8; 32]) -> (u64, u32) {
    let [left, right]: [[u8; 16]; 2] = bytes.as_chunks::<16>().0.try_into().unwrap();
    let (a, va) = weighted(left);
    let (b, vb) = weighted(right);
    let quads = adjacent(adjacent(a, b), adjacent(va, vb));
    // Only lanes 4..8 of the last reduction are live. Carries in the
    // discarded sums of adjacent payload bytes cannot enter these lanes.
    let flags = adjacent(quads, quads);
    (
        u64::from_be_bytes(quads.to_array()[..8].try_into().unwrap()),
        u32::from_le_bytes(flags.to_array()[4..8].try_into().unwrap()),
    )
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
pub(super) use nibbles::pack128;

/// Packing 128 bases with shifts and table lookups on whole vectors.
///
/// The first and second 64 bases share each byte, in its high and its low
/// nibble. Every step then works on twice as many bases, and a last pair of
/// nibble merges separates the two streams again.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
mod nibbles {
    use crate::format::{Encoding, Format, lsb};
    use wide::{ShuffleExt, u8x16};

    #[inline(always)]
    fn splat(byte: u8) -> u8x16 {
        u8x16::splat(byte)
    }

    /// The lanes with even and with odd index.
    #[inline(always)]
    fn unzip(a: u8x16, b: u8x16) -> (u8x16, u8x16) {
        let pick = |odd: usize| {
            let (a, b) = (a.to_array(), b.to_array());
            u8x16::from_array([
                a[odd],
                a[2 + odd],
                a[4 + odd],
                a[6 + odd],
                a[8 + odd],
                a[10 + odd],
                a[12 + odd],
                a[14 + odd],
                b[odd],
                b[2 + odd],
                b[4 + odd],
                b[6 + odd],
                b[8 + odd],
                b[10 + odd],
                b[12 + odd],
                b[14 + odd],
            ])
        };
        (pick(0), pick(1))
    }

    /// Low nibbles of both arguments, or high nibbles of both.
    #[inline(always)]
    fn lows(high: u8x16, low: u8x16) -> u8x16 {
        (low & splat(0x0f)) | (high << 4u32)
    }

    #[inline(always)]
    fn highs(high: u8x16, low: u8x16) -> u8x16 {
        (high & splat(0xf0)) | (low >> 4u32)
    }

    /// Bits 0b1dd for the letters in either case, where dd is the digit.
    /// Zero for all other bytes.
    #[inline(always)]
    fn classify<F: Format>(bytes: u8x16) -> u8x16 {
        const fn table(letters: &[u8; 4]) -> [[u8; 16]; 2] {
            let mut table = [[0; 16]; 2];
            let mut digit = 0;
            while digit < 4 {
                let index = letters[digit] as usize - 64;
                table[index / 16][index % 16] = 4 + digit as u8;
                digit += 1;
            }
            table
        }
        const ACGT: [[u8; 16]; 2] = table(b"ACGT");
        const ACTG: [[u8; 16]; 2] = table(b"ACTG");
        let table = match F::ENCODING {
            Encoding::Acgt => ACGT,
            Encoding::Actg => ACTG,
        };
        // Indices from 32 on, which include all bytes from 128, give zero.
        table
            .map(u8x16::from_array)
            .shuffle_zeroing((bytes & splat(0xdf)) ^ splat(0x40))
    }

    #[inline(always)]
    pub(in crate::dna) fn pack128<F: Format, const CHECK: bool>(
        bytes: &[u8; 128],
        branch: bool,
    ) -> ([u8; 32], [u64; 2]) {
        let load = |i: usize| u8x16::from_array(bytes.as_chunks().0[i]);
        // The base that goes to the higher bits, then the other.
        let order = |(even, odd)| if lsb::<F>() { (odd, even) } else { (even, odd) };
        let codes = |first: u8x16, second: u8x16| {
            let mut out = [0; 32];
            let halves = out.as_chunks_mut().0;
            (halves[0], halves[1]) = (first.to_array(), second.to_array());
            out
        };
        if !CHECK {
            // Bits one and two of a letter tell the four apart.
            let mixed = [0, 1, 2, 3].map(|i| lows(load(i), load(i + 4)));
            let join = |a, b| {
                let (high, low) = order(unzip(a, b));
                splat(0xcc).bitselect(high << 1u32, low >> 1u32)
            };
            let (high, low) = order(unzip(join(mixed[0], mixed[1]), join(mixed[2], mixed[3])));
            let digits = |x: u8x16| match F::ENCODING {
                Encoding::Acgt => x ^ ((x >> 1u32) & splat(0x55)),
                Encoding::Actg => x,
            };
            let codes = codes(digits(highs(high, low)), digits(lows(high, low)));
            return (codes, [u64::MAX; 2]);
        }
        let mixed = [0, 1, 2, 3].map(|i| {
            let (first, second) = (classify::<F>(load(i)), classify::<F>(load(i + 4)));
            (first << 4u32) | second
        });
        let (a, b) = (unzip(mixed[0], mixed[1]), unzip(mixed[2], mixed[3]));
        let join = |pair| {
            let (high, low) = order(pair);
            splat(0xcc).bitselect(high << 2u32, low)
        };
        let (high, low) = order(unzip(join(a), join(b)));
        let codes = codes(highs(high, low), lows(high, low));
        // Mostly there is no break, and the flags take a third of the work.
        let all = mixed[0] & mixed[1] & mixed[2] & mixed[3];
        const FLAGS: u128 = u128::from_ne_bytes([0x44; 16]);
        if branch && u128::from_ne_bytes(all.to_array()) & FLAGS == FLAGS {
            return (codes, [u64::MAX; 2]);
        }
        // The flags of two, then four, then eight bases, first base low.
        let join = |(even, odd): (u8x16, u8x16)| splat(0x44).bitselect(even, odd << 1u32);
        let (even, odd) = unzip(join(a), join(b));
        let fours = splat(0xcc).bitselect(odd, even >> 2u32);
        let (even, odd) = unzip(fours, fours);
        let flags = |x: u8x16| u64::from_le_bytes(x.to_array().as_chunks().0[0]);
        (codes, [flags(highs(odd, even)), flags(lows(odd, even))])
    }
}
