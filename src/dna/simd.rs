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

// Four input vectors fill a complete vector of payload bytes. The flags
// need one more reduction; the two halves of its result are identical.
#[inline]
pub(super) fn pack64(bytes: &[u8; 64]) -> ([u8; 16], [u8; 8]) {
    let [a, b, c, d]: [[u8; 16]; 4] = bytes.as_chunks::<16>().0.try_into().unwrap();
    let (a, va) = weighted(a);
    let (b, vb) = weighted(b);
    let (c, vc) = weighted(c);
    let (d, vd) = weighted(d);
    let digits = adjacent(adjacent(a, b), adjacent(c, d));
    let flags = adjacent(adjacent(va, vb), adjacent(vc, vd));
    (
        digits.to_array(),
        adjacent(flags, flags).to_array()[..8].try_into().unwrap(),
    )
}
