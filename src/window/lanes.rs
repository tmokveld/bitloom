//! Vectors for the codes of a block, where the `simd` feature supports the target.

/// The word at `byte` of each plane, for `byte <= 8`, little-endian or with
/// `BIG` big-endian. One table lookup reads both from registers.
#[cfg(all(feature = "simd", target_arch = "aarch64", target_feature = "neon"))]
#[inline(always)]
pub(crate) fn columns<const BIG: bool>(planes: [&[u8; 16]; 2], byte: usize) -> wide::u64x2 {
    use wide::{ShuffleExt, u8x16};
    const fn indices(big: bool) -> [[u8; 16]; 9] {
        let mut table = [[0; 16]; 9];
        let mut i = 0;
        while i < 9 * 16 {
            let (byte, lane, j) = (i / 16, i % 16 / 8, i % 8);
            let j = if big { 7 - j } else { j };
            table[byte][i % 16] = (16 * lane + byte + j) as u8;
            i += 1;
        }
        table
    }
    const LITTLE: [[u8; 16]; 9] = indices(false);
    const BIG_ENDIAN: [[u8; 16]; 9] = indices(true);
    let table = if BIG { &BIG_ENDIAN } else { &LITTLE };
    let planes = [u8x16::from_array(*planes[0]), u8x16::from_array(*planes[1])];
    let bytes = planes.shuffle(u8x16::from_array(table[byte])).to_array();
    let words = bytes.as_chunks::<8>().0;
    wide::u64x2::from_array([u64::from_le_bytes(words[0]), u64::from_le_bytes(words[1])])
}

/// The codes at eight starts from 16 bytes of each of two copies of the bases. With
/// `BIG` the first base is in the high digits and `spare` bits are below the last
/// window of a load. One shuffle brings the bytes of each window to its lane, in
/// the order of the code, so that a vector writes all lanes at once.
#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "avx2"))]
#[inline(always)]
pub(crate) fn eight<const BIG: bool>(planes: [&[u8; 16]; 2], mask: u64, spare: u32) -> [u64; 8] {
    /// Where in its copy each byte of the eight windows is.
    const fn bytes(big: bool) -> [u8; 64] {
        let mut table = [0; 64];
        let mut i = 0;
        while i < 64 {
            let j = i % 8;
            table[i] = (i / 32 + if big { 7 - j } else { j }) as u8;
            i += 1;
        }
        table
    }
    let table = const { bytes(BIG) };
    // Bits below each window, which starts at one of two bases of its first byte.
    let below: [u64; 8] = core::array::from_fn(|i| {
        let base = i as u64 % 2;
        if BIG {
            u64::from(spare & 63) + 2 * (1 - base)
        } else {
            2 * base
        }
    });
    let mut both = [0; 32];
    *both.first_chunk_mut::<16>().unwrap() = *planes[0];
    *both.last_chunk_mut::<16>().unwrap() = *planes[1];
    #[cfg(target_feature = "avx512vbmi")]
    {
        use safe_arch::{bitand_m512i, m512i, permute_i8_m512i, shr_each_u64_m512i};
        // This shuffle takes any byte, and every other pair of windows is in the
        // second copy.
        let table: [u8; 64] = core::array::from_fn(|i| table[i] + (i / 16 % 2 * 16) as u8);
        let mut bases = [0; 64];
        *bases.first_chunk_mut::<32>().unwrap() = both;
        let words = permute_i8_m512i(m512i::from(table), m512i::from(bases));
        let words = shr_each_u64_m512i(words, m512i::from(below));
        bitand_m512i(words, m512i::from([mask; 8])).into()
    }
    #[cfg(not(target_feature = "avx512vbmi"))]
    {
        use safe_arch::{bitand_m256i, m256i, shr_each_u64_m256i, shuffle_av_i8z_half_m256i};
        let mut codes = [0; 8];
        let halves = codes.as_chunks_mut::<4>().0.iter_mut();
        let tables = table.as_chunks::<32>().0.iter().zip(below.as_chunks().0);
        for (codes, (table, below)) in halves.zip(tables) {
            let words = shuffle_av_i8z_half_m256i(m256i::from(both), m256i::from(*table));
            let words = shr_each_u64_m256i(words, m256i::from(*below));
            *codes = bitand_m256i(words, m256i::from([mask; 4])).into();
        }
        codes
    }
}

/// The smaller of two codes in each lane.
#[inline(always)]
pub(crate) fn least(a: &[u64; 8], b: &[u64; 8]) -> [u64; 8] {
    let mut codes = [0; 8];
    let pairs = a.as_chunks().0.iter().zip(b.as_chunks().0);
    for (out, (a, b)) in codes.as_chunks_mut().0.iter_mut().zip(pairs) {
        *out = lesser(*a, *b);
    }
    codes
}

#[cfg(all(feature = "simd", target_arch = "x86_64", target_feature = "avx512f"))]
#[inline(always)]
fn lesser(a: [u64; 8], b: [u64; 8]) -> [u64; 8] {
    safe_arch::min_u64_m512i(a.into(), b.into()).into()
}

#[cfg(all(
    feature = "simd",
    target_arch = "x86_64",
    target_feature = "avx2",
    not(target_feature = "avx512f")
))]
#[inline(always)]
fn lesser(a: [u64; 4], b: [u64; 4]) -> [u64; 4] {
    use safe_arch::{bitxor_m256i, blend_varying_i8_m256i, cmp_gt_mask_i64_m256i, m256i};
    let (a, b) = (m256i::from(a), m256i::from(b));
    // The comparison is signed. Compilers leave this out for codes that cannot
    // have the top bit.
    let top = m256i::from([1_u64 << 63; 4]);
    let more = cmp_gt_mask_i64_m256i(bitxor_m256i(a, top), bitxor_m256i(b, top));
    blend_varying_i8_m256i(a, b, more).into()
}

#[cfg(all(feature = "simd", not(target_arch = "x86_64")))]
#[inline(always)]
fn lesser(a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
    let (a, b) = (wide::u64x2::from_array(a), wide::u64x2::from_array(b));
    a.simd_gt(b).bitselect(b, a).to_array()
}

/// SSE2 cannot compare 64-bit lanes, and with AVX2 compilers combine four scalars
/// into one vector.
#[cfg(not(any(
    all(feature = "simd", target_arch = "x86_64", target_feature = "avx2"),
    all(feature = "simd", not(target_arch = "x86_64"))
)))]
#[inline(always)]
fn lesser(a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
    [a[0].min(b[0]), a[1].min(b[1])]
}
