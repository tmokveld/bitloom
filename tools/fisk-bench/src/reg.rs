//! The widest register of 64-bit lanes that the build has, for block sinks.
use std::arch::asm;

pub use imp::*;

#[cfg(target_arch = "aarch64")]
mod imp {
    use super::asm;
    use std::arch::aarch64::*;
    pub type Reg = uint64x2_t;
    pub const LANES: usize = 2;

    #[inline(always)]
    pub fn zero() -> Reg {
        unsafe { vdupq_n_u64(0) }
    }
    #[inline(always)]
    pub fn add(a: Reg, b: Reg) -> Reg {
        unsafe { vaddq_u64(a, b) }
    }
    #[inline(always)]
    pub unsafe fn load(p: *const u64) -> Reg {
        unsafe { vld1q_u64(p) }
    }
    #[inline(always)]
    pub unsafe fn store(p: *mut u64, v: Reg) {
        unsafe { vst1q_u64(p, v) }
    }
    #[inline(always)]
    pub fn keep(v: Reg) {
        unsafe { asm!("/* {0:v} */", in(vreg) v, options(nomem, nostack, preserves_flags)) }
    }
    /// Lane i of `v` if bit i of `live` is set, otherwise zero.
    #[inline(always)]
    pub fn live(v: Reg, live: u64) -> Reg {
        let bits = [(live & 1).wrapping_neg(), (live >> 1 & 1).wrapping_neg()];
        unsafe { vandq_u64(v, vld1q_u64(bits.as_ptr())) }
    }
    #[inline(always)]
    pub fn sum(v: Reg) -> u64 {
        unsafe { vgetq_lane_u64::<0>(v).wrapping_add(vgetq_lane_u64::<1>(v)) }
    }
}

#[cfg(all(target_arch = "x86_64", not(target_feature = "avx2")))]
mod imp {
    use super::asm;
    use std::arch::x86_64::*;
    pub type Reg = __m128i;
    pub const LANES: usize = 2;

    #[inline(always)]
    pub fn zero() -> Reg {
        unsafe { _mm_setzero_si128() }
    }
    #[inline(always)]
    pub fn add(a: Reg, b: Reg) -> Reg {
        unsafe { _mm_add_epi64(a, b) }
    }
    #[inline(always)]
    pub unsafe fn load(p: *const u64) -> Reg {
        unsafe { _mm_loadu_si128(p.cast()) }
    }
    #[inline(always)]
    pub unsafe fn store(p: *mut u64, v: Reg) {
        unsafe { _mm_storeu_si128(p.cast(), v) }
    }
    #[inline(always)]
    pub fn keep(v: Reg) {
        unsafe { asm!("/* {} */", in(xmm_reg) v, options(nomem, nostack, preserves_flags)) }
    }
    /// Lane i of `v` if bit i of `live` is set, otherwise zero.
    #[inline(always)]
    pub fn live(v: Reg, live: u64) -> Reg {
        let bits = [(live & 1).wrapping_neg(), (live >> 1 & 1).wrapping_neg()];
        unsafe { _mm_and_si128(v, _mm_loadu_si128(bits.as_ptr().cast())) }
    }
    #[inline(always)]
    pub fn sum(v: Reg) -> u64 {
        let mut lanes = [0u64; LANES];
        unsafe { store(lanes.as_mut_ptr(), v) };
        lanes.iter().fold(0, |a, &b| a.wrapping_add(b))
    }
}

#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx2",
    any(feature = "halves", not(target_feature = "avx512f"))
))]
mod imp {
    use super::asm;
    use std::arch::x86_64::*;
    pub type Reg = __m256i;
    pub const LANES: usize = 4;

    #[inline(always)]
    pub fn zero() -> Reg {
        unsafe { _mm256_setzero_si256() }
    }
    #[inline(always)]
    pub fn add(a: Reg, b: Reg) -> Reg {
        unsafe { _mm256_add_epi64(a, b) }
    }
    #[inline(always)]
    pub unsafe fn load(p: *const u64) -> Reg {
        unsafe { _mm256_loadu_si256(p.cast()) }
    }
    #[inline(always)]
    pub unsafe fn store(p: *mut u64, v: Reg) {
        unsafe { _mm256_storeu_si256(p.cast(), v) }
    }
    #[inline(always)]
    pub fn keep(v: Reg) {
        unsafe { asm!("/* {} */", in(ymm_reg) v, options(nomem, nostack, preserves_flags)) }
    }
    /// Lane i of `v` if bit i of `live` is set, otherwise zero.
    #[inline(always)]
    pub fn live(v: Reg, live: u64) -> Reg {
        unsafe {
            let bit = _mm256_setr_epi64x(1, 2, 4, 8);
            let set = _mm256_and_si256(_mm256_set1_epi64x(live as i64), bit);
            _mm256_and_si256(v, _mm256_cmpeq_epi64(set, bit))
        }
    }
    #[inline(always)]
    pub fn sum(v: Reg) -> u64 {
        let mut lanes = [0u64; LANES];
        unsafe { store(lanes.as_mut_ptr(), v) };
        lanes.iter().fold(0, |a, &b| a.wrapping_add(b))
    }
}

#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx512f",
    not(feature = "halves")
))]
mod imp {
    use super::asm;
    use std::arch::x86_64::*;
    pub type Reg = __m512i;
    pub const LANES: usize = 8;

    #[inline(always)]
    pub fn zero() -> Reg {
        unsafe { _mm512_setzero_si512() }
    }
    #[inline(always)]
    pub fn add(a: Reg, b: Reg) -> Reg {
        unsafe { _mm512_add_epi64(a, b) }
    }
    #[inline(always)]
    pub unsafe fn load(p: *const u64) -> Reg {
        unsafe { _mm512_loadu_si512(p.cast()) }
    }
    #[inline(always)]
    pub unsafe fn store(p: *mut u64, v: Reg) {
        unsafe { _mm512_storeu_si512(p.cast(), v) }
    }
    #[inline(always)]
    pub fn keep(v: Reg) {
        unsafe { asm!("/* {} */", in(zmm_reg) v, options(nomem, nostack, preserves_flags)) }
    }
    /// Lane i of `v` if bit i of `live` is set, otherwise zero.
    #[inline(always)]
    pub fn live(v: Reg, live: u64) -> Reg {
        unsafe { _mm512_maskz_mov_epi64(live as u8, v) }
    }
    #[inline(always)]
    pub fn sum(v: Reg) -> u64 {
        let mut lanes = [0u64; LANES];
        unsafe { store(lanes.as_mut_ptr(), v) };
        lanes.iter().fold(0, |a, &b| a.wrapping_add(b))
    }
}
