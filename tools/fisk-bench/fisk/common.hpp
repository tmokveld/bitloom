// FISK side of the comparison. Every unit registers its cases, main.cpp times
// them. The sinks and the masks of the span sweep follow the benchmarks of
// FISK (https://github.com/lczech/fisk, MIT License, Copyright (c) 2025-2026
// Lucas Czech), so that both libraries are timed the way FISK times itself.
#pragma once
#include <fisk/fisk.hpp>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
using namespace fisk;
using u64 = std::uint64_t;

struct Input {
    std::string text;
    std::vector<std::string> masks;
};
struct Case {
    std::string name;    // family.strand.input.check.callback.sink
    std::string method;
    std::function<u64()> run;
};
using Cases = std::vector<Case>;
struct Unit {
    Unit(char const* group, void (*add)(Input const&, Cases&));
};

enum { SUM, BARRIER, WRITE };
inline constexpr std::size_t kRing = 1 << 13;
extern u64 ring[kRing + 8]; // A vector that starts at the last word fits.

template <int Mode> struct Out {
    u64 acc = 0;
    std::size_t at = 0;
    FISK_ALWAYS_INLINE void one(u64 v) {
        if constexpr (Mode == SUM) acc += v;
        else if constexpr (Mode == BARRIER) asm volatile("" : : "r"(v));
        else ring[at++ & (kRing - 1)] = v;
    }
#if defined(FISK_HAS_NEON)
    uint64x2_t neon = vdupq_n_u64(0);
    FISK_ALWAYS_INLINE void vec(uint64x2_t v) {
        if constexpr (Mode == SUM) neon = vaddq_u64(neon, v);
        else if constexpr (Mode == BARRIER) asm volatile("" : : "w"(v));
        else { vst1q_u64(&ring[at & (kRing - 1)], v); at += 2; }
    }
#endif
#if defined(FISK_HAS_SSE2)
    __m128i sse2 = _mm_setzero_si128();
    FISK_ALWAYS_INLINE void vec(__m128i v) {
        if constexpr (Mode == SUM) sse2 = _mm_add_epi64(sse2, v);
        else if constexpr (Mode == BARRIER) asm volatile("" : : "x"(v));
        else { _mm_storeu_si128(reinterpret_cast<__m128i*>(&ring[at & (kRing - 1)]), v); at += 2; }
    }
#endif
#if defined(FISK_HAS_AVX2)
    __m256i avx2 = _mm256_setzero_si256();
    FISK_ALWAYS_INLINE void vec(__m256i v) {
        if constexpr (Mode == SUM) avx2 = _mm256_add_epi64(avx2, v);
        else if constexpr (Mode == BARRIER) asm volatile("" : : "x"(v));
        else { _mm256_storeu_si256(reinterpret_cast<__m256i*>(&ring[at & (kRing - 1)]), v); at += 4; }
    }
#endif
#if defined(FISK_HAS_AVX512)
    __m512i avx512 = _mm512_setzero_si512();
    FISK_ALWAYS_INLINE void vec(__m512i v) {
        if constexpr (Mode == SUM) avx512 = _mm512_add_epi64(avx512, v);
        else if constexpr (Mode == BARRIER) asm volatile("" : : "v"(v));
        else { _mm512_storeu_si512(&ring[at & (kRing - 1)], v); at += 8; }
    }
#endif
    FISK_ALWAYS_INLINE u64 done() {
        asm volatile("" : : "r"(ring) : "memory");
        u64 sum = acc;
        if constexpr (Mode == SUM) {
            alignas(64) u64 l[8];
#if defined(FISK_HAS_NEON)
            vst1q_u64(l, neon); sum += l[0] + l[1];
#endif
#if defined(FISK_HAS_SSE2)
            _mm_store_si128(reinterpret_cast<__m128i*>(l), sse2); sum += l[0] + l[1];
#endif
#if defined(FISK_HAS_AVX2)
            _mm256_store_si256(reinterpret_cast<__m256i*>(l), avx2); sum += l[0] + l[1] + l[2] + l[3];
#endif
#if defined(FISK_HAS_AVX512)
            _mm512_store_si512(l, avx512); for (u64 v : l) sum += v;
#endif
        }
        return sum;
    }
};

// Dead lanes become zero, as in consume_valid_lanes() of FISK's benchmarks.
template <class Simd>
FISK_ALWAYS_INLINE typename Simd::simd_vector live(typename Simd::simd_vector v, SimdVectorValidLanes<Simd> valid) {
    if constexpr (sizeof(typename Simd::lane_mask) == sizeof v) return Simd::bitwise_and(v, valid.lane_mask());
#if defined(FISK_HAS_AVX512)
    else return _mm512_maskz_mov_epi64(valid.lane_mask(), v);
#endif
}
template <class O, class V>
FISK_ALWAYS_INLINE void lanes(O& out, V v, std::size_t n) {
    using Simd = typename V::simd;
    if (n == Simd::lanes) out.vec(kmer_value(v));
    else out.vec(live<Simd>(kmer_value(v), {(u64{1} << n) - 1}));
}
template <class O, class V>
FISK_ALWAYS_INLINE void lanes(O& out, V v, SimdVectorValidLanes<typename V::simd> valid) {
    out.vec(live<typename V::simd>(kmer_value(v), valid));
}

// INPUT is 0 to 3: ASCII checked and trusted, then packed checked and trusted.
template <int I> inline constexpr InputCheck kCheck = I % 2 == 0 ? InputCheck::kChecked : InputCheck::kUnchecked;
template <int I, Encoding E, Layout L> auto input(Input const& in) {
    if constexpr (I < 2) return std::string_view(in.text);
    else return pack_sequence<kCheck<I>, E, L>(std::string_view(in.text));
}

std::string name(std::string family, char const* strand, bool packed, bool checked, bool vectors, int sink);

// The vector loops that the automatic choice does not run. It never picks
// AVX-512, and for masks it prefers PEXT to vectors. ALL adds those that it can run.
template <class Simd> struct Arch {
    using simd = Simd;
    char const* name;
};
enum { KMERS, MASK, ALL };
template <int Which, class F> void each_arch([[maybe_unused]] F&& f) {
#if defined(FISK_HAS_NEON)
    if constexpr (Which == ALL) f(Arch<SimdNEON>{"neon"});
#elif defined(FISK_HAS_AVX2)
    if constexpr (Which != KMERS) f(Arch<SimdAVX2>{"avx2"});
#elif defined(FISK_HAS_SSE2)
    if constexpr (Which == ALL) f(Arch<SimdSSE2>{"sse2"});
#endif
#if defined(FISK_HAS_AVX512)
    f(Arch<SimdAVX512>{"avx512"});
#endif
}

enum class Strand { kForward, kBoth, kCanonical };

// Contiguous k-mers with a given arch, called as FISK's own choice calls them.
template <class Simd, Strand S, InputCheck C, Encoding E, Layout L, class Seq, class F>
FISK_ALWAYS_INLINE void kmers_with(Seq const& seq, std::size_t k, F& f) {
    using Candidate = std::conditional_t<
        std::is_same_v<Seq, std::string_view>, detail::KmerCandidateAsciiChunkedSimd<C, E, L, Simd>,
        detail::KmerCandidatePackedBytewiseSimd<C, E, L, Simd>>;
    if constexpr (S == Strand::kForward) Candidate{}.run(k, seq, f);
    else detail::KmerFwRcCandidate<Candidate, S == Strand::kCanonical>{}.run(k, seq, f);
}

// Spaced k-mers with a given arch. `f` takes words or vectors.
template <Strand S, InputCheck C, Encoding E, Layout L, class Seq, class Masks, class F>
FISK_ALWAYS_INLINE void masks_with(Seq const& seq, Masks masks, F& f) {
    constexpr bool ck = C == InputCheck::kChecked;
    constexpr auto POLICY = CanonicalValidity::kBothStrands;
    auto one = detail::spaced_kmer_candidate_vector_callback(f);
    auto two = detail::spaced_kmer_fw_rc_candidate_vector_callback(f);
    if constexpr (std::is_same_v<Seq, std::string_view>) {
        DefaultWordEncoder<E, L> const w{};
        if constexpr (S == Strand::kForward && ck) for_each_spaced_kmer_ascii_checked_chunked_simd(seq, masks, w, one);
        else if constexpr (S == Strand::kForward) for_each_spaced_kmer_ascii_unchecked_chunked_simd(seq, masks, w, one);
        else if constexpr (S == Strand::kBoth && ck) for_each_spaced_kmer_fw_rc_ascii_checked_chunked_simd(seq, masks, w, two);
        else if constexpr (S == Strand::kBoth) for_each_spaced_kmer_fw_rc_ascii_unchecked_chunked_simd(seq, masks, w, two);
        else if constexpr (ck) for_each_spaced_kmer_canonical_ascii_checked_chunked_simd<POLICY>(seq, masks, w, one);
        else for_each_spaced_kmer_canonical_ascii_unchecked_chunked_simd(seq, masks, w, one);
    } else {
        if constexpr (S == Strand::kForward && ck) for_each_spaced_kmer_packed_checked_bytewise_simd(seq, masks, one);
        else if constexpr (S == Strand::kForward) for_each_spaced_kmer_packed_unchecked_bytewise_simd(seq, masks, one);
        else if constexpr (S == Strand::kBoth && ck) for_each_spaced_kmer_fw_rc_packed_checked_bytewise_simd(seq, masks, two);
        else if constexpr (S == Strand::kBoth) for_each_spaced_kmer_fw_rc_packed_unchecked_bytewise_simd(seq, masks, two);
        else if constexpr (ck) for_each_spaced_kmer_canonical_packed_checked_bytewise_simd<POLICY>(seq, masks, one);
        else for_each_spaced_kmer_canonical_packed_unchecked_bytewise_simd(seq, masks, one);
    }
}
