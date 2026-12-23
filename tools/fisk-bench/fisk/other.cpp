// Packing in every convention, record lengths and mask spans.
#include "common.hpp"
#include <algorithm>
namespace {
template <Encoding E, Layout L> void pack(std::string tag, std::string_view text, Cases& cases) {
    for (std::size_t n : {std::size_t{150}, std::size_t{4096}, text.size()}) {
        auto family = "pack" + std::to_string(n) + tag;
        cases.push_back({family + ".ascii.checked", "auto", [=] {
            static PackedSequenceWithValidity<E, L> out; u64 sum = 0;
            for (std::size_t i = 0; i + n <= text.size(); i += n) {
                pack_sequence(text.substr(i, n), out);
                asm volatile("" : : "r"(out.codes().data()), "r"(out.validity().data()) : "memory");
                // Digits of breaks are unspecified in both libraries.
                sum += out.validity()[0] + (out.validity()[0] == 255 ? out.codes()[0] : 0); }
            return sum; }});
        cases.push_back({family + ".ascii.trusted", "auto", [=] {
            static PackedSequence<E, L> out; u64 sum = 0;
            for (std::size_t i = 0; i + n <= text.size(); i += n) {
                pack_sequence(text.substr(i, n), out);
                asm volatile("" : : "r"(out.codes().data()) : "memory");
                sum += out.codes()[0]; }
            return sum; }});
    }
}
constexpr auto E = Encoding::kACGT; constexpr auto L = Layout::kMSB; constexpr auto C = InputCheck::kChecked;
constexpr auto POLICY = CanonicalValidity::kBothStrands;

template <class Seq> void lengths_of(Cases& cases, std::string tail, std::vector<Seq> const& reads) {
    constexpr bool ascii = std::is_same_v<Seq, std::string_view>;
    using W = DefaultWordEncoder<E, L>;
    auto const forward = "len" + tail + ".forward.write", canonical = "len" + tail + ".canonical.write";
    auto one = [](auto& o) { return [&o](std::size_t, KmerAcgtMsb a) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); }; };
    cases.push_back({forward, "auto", [&reads, one] { Out<WRITE> o; auto f = one(o); for (auto const& r : reads) for_each_kmer<C, E, L>(r, 31, f); return o.done(); }});
    cases.push_back({canonical, "auto", [&reads, one] { Out<WRITE> o; auto f = one(o); for (auto const& r : reads) for_each_kmer_canonical<C, E, L>(r, 31, f); return o.done(); }});
    each_arch<KMERS>([&]<class Simd>(Arch<Simd> arch) {
        cases.push_back({forward, arch.name, [&reads, one] { Out<WRITE> o; auto f = one(o); for (auto const& r : reads) kmers_with<Simd, Strand::kForward, C, E, L>(r, 31, f); return o.done(); }});
        cases.push_back({canonical, arch.name, [&reads, one] { Out<WRITE> o; auto f = one(o); for (auto const& r : reads) kmers_with<Simd, Strand::kCanonical, C, E, L>(r, 31, f); return o.done(); }});
    });
    cases.push_back({forward, "scalar", [&reads, one] {
        Out<WRITE> o; auto f = one(o);
        for (auto const& r : reads) {
            if constexpr (ascii) for_each_kmer_ascii_checked_chunked_scalar(r, 31, W{}, f);
            else for_each_kmer_packed_checked_bytewise_scalar(r, 31, f); }
        return o.done(); }});
    cases.push_back({canonical, "scalar", [&reads, one] {
        Out<WRITE> o; auto f = one(o);
        for (auto const& r : reads) {
            if constexpr (ascii) for_each_kmer_canonical_ascii_checked_chunked_scalar(r, 31, W{}, f);
            else for_each_kmer_canonical_packed_checked_bytewise_scalar(r, 31, f); }
        return o.done(); }});
}
void lengths(Input const& in, Cases& cases) {
    static std::vector<std::vector<std::string_view>> texts(5);
    static std::vector<std::vector<PackedSequenceWithValidity<E, L>>> dnas(5);
    std::size_t at = 0;
    for (std::size_t n : {33, 64, 150, 1000, 262144}) {
        for (std::size_t i = 0; i + n <= in.text.size(); i += n) {
            texts[at].push_back(std::string_view(in.text).substr(i, n));
            dnas[at].push_back(pack_sequence<C, E, L>(texts[at].back()));
        }
        lengths_of(cases, std::to_string(n) + "-ascii", texts[at]);
        lengths_of(cases, std::to_string(n) + "-packed", dnas[at]);
        ++at;
    }
}

// The masks of the span sweep in FISK's benchmarks/spaced_masks.hpp.
std::string sweep(std::size_t span) {
    std::size_t const w = std::min<std::size_t>(32, std::max<std::size_t>(std::min<std::size_t>(span, 2), (2 * span + 2) / 3));
    std::string m(span, '0'); m[0] = '1';
    for (std::size_t i = 0; w > 1 && i < w; ++i) m[(i * (span - 1) + (w - 1) / 2) / (w - 1)] = '1';
    m.back() = '1'; return m;
}
void spans(Input const& in, Cases& cases) {
    static std::string_view text; text = in.text;
    static auto const dna = pack_sequence<C, E, L>(text);
    auto one = [](auto& o) { return [&o](std::size_t, std::size_t, SpacedKmerAcgtMsb a) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); }; };
    for (std::size_t s : {8, 16, 24, 32, 33, 40, 57, 64, 96, 128}) {
        auto const plain = make_spaced_kmer_masks<L, 128>({sweep(s)});
        SpacedKmerMaskForms<L, 1, 128> const masks(plain);
        auto const forward = "span" + std::to_string(s) + ".forward.write", canonical = "span" + std::to_string(s) + ".canonical.write";
        cases.push_back({forward, "auto", [masks, one] { Out<WRITE> o; auto f = one(o); for_each_spaced_kmer<C, E, L>(dna, masks, f); return o.done(); }});
        cases.push_back({canonical, "auto", [masks, one] { Out<WRITE> o; auto f = one(o); for_each_spaced_kmer_canonical<POLICY, C, E, L>(dna, masks, f); return o.done(); }});
        each_arch<MASK>([&]<class Simd>(Arch<Simd> arch) {
            using Mask = SpacedKmerMask<L, BitExtractKernelButterfly<Simd>, 128>;
            auto const kernels = make_spaced_kmer_kernels<BitExtractKernelButterfly<Simd>>(plain);
            cases.push_back({forward, arch.name, [kernels, one] { Out<WRITE> o; auto f = one(o); masks_with<Strand::kForward, C, E, L>(dna, std::span<Mask const, 1>(kernels), f); return o.done(); }});
            cases.push_back({canonical, arch.name, [kernels, one] { Out<WRITE> o; auto f = one(o); masks_with<Strand::kCanonical, C, E, L>(dna, std::span<Mask const, 1>(kernels), f); return o.done(); }});
        });
        auto const scalar = make_spaced_kmer_butterfly_masks(plain);
        cases.push_back({forward, "scalar", [scalar, one] { Out<WRITE> o; auto f = one(o); for_each_spaced_kmer_packed_checked_bytewise_scalar(dna, scalar[0], bit_extract_butterfly, f); return o.done(); }});
        cases.push_back({canonical, "scalar", [scalar, one] { Out<WRITE> o; auto f = one(o); for_each_spaced_kmer_canonical_packed_checked_bytewise_scalar<POLICY>(dna, scalar[0], bit_extract_butterfly, f); return o.done(); }});
    }
}
void packing(Input const& in, Cases& cases) {
    static std::string_view text; text = in.text;
    pack<Encoding::kACGT, Layout::kMSB>("", text, cases);
    pack<Encoding::kACGT, Layout::kLSB>("-lsb", text, cases);
    pack<Encoding::kACTG, Layout::kMSB>("-actg", text, cases);
    pack<Encoding::kACTG, Layout::kLSB>("-actg-lsb", text, cases);
}
Unit units[] = {{"other", packing}, {"other", lengths}, {"other", spans}};
}
