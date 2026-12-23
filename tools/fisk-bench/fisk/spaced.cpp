// Spaced k-mers with one mask or a set. LAYOUT, TAG, SINK, INPUT, FAMILY and
// MASKS come from the command line: one unit per combination.
#include "common.hpp"
namespace {
constexpr auto E = Encoding::kACGT;
constexpr auto L = Layout::LAYOUT;
constexpr int S = SINK;
using K = SpacedKmer<E, L>;
constexpr auto POLICY = CanonicalValidity::kBothStrands;
using Forms = SpacedKmerMaskForms<L, MASKS, 32>;
template <class Form> using Set = std::vector<SpacedKmerMask<L, Form, 32>>;
template <class Form> auto fixed(Set<Form> const& masks) { return std::span<SpacedKmerMask<L, Form, 32> const, MASKS>(masks.data(), MASKS); }

template <InputCheck C, class Seq, class M, class F>
FISK_ALWAYS_INLINE void canonical(Seq const& seq, M const& masks, F&& f) {
    if constexpr (C == InputCheck::kChecked) for_each_spaced_kmer_canonical<POLICY, C, E, L>(seq, masks, f);
    else for_each_spaced_kmer_canonical<C, E, L>(seq, masks, f);
}

template <InputCheck C, class Seq>
void add(Cases& cases, Seq const& seq, bool packed, std::vector<std::string> const& chosen) {
    constexpr bool ck = C == InputCheck::kChecked;
    static auto const plain = make_spaced_kmer_masks<L, 32>(chosen);
    static auto const butterfly = make_spaced_kmer_butterfly_masks(plain);
    auto label = [=](char const* strand, bool v) { return name(std::string(FAMILY) + TAG, strand, packed, ck, v, S); };
    // Callbacks for one word, and for vectors with single words at the ends.
    auto one = [](auto& o) { return [&o](std::size_t, std::size_t, K a) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); }; };
    auto two = [](auto& o) {
        if constexpr (ck) return [&o](std::size_t, std::size_t, K a, K b, StrandValidity v) FISK_ALWAYS_INLINE_LAMBDA {
            if (v.fw_strand_valid()) o.one(a.value);
            if (v.rc_strand_valid()) o.one(b.value);
        };
        else return [&o](std::size_t, std::size_t, K a, K b) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); o.one(b.value); };
    };
    auto ones = [one](auto& o) { return callback_overload{one(o),
        [&o](std::size_t, std::size_t, auto v, auto n) FISK_ALWAYS_INLINE_LAMBDA { lanes(o, v, n); }}; };
    auto twos = [two](auto& o) {
        if constexpr (ck) return callback_overload{two(o),
            [&o](std::size_t, std::size_t, auto v, auto w, auto n, auto m) FISK_ALWAYS_INLINE_LAMBDA { lanes(o, v, n); lanes(o, w, m); }};
        else return callback_overload{two(o),
            [&o](std::size_t, std::size_t, auto v, auto w, std::size_t n) FISK_ALWAYS_INLINE_LAMBDA { lanes(o, v, n); lanes(o, w, n); }};
    };
    // The automatic choice. For a set it compiles loops for every number of
    // masks, which takes gigabytes. There the methods that it chooses from are
    // called directly, with the number of masks.
    if constexpr (MASKS == 1) {
        static Forms const masks(chosen);
        cases.push_back({label("forward", false), "auto", [&seq, one] { Out<S> o; auto f = one(o); for_each_spaced_kmer<C, E, L>(seq, masks, f); return o.done(); }});
        cases.push_back({label("both", false), "auto", [&seq, two] { Out<S> o; auto f = two(o); for_each_spaced_kmer_fw_rc<C, E, L>(seq, masks, f); return o.done(); }});
        cases.push_back({label("canonical", false), "auto", [&seq, one] { Out<S> o; auto f = one(o); canonical<C>(seq, masks, f); return o.done(); }});
        cases.push_back({label("forward", true), "auto", [&seq, ones] { Out<S> o; auto f = ones(o); for_each_spaced_kmer<C, E, L>(seq, masks, f); return o.done(); }});
        cases.push_back({label("both", true), "auto", [&seq, twos] { Out<S> o; auto f = twos(o); for_each_spaced_kmer_fw_rc<C, E, L>(seq, masks, f); return o.done(); }});
        cases.push_back({label("canonical", true), "auto", [&seq, ones] { Out<S> o; auto f = ones(o); canonical<C>(seq, masks, f); return o.done(); }});
    }
    // Other vectors, called directly with a span of static size.
    each_arch<(MASKS == 1 ? MASK : ALL)>([&]<class Simd>(Arch<Simd> arch) {
        using Kernel = BitExtractKernelButterfly<Simd>;
        static auto const kernels = make_spaced_kmer_kernels<Kernel>(plain);
        auto method = arch.name;
        cases.push_back({label("forward", false), method, [&seq, one] { Out<S> o; auto f = one(o); masks_with<Strand::kForward, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
        cases.push_back({label("both", false), method, [&seq, two] { Out<S> o; auto f = two(o); masks_with<Strand::kBoth, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
        cases.push_back({label("canonical", false), method, [&seq, one] { Out<S> o; auto f = one(o); masks_with<Strand::kCanonical, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
        cases.push_back({label("forward", true), method, [&seq, ones] { Out<S> o; auto f = ones(o); masks_with<Strand::kForward, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
        cases.push_back({label("both", true), method, [&seq, twos] { Out<S> o; auto f = twos(o); masks_with<Strand::kBoth, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
        cases.push_back({label("canonical", true), method, [&seq, ones] { Out<S> o; auto f = ones(o); masks_with<Strand::kCanonical, C, E, L>(seq, fixed<Kernel>(kernels), f); return o.done(); }});
    });
    // The scalar loops, called directly with a span of static size.
    auto scalar = [&](char const* method, auto masks, auto extract, bool blocks) {
        auto push = [&](char const* strand, std::function<u64()> run) {
            cases.push_back({label(strand, false), method, run});
            if (blocks) cases.push_back({label(strand, true), method, run});
        };
        if constexpr (std::is_same_v<Seq, std::string_view>) {
            using W = DefaultWordEncoder<E, L>;
            push("forward", [&seq, masks, extract, one] { Out<S> o; auto f = one(o);
                if constexpr (ck) for_each_spaced_kmer_ascii_checked_chunked_scalar(seq, masks, W{}, extract, f);
                else for_each_spaced_kmer_ascii_unchecked_chunked_scalar(seq, masks, W{}, extract, f);
                return o.done(); });
            push("both", [&seq, masks, extract, two] { Out<S> o; auto f = two(o);
                if constexpr (ck) for_each_spaced_kmer_fw_rc_ascii_checked_chunked_scalar(seq, masks, W{}, extract, f);
                else for_each_spaced_kmer_fw_rc_ascii_unchecked_chunked_scalar(seq, masks, W{}, extract, f);
                return o.done(); });
            push("canonical", [&seq, masks, extract, one] { Out<S> o; auto f = one(o);
                if constexpr (ck) for_each_spaced_kmer_canonical_ascii_checked_chunked_scalar<POLICY>(seq, masks, W{}, extract, f);
                else for_each_spaced_kmer_canonical_ascii_unchecked_chunked_scalar(seq, masks, W{}, extract, f);
                return o.done(); });
        } else {
            push("forward", [&seq, masks, extract, one] { Out<S> o; auto f = one(o);
                if constexpr (ck) for_each_spaced_kmer_packed_checked_bytewise_scalar(seq, masks, extract, f);
                else for_each_spaced_kmer_packed_unchecked_bytewise_scalar(seq, masks, extract, f);
                return o.done(); });
            push("both", [&seq, masks, extract, two] { Out<S> o; auto f = two(o);
                if constexpr (ck) for_each_spaced_kmer_fw_rc_packed_checked_bytewise_scalar(seq, masks, extract, f);
                else for_each_spaced_kmer_fw_rc_packed_unchecked_bytewise_scalar(seq, masks, extract, f);
                return o.done(); });
            push("canonical", [&seq, masks, extract, one] { Out<S> o; auto f = one(o);
                if constexpr (ck) for_each_spaced_kmer_canonical_packed_checked_bytewise_scalar<POLICY>(seq, masks, extract, f);
                else for_each_spaced_kmer_canonical_packed_unchecked_bytewise_scalar(seq, masks, extract, f);
                return o.done(); });
        }
    };
    scalar("scalar", fixed<BitExtractButterflyMask>(butterfly), bit_extract_butterfly, false);
#if defined(FISK_HAS_BMI2)
    // It has no vectors, and serves callbacks that take them as well.
    if constexpr (MASKS > 1) scalar("pext", fixed<BitExtractMask>(plain), bit_extract_pext, true);
#endif
}

void all(Input const& in, Cases& cases) {
    static auto const seq = input<INPUT, E, L>(in);
    add<kCheck<INPUT>>(cases, seq, INPUT >= 2, {in.masks.begin(), in.masks.begin() + MASKS});
}
Unit unit(FAMILY, all);
}
