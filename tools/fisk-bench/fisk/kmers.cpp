// Contiguous k-mers. LAYOUT, TAG, SINK and INPUT come from the command line:
// one unit per combination, which bounds the memory of the compiler.
#include "common.hpp"
namespace {
constexpr auto E = Encoding::kACGT;
constexpr auto L = Layout::LAYOUT;
constexpr int S = SINK;
using K = Kmer<E, L>;

template <InputCheck C, class Seq>
void add(Cases& cases, std::string family, Seq const& seq, bool packed, std::size_t k) {
    constexpr bool ck = C == InputCheck::kChecked;
    auto label = [=](char const* strand, bool v) { return name(family, strand, packed, ck, v, S); };
    // Callbacks for one word, and for vectors with single words at the ends.
    auto one = [](auto& o) { return [&o](std::size_t, K a) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); }; };
    auto two = [](auto& o) { return [&o](std::size_t, K a, K b) FISK_ALWAYS_INLINE_LAMBDA { o.one(a.value); o.one(b.value); }; };
    auto ones = [one](auto& o) { return callback_overload{one(o),
        [&o](std::size_t, auto v, auto n) FISK_ALWAYS_INLINE_LAMBDA { lanes(o, v, n); }}; };
    auto twos = [two](auto& o) { return callback_overload{two(o),
        [&o](std::size_t, auto v, auto w, auto n) FISK_ALWAYS_INLINE_LAMBDA { lanes(o, v, n); lanes(o, w, n); }}; };
    // The automatic choice.
    cases.push_back({label("forward", false), "auto", [&seq, k, one] { Out<S> o; auto f = one(o); for_each_kmer<C, E, L>(seq, k, f); return o.done(); }});
    cases.push_back({label("both", false), "auto", [&seq, k, two] { Out<S> o; auto f = two(o); for_each_kmer_fw_rc<C, E, L>(seq, k, f); return o.done(); }});
    cases.push_back({label("canonical", false), "auto", [&seq, k, one] { Out<S> o; auto f = one(o); for_each_kmer_canonical<C, E, L>(seq, k, f); return o.done(); }});
    cases.push_back({label("forward", true), "auto", [&seq, k, ones] { Out<S> o; auto f = ones(o); for_each_kmer<C, E, L>(seq, k, f); return o.done(); }});
    cases.push_back({label("both", true), "auto", [&seq, k, twos] { Out<S> o; auto f = twos(o); for_each_kmer_fw_rc<C, E, L>(seq, k, f); return o.done(); }});
    cases.push_back({label("canonical", true), "auto", [&seq, k, ones] { Out<S> o; auto f = ones(o); for_each_kmer_canonical<C, E, L>(seq, k, f); return o.done(); }});
    // Other vectors, called directly.
    each_arch<KMERS>([&]<class Simd>(Arch<Simd> arch) {
        auto method = arch.name;
        cases.push_back({label("forward", false), method, [&seq, k, one] { Out<S> o; auto f = one(o); kmers_with<Simd, Strand::kForward, C, E, L>(seq, k, f); return o.done(); }});
        cases.push_back({label("both", false), method, [&seq, k, two] { Out<S> o; auto f = two(o); kmers_with<Simd, Strand::kBoth, C, E, L>(seq, k, f); return o.done(); }});
        cases.push_back({label("canonical", false), method, [&seq, k, one] { Out<S> o; auto f = one(o); kmers_with<Simd, Strand::kCanonical, C, E, L>(seq, k, f); return o.done(); }});
        cases.push_back({label("forward", true), method, [&seq, k, ones] { Out<S> o; auto f = ones(o); kmers_with<Simd, Strand::kForward, C, E, L>(seq, k, f); return o.done(); }});
        cases.push_back({label("both", true), method, [&seq, k, twos] { Out<S> o; auto f = twos(o); kmers_with<Simd, Strand::kBoth, C, E, L>(seq, k, f); return o.done(); }});
        cases.push_back({label("canonical", true), method, [&seq, k, ones] { Out<S> o; auto f = ones(o); kmers_with<Simd, Strand::kCanonical, C, E, L>(seq, k, f); return o.done(); }});
    });
    // The scalar loops, called directly.
    if constexpr (std::is_same_v<Seq, std::string_view>) {
        using W = DefaultWordEncoder<E, L>;
        cases.push_back({label("forward", false), "scalar", [&seq, k, one] { Out<S> o; auto f = one(o);
            if constexpr (ck) for_each_kmer_ascii_checked_chunked_scalar(seq, k, W{}, f);
            else for_each_kmer_ascii_unchecked_chunked_scalar(seq, k, W{}, f);
            return o.done(); }});
        cases.push_back({label("both", false), "scalar", [&seq, k, two] { Out<S> o; auto f = two(o);
            if constexpr (ck) for_each_kmer_fw_rc_ascii_checked_chunked_scalar(seq, k, W{}, f);
            else for_each_kmer_fw_rc_ascii_unchecked_chunked_scalar(seq, k, W{}, f);
            return o.done(); }});
        cases.push_back({label("canonical", false), "scalar", [&seq, k, one] { Out<S> o; auto f = one(o);
            if constexpr (ck) for_each_kmer_canonical_ascii_checked_chunked_scalar(seq, k, W{}, f);
            else for_each_kmer_canonical_ascii_unchecked_chunked_scalar(seq, k, W{}, f);
            return o.done(); }});
    } else {
        cases.push_back({label("forward", false), "scalar", [&seq, k, one] { Out<S> o; auto f = one(o);
            if constexpr (ck) for_each_kmer_packed_checked_bytewise_scalar(seq, k, f);
            else for_each_kmer_packed_unchecked_bytewise_scalar(seq, k, f);
            return o.done(); }});
        cases.push_back({label("both", false), "scalar", [&seq, k, two] { Out<S> o; auto f = two(o);
            if constexpr (ck) for_each_kmer_fw_rc_packed_checked_bytewise_scalar(seq, k, f);
            else for_each_kmer_fw_rc_packed_unchecked_bytewise_scalar(seq, k, f);
            return o.done(); }});
        cases.push_back({label("canonical", false), "scalar", [&seq, k, one] { Out<S> o; auto f = one(o);
            if constexpr (ck) for_each_kmer_canonical_packed_checked_bytewise_scalar(seq, k, f);
            else for_each_kmer_canonical_packed_unchecked_bytewise_scalar(seq, k, f);
            return o.done(); }});
    }
}

void all(Input const& in, Cases& cases) {
    static auto const seq = input<INPUT, E, L>(in);
    for (std::size_t k : {21, 31}) add<kCheck<INPUT>>(cases, "k" + std::to_string(k) + TAG, seq, INPUT >= 2, k);
}
Unit unit("kmers", all);
}
