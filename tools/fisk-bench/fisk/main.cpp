// Times the registered cases. usage: fisk-bench GROUP FILTER SAMPLE_US ROUNDS
// The text is the first line on stdin, the masks follow, one per line.
#include "common.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
alignas(64) u64 ring[kRing + 8];

namespace {
struct Entry { std::string group; void (*add)(Input const&, Cases&); };
std::vector<Entry>& units() { static std::vector<Entry> all; return all; }
}
Unit::Unit(char const* group, void (*add)(Input const&, Cases&)) { units().push_back({group, add}); }

std::string name(std::string family, char const* strand, bool packed, bool checked, bool vectors, int sink) {
    constexpr char const* sinks[] = {"sum", "barrier", "write"};
    return family + "." + strand + "." + (packed ? "packed" : "ascii") + "." + (checked ? "checked" : "trusted")
        + "." + (vectors ? "block" : "word") + "." + sinks[sink];
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    Input in; std::getline(std::cin, in.text);
    for (std::string m; std::getline(std::cin, m);) in.masks.push_back(m);
    std::string const group = argv[1], filter = argv[2];
    if (group == "info") {
        // What the automatic choice runs in this build on this machine.
        constexpr auto C = InputCheck::kChecked; constexpr auto E = Encoding::kACGT; constexpr auto L = Layout::kMSB;
        std::string_view const text = in.text;
        SpacedKmerMaskForms<L, 1, 32> const mask(std::vector<std::string>{in.masks.at(0)});
        std::cout << for_each_kmer_algorithm_name<C, E, L>(text, 31) << "\n"
                  << for_each_spaced_kmer_algorithm_name<C, E, L>(text, mask) << "\n";
        info_print_intrinsics(std::cout);
        return 0;
    }
    double const sample = std::atof(argv[3]) * 1e3; int const rounds = std::atoi(argv[4]);
    Cases cases;
    for (auto& unit : units()) if (unit.group == group) unit.add(in, cases);
    // Unchecked paths promise nothing for input with breaks.
    bool const broken = in.text.find_first_not_of("ACGTacgt") != std::string::npos;
    std::erase_if(cases, [&](auto& c) {
        return c.name.find(filter) == std::string::npos || (broken && c.name.find("trusted") != std::string::npos); });
    using clock = std::chrono::steady_clock;
    std::vector<std::vector<double>> ns(cases.size());
    std::vector<u64> sums(cases.size()), passes(cases.size(), 1);
    for (int r = 0; r < rounds; ++r) for (std::size_t i = 0; i < cases.size(); ++i) {
        for (;;) {
            auto const start = clock::now();
            for (u64 p = 0; p < passes[i]; ++p) sums[i] = cases[i].run();
            double const d = std::chrono::duration<double, std::nano>(clock::now() - start).count();
            if (r == 0 && d < sample) {
                passes[i] = std::max(passes[i] + 1, static_cast<u64>(static_cast<double>(passes[i]) * std::min(16.0, 1.2 * sample / d)));
                continue;
            }
            ns[i].push_back(d / static_cast<double>(passes[i])); break;
        }
    }
    for (std::size_t i = 0; i < cases.size(); ++i) {
        std::sort(ns[i].begin(), ns[i].end());
        std::printf("%s,%s,%.1f,%.1f,%llu\n", cases[i].name.c_str(), cases[i].method.c_str(), ns[i][0], ns[i][ns[i].size() / 2],
            static_cast<unsigned long long>(sums[i]));
    }
}
