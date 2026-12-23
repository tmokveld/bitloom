// The pinned FISK includes this Apple header on every ARM64 system, to
// describe the CPU. Linux has none, so there the CPU stays unknown.
#pragma once
#include <cstddef>
inline int sysctlbyname(char const*, void*, std::size_t*, void*, std::size_t) { return -1; }
