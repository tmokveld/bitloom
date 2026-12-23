# Bitloom against FISK

Times Bitloom and [FISK](https://github.com/lczech/fisk), a header-only C++20 library for the same tasks, on identical inputs and with identical sinks. Needs Rust, Python and a C++20 compiler. The first run fetches FISK at the revision pinned in `run.py`.

```sh
python3 tools/fisk-bench/run.py
python3 tools/fisk-bench/run.py --cxx g++-14 clang++-18 --base main --laps 7
python3 tools/fisk-bench/run.py --group one set --filter packed.checked
```

`--group` and `--filter` choose cases by [name](#cases). Only the parts of FISK that have a chosen case are compiled, which is most of the time of a full run.

The [workflow](../../.github/workflows/fisk.yml) runs it on shared runners. Start it by hand, for any branch, and read the report in the job summary.

## How it is measured

- Both sides are built on the machine that runs them, for its own CPU, with `simd` for Bitloom and the flags of FISK's own benchmarks. `--cpu` picks another target for both.
- For each case FISK is represented by the fastest of its methods and compilers. A ratio above 1 means that Bitloom is faster.
- With AVX-512, blocks of Bitloom are read 64 and 32 bytes at a time, and the faster way counts for each case. A read of 64 bytes stalls if the compiler wrote the block in halves.
- All programs take turns, one launch at a time. The report uses the median over the launches.
- A copy of the Bitloom binary runs as well. Its ratios to the original show how much single cases move without a reason.
- The sums of all methods must agree. If they do not, the run fails.

## Cases

The names read `family.strand.input.check.callback.sink`.

| Part | Values |
|---|---|
| family | `k21`, `k31`, `one` (a mask of weight 22 and span 31) and `set` (nine such masks), each also with `-lsb` |
| strand | `forward`, `both`, `canonical` |
| input | `ascii`, `packed` |
| check | `checked`, or `trusted` for input without breaks |
| callback | `word` for one code per call, `block` for vectors of FISK and blocks of eight for Bitloom |
| sink | `sum`, `barrier` (each result reaches a register) and `write` (into a buffer that stays in cache) |

Besides these, `pack*` packs reads of three lengths in four formats, `len*` scans reads of 33 to 262,144 bases and `span*` scans one mask of 8 to 128 bases.

## Methods of FISK

- `auto` is its own choice: AVX2, SSE2 or Neon for contiguous k-mers, and PEXT for one mask where that is fast.
- `scalar` are its scalar loops, with the butterfly for masks.
- `avx512` calls the AVX-512 loops, which its own choice leaves out. `avx2` does the same for masks.
- Nine masks have no `auto`, because it compiles loops for every number of masks and then needs more memory than a runner has. `pext`, `avx2`, `sse2`, `neon` and `scalar`, the methods that it chooses from, are called directly for nine masks.

Left out are its rolling loops, its other ways to extract bits (block shift, byte lookup) and its other packers.

## Limits

- k is a constant on the side of Bitloom. FISK takes it at run time and selects one of 32 loops, so its speed is the same either way. `--runtime-k` hides k from the compiler for Bitloom too.
- The sinks and the masks of the span sweep follow the benchmarks of FISK (MIT License, Copyright (c) 2025-2026 Lucas Czech).
- The timed program of Bitloom uses `unsafe` in its sinks. The library does not.
