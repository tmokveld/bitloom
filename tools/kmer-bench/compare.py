#!/usr/bin/env python3
"""Compare this checkout with another revision of Bitloom.

Both libraries are built with the benchmarks of this checkout, and their
binaries take turns. Prints a Markdown report of the change in speed. With
more than one set of features, all binaries take turns, and a further report
compares each set with the first.

A benchmark can use functions that the other revision does not have yet. Its
cases are then left out of the comparison with that one.
"""

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
WORK = BENCH / "target" / "compare"
BENCHES = "kmers", "seeds"


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args], text=True).strip()


def build(source, features, target):
    """The paths of the benchmark binaries by name, without those that do not build."""
    env = os.environ | {"CARGO_TARGET_DIR": str(target)}
    binaries = {}
    for bench in BENCHES:
        command = ["cargo", "bench", "--locked", "--no-run", "--bench", bench,
                   "--features", "" if features == "default" else features, "--message-format", "short"]
        cargo = subprocess.run(command, cwd=source, env=env, text=True, stderr=subprocess.PIPE)
        if cargo.returncode == 0:
            # Cargo ends with "Executable benches/... (path)".
            binaries[bench] = source / cargo.stderr.rsplit("(", 1)[1].split(")")[0]
        else:
            print(f"{bench} in {source}, {features} features:\n{cargo.stderr}", file=sys.stderr)
    return binaries


def run(binaries, output):
    """The rate of each case in all of the binaries."""
    rates = {}
    for bench, binary in binaries.items():
        text = subprocess.check_output([binary, "--bench"], text=True)
        if output:
            output.mkdir(parents=True, exist_ok=True)
            (output / f"{bench}.csv").write_text(text)
        for r in csv.DictReader(text.splitlines()):
            rates[r["workload"], int(r["k"]), r["operation"]] = float(r["Mbase/s"])
    return rates


def report(title, laps, old, new, threshold):
    """Print how fast `new` is compared to `old` in each of the laps."""
    cases = [case for case in laps[0][new] if case in laps[0][old]]
    ratios = {case: [lap[new][case] / lap[old][case] for lap in laps] for case in cases}
    middle = {case: median(r) for case, r in ratios.items()}
    limit = 1 + threshold / 100
    slower = [c for c, r in ratios.items() if middle[c] < 1 / limit and max(r) < 1]
    faster = [c for c, r in ratios.items() if middle[c] > limit and min(r) > 1]
    overall = math.exp(sum(map(math.log, middle.values())) / len(middle))

    print(f"### {title}\n")
    print(f"{overall:.2f} times the speed over {len(middle)} cases. "
          f"{len(slower)} slower and {len(faster)} faster by more than {threshold:g}% "
          f"and in each of {len(laps)} laps. If the code of an operation did not change, "
          f"its speed can still move with the address of its loop.\n")
    if missing := len(laps[0][new]) - len(cases):
        print(f"**{missing} cases were left out.** Their benchmark does not build with the old revision.\n")
    if slower or faster:
        print("| Workload | k | Operation | Old Mbase/s | New Mbase/s | Speed | Range |")
        print("|---|---|---|---|---|---|---|")
    for case in sorted(slower + faster, key=middle.get):
        speed = {v: median(lap[v][case] for lap in laps) for v in (old, new)}
        print(f"| {case[0]} | {case[1]} | {case[2]} | {speed[old]:,.0f} | {speed[new]:,.0f} "
              f"| {middle[case]:.2f} | {min(ratios[case]):.2f} to {max(ratios[case]):.2f} |")
    print()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", help="revision to compare with")
    parser.add_argument("--features", nargs="+", default=["default"],
                        help="one or more sets, such as: default simd")
    parser.add_argument("--laps", type=int, default=5)
    parser.add_argument("--threshold", type=float, default=10, help="percent worth reporting")
    parser.add_argument("--save", type=Path, help="directory for the raw results")
    args = parser.parse_args()

    base = git("rev-parse", "--verify", args.base + "^{commit}")
    old = WORK / "base"
    shutil.rmtree(old, ignore_errors=True)
    old.mkdir(parents=True)
    archive = subprocess.run(["git", "-C", ROOT, "archive", base], check=True, stdout=subprocess.PIPE)
    # With the current time instead of that of the commit. Cargo would take an
    # older base than the last one for unchanged, and not build it.
    subprocess.run(["tar", "-x", "-m", "-C", old], input=archive.stdout, check=True)
    sources = {"old": old / "tools" / "kmer-bench", "new": BENCH}
    # Not the lockfile, which has the version of the library.
    for file in [BENCH / "Cargo.toml", *BENCH.glob("*.rs")]:
        shutil.copy(file, sources["old"])
    # Keep both benchmarks comparable across the scanner API change. Only
    # adapt the calls in the copied harness, leaving the old library intact.
    if "Strand::Palindrome" in (old / "src/kmer.rs").read_text():
        kmers = sources["old"] / "bench.rs"
        kmers.write_text(kmers.read_text().replace("Strand::Tie", "Strand::Palindrome"))
        seeds = sources["old"] / "seeds.rs"
        seeds.write_text(seeds.read_text().replace("scanner.append_positions(record, out).unwrap()",
                                                   "scanner.positions(record, out)"))
    cases = [(features, version) for features in args.features for version in sources]
    with ThreadPoolExecutor() as pool:
        builds = {(f, v): pool.submit(build, sources[v], f, WORK / f"{v}-{f}") for f, v in cases}
        binaries = {case: job.result() for case, job in builds.items()}
    for (features, version), built in binaries.items():
        if not built or version == "new" and len(built) < len(BENCHES):
            sys.exit(f"The benchmarks do not build with the {version} revision, {features} features.")
    laps = []
    for lap in range(args.laps):
        order = cases if lap % 2 == 0 else cases[::-1]
        saved = {(f, v): args.save and args.save / f / f"{v}-{lap}" for f, v in order}
        laps.append({case: run(binaries[case], saved[case]) for case in order})

    head = git("rev-parse", "--short", "HEAD")
    for features in args.features:
        report(f"{head} against {base[:7]}, {features} features",
               laps, (features, "old"), (features, "new"), args.threshold)
    first = args.features[0]
    for features in args.features[1:]:
        report(f"{head}, {features} against {first} features",
               laps, (first, "new"), (features, "new"), args.threshold)


if __name__ == "__main__":
    main()
