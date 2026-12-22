#!/usr/bin/env python3
"""Compare this checkout with another revision of Bitloom.

Both libraries are built with the benchmark of this checkout, and their
binaries take turns. Prints a Markdown report of the change in speed. With
more than one set of features, all binaries take turns, and a further report
compares each set with the first.
"""

import argparse
import csv
import math
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
WORK = BENCH / "target" / "compare"


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args], text=True).strip()


def build(bench, features, target):
    """The path of the benchmark binary."""
    command = ["cargo", "bench", "--locked", "--no-run", "--bench", "kmers",
               "--features", "" if features == "default" else features, "--message-format", "short"]
    env = os.environ | {"CARGO_TARGET_DIR": str(target)}
    log = subprocess.run(command, cwd=bench, env=env, check=True, text=True,
                         stderr=subprocess.PIPE).stderr
    # Cargo ends with "Executable benches/... (path)".
    return bench / log.rsplit("(", 1)[1].split(")")[0]


def run(binary, output):
    text = subprocess.check_output([binary, "--bench"], text=True)
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text)
    rows = csv.DictReader(text.splitlines())
    return {(r["workload"], int(r["k"]), r["operation"]): float(r["Mbase/s"]) for r in rows}


def report(title, laps, old, new, threshold):
    """Print how fast `new` is compared to `old` in each of the laps."""
    ratios = {case: [lap[new][case] / lap[old][case] for lap in laps] for case in laps[0][new]}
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
    shutil.copy(BENCH / "bench.rs", old / "tools" / "kmer-bench" / "bench.rs")

    sources = {"old": old / "tools" / "kmer-bench", "new": BENCH}
    cases = [(features, version) for features in args.features for version in sources]
    with ThreadPoolExecutor() as pool:
        builds = {(f, v): pool.submit(build, sources[v], f, WORK / f"{v}-{f}") for f, v in cases}
        binaries = {case: job.result() for case, job in builds.items()}
    laps = []
    for lap in range(args.laps):
        order = cases if lap % 2 == 0 else cases[::-1]
        saved = {(f, v): args.save and args.save / f / f"{v}-{lap}.csv" for f, v in order}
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
