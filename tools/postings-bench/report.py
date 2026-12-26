#!/usr/bin/env python3
"""Medians over the laps of `postings-bench`, as Markdown: report.py RESULT.tsv ...

Files are called BUILD-SEEDS-LAP.tsv. The speed of a variant is given relative to the
same call of the library before the change.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

SETS = ("hits", "misses", "mixed")


def base(variant):
    """What a variant is compared with."""
    kind, _, call = variant.partition(" ")
    if kind in ("before", "after"):
        return "before " + call
    return "before lookup" if call in ("", "single") else "before all"


times = defaultdict(lambda: defaultdict(list))
notes = {}
for path in map(Path, sys.argv[1:]):
    build, seeds, _ = path.stem.rsplit("-", 2)
    with path.open() as file:
        for row in csv.reader(file, delimiter="\t"):
            if row[0] == "#":
                notes.setdefault((seeds, row[1].split(" ")[0] == "lists"), row[1])
            else:
                times[build, seeds][row[1], row[2]].append(float(row[3]))

for (build, seeds), cases in sorted(times.items()):
    middle = {case: median(laps) for case, laps in cases.items()}
    laps = max(map(len, cases.values()))
    print(f"### {seeds}, {build}, {laps} laps\n")
    if (seeds, True) in notes:
        print(notes[seeds, True] + "\n")
    print("| ns per key |" + "".join(f" {s} | |" for s in SETS))
    print("|---|" + "---|---|" * len(SETS))
    for variant in dict.fromkeys(variant for variant, _ in cases):
        cells = (f" {middle[variant, s]:.1f} | {middle[variant, s] / middle[base(variant), s]:.2f} |"
                 for s in SETS)
        print(f"| {variant} |" + "".join(cells))
    print()
