#!/usr/bin/env python3
"""Compare this checkout of Bitloom with FISK on identical inputs.

    python3 tools/fisk-bench/run.py --laps 5
    python3 tools/fisk-bench/run.py --cxx g++-14 clang++-18 --base main

Both sides are built for this CPU. The programs take turns, each on one
thread. A ratio is the time of FISK over that of Bitloom, so above 1 Bitloom
is faster. For every case FISK is represented by the fastest of its methods
and compilers. Exits with 1 if results disagree, never because of a speed.
"""
import argparse, collections, csv, itertools, math, os, platform, random, resource, shlex, shutil, statistics, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TARGET = os.path.join(HERE, "target")
FISK_URL = "https://github.com/lczech/fisk.git"
FISK_REV = "151f29b8700b2bec8cd892099f5d12f2575f2d84"

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--input", nargs="+", default=["uniform", "mixed"], choices=["uniform", "mixed"],
               help="ACGT only, or half in lowercase with one break in 128 bases")
p.add_argument("--group", nargs="+", default=["kmers", "one", "set", "other"], choices=["kmers", "one", "set", "other"])
p.add_argument("--filter", default="", help="only cases that contain this text. Like --group it saves compiling the others")
p.add_argument("--laps", type=int, default=3, help="launches of every program")
p.add_argument("--rounds", default="5", help="samples per launch")
p.add_argument("--sample", default="1000", help="shortest sample in microseconds")
p.add_argument("--cxx", nargs="+", default=["c++"], help="C++ compilers for FISK")
p.add_argument("--cpu", default="native", help="CPU to build for, on both sides")
p.add_argument("--cargo", default="cargo")
p.add_argument("--runtime-k", action="store_true", help="hide k from the compiler on the side of Bitloom")
p.add_argument("--base", help="also time this revision of Bitloom")
p.add_argument("--pin", help="run on this core (Linux)")
p.add_argument("--save", help="directory for the rates of every lap")
a = p.parse_args()
START = time.monotonic()


def run(*command, **kw):
    done = subprocess.run(command, capture_output=True, text=True, **kw)
    if done.returncode:
        sys.exit(f"{shlex.join(command)}\n{done.stdout}{done.stderr}")
    return done.stdout


def fetch():
    src = os.path.join(TARGET, "fisk")
    if not os.path.isdir(os.path.join(src, ".git")):
        run("git", "init", "-q", src)
        run("git", "-C", src, "fetch", "-q", "--depth", "1", FISK_URL, FISK_REV)
        run("git", "-C", src, "switch", "-q", "--detach", "FETCH_HEAD")
    if run("git", "-C", src, "rev-parse", "HEAD").strip() != FISK_REV or run("git", "-C", src, "status", "--porcelain", "include"):
        sys.exit(f"{src} is not an unmodified checkout of FISK {FISK_REV}")
    return src


def needed(group, tag, sink, form):
    """Whether any case of a unit is wanted, by the names that it gives them."""
    families = [f"k{k}{tag}" for k in (21, 31)] if group == "kmers" else [group + tag]
    parts = (families, ("forward", "both", "canonical"), [("ascii.checked", "ascii.trusted", "packed.checked", "packed.trusted")[form]],
             ("word", "block"), [("sum", "barrier", "write")[sink]])
    return group in a.group and any(a.filter in ".".join(case) for case in itertools.product(*parts))


def build_fisk(src, cxx, pool):
    """One unit per family, layout, sink and input, with the flags of FISK's own benchmarks. Only those with a wanted case."""
    out = os.path.join(TARGET, "".join(c if c.isalnum() else "-" for c in f"{cxx} {a.cpu}"))
    os.makedirs(out, exist_ok=True)
    arm = platform.machine() in ("arm64", "aarch64") and not a.cpu.startswith("x86")
    flags = ["-std=c++20", "-O3", "-DNDEBUG", f"-m{'cpu' if arm else 'arch'}={a.cpu}", "-falign-functions=64", "-falign-loops=64",
             "-isystem", os.path.join(src, "include")]
    if arm and platform.system() == "Linux":
        flags += ["-isystem", os.path.join(HERE, "fisk", "linux-arm64")]
    units = [("main", "main.cpp", [])] + [("other", "other.cpp", [])] * ("other" in a.group)
    for (layout, tag), sink, form in itertools.product((("kMSB", ""), ("kLSB", "-lsb")), range(3), range(4)):
        own = [f"-DLAYOUT={layout}", f'-DTAG="{tag}"', f"-DSINK={sink}", f"-DINPUT={form}"]
        if needed("kmers", tag, sink, form): units.append((f"kmers{tag}-{sink}{form}", "kmers.cpp", own))
        for family, masks in (("set", 9), ("one", 1)):
            if needed(family, tag, sink, form):
                units.append((f"{family}{tag}-{sink}{form}", "spaced.cpp", own + [f'-DFAMILY="{family}"', f"-DMASKS={masks}"]))
    if len(units) == 1: sys.exit(f"No case in {', '.join(a.group)} contains {a.filter!r}")
    objects = [os.path.join(out, name + ".o") for name, _, _ in units]
    jobs = [pool.submit(run, *shlex.split(cxx), *flags, *own, "-c", os.path.join(HERE, "fisk", file), "-o", o)
            for (_, file, own), o in zip(units, objects)]

    def link():
        for job in jobs:
            job.result()
        run(*shlex.split(cxx), *objects, "-o", os.path.join(out, "fisk-bench"))
        print(f"{cxx}: {len(units)} units, ready after {time.monotonic() - START:.0f} s", file=sys.stderr)
        return os.path.join(out, "fisk-bench")
    return link


def build_bitloom(root, name):
    """The program and, with AVX-512, a second one that reads blocks in halves."""
    whole = cargo_build(root, name, "simd")
    if "64 bytes" not in launch(whole, "info", make_input("uniform")): return [whole]
    return [whole, cargo_build(root, name + "-halves", "simd,halves")]


def cargo_build(root, name, features):
    locked = ["--locked"] if root == ROOT else []
    env = dict(os.environ, RUSTFLAGS=f"{os.environ.get('RUSTFLAGS', '')} -C target-cpu={a.cpu}".strip())
    target = os.path.join(TARGET, f"{name}-{a.cpu}" + ("-runtime-k" if a.runtime_k else ""))
    if a.runtime_k: features += ",runtime-k"
    run(*shlex.split(a.cargo), "build", "--release", *locked, "--features", features, "--target-dir", target,
        "--manifest-path", os.path.join(root, "tools", "fisk-bench", "Cargo.toml"), env=env)
    return os.path.join(target, "release", "bitloom-fisk-bench")


def base_checkout():
    """The library of another revision under the worker of this one."""
    rev = run("git", "-C", ROOT, "rev-parse", "--verify", a.base + "^{commit}").strip()
    root = os.path.join(TARGET, "base-" + rev[:12])
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    run("git", "-C", ROOT, "archive", "-o", os.path.join(root, "base.tar"), rev)
    run("tar", "-xf", os.path.join(root, "base.tar"), "-C", root)
    worker = os.path.join(root, "tools", "fisk-bench")
    shutil.rmtree(worker, ignore_errors=True)
    shutil.copytree(HERE, worker, ignore=shutil.ignore_patterns("target", "Cargo.lock"))
    return root, rev[:7]


def make_input(kind):
    rng = random.Random(20261221)
    text = rng.choices("ACGT", k=1 << 18)
    if kind == "mixed":
        for i in range(len(text)):
            if rng.random() < .5: text[i] = text[i].lower()
            if rng.random() < 1 / 128: text[i] = "N"
    masks = []  # Nine asymmetric masks of span 31 and weight 22, ends kept.
    while len(masks) < 9:
        inner = [1] * 20 + [0] * 9
        rng.shuffle(inner)
        masks.append("1" + "".join(map(str, inner)) + "1")
    return "\n".join(["".join(text)] + masks) + "\n"


def launch(exe, group, data):
    pin = ["taskset", "-c", a.pin] if a.pin else []
    return run(*pin, exe, group, a.filter, a.sample, a.rounds, input=data)


def category(case):
    f = case.split(".")
    if len(f) == 6:
        return f"k-mers, {f[4]}s, {f[5]}" if f[0].startswith("k") else {"one": "one mask", "set": "nine masks"}[f[0].split("-")[0]]
    if case.startswith("span"): return "one mask, by span"
    if case.startswith("len"): return "k-mers, by length, " + ("packed" if "packed" in f[0] else "ASCII")
    return "packing" + (", owned" if "owned" in case else "")


def mean(values):
    return math.exp(sum(map(math.log, values)) / len(values))


def compare(kind, programs):
    """The time of every case and program in every lap, and the cases with different results."""
    data = make_input(kind)
    times, sums = collections.defaultdict(list), collections.defaultdict(set)
    for group in a.group:
        for lap in range(a.laps):
            for name, exe in [(n, e) for n, exes in programs.items() for e in exes][::1 if lap % 2 == 0 else -1]:
                for case, method, _, mid, digest in csv.reader(launch(exe, group, data).splitlines()):
                    times[name, case, method].append(float(mid))
                    if case.endswith(".sum") or case.startswith("pack"): sums[case].add(digest)
    return len(data.split("\n")[0]), times, sorted(c for c, s in sums.items() if len(s) > 1)


def report(kind, times, wrong, ours):
    """Tables in Markdown. `ours` are the programs with Bitloom, first this checkout."""
    mids = {k: statistics.median(v) for k, v in times.items()}
    rivals, own = collections.defaultdict(dict), collections.defaultdict(dict)
    for (name, case, method), t in mids.items():
        if name in ours: own[name, case][method] = t
        else: rivals[case][f"{method}, {name}"] = t
    table, rows = collections.defaultdict(lambda: collections.defaultdict(list)), []
    if not own:
        print(f"\nNo case for {kind} input contains {a.filter!r}.")
        return rows
    for (name, case), methods in own.items():
        method = min(methods, key=methods.get)
        t = methods[method]
        found = rivals.get(case.replace("+owned", ""))
        if not found: sys.exit(f"FISK has no case {case}")
        best = min(found, key=found.get)
        ratio = found[best] / t
        table[category(case)][name].append(ratio)
        rows.append((name, case, t, found[best], best, ratio, method))
    shown = [n for n in ours if n != "copy"]
    print(f"\n### {'ACGT only' if kind == 'uniform' else 'Mixed case, one break in 128 bases'}\n")
    print("Cases won, geometric mean and lowest ratio.\n")
    print("| Category | " + " | ".join(shown) + " |\n|---|" + "---|" * len(shown))
    for key, by in table.items():
        print(f"| {key} | " + " | ".join(f"{sum(r > 1 for r in by[n])}/{len(by[n])}, {mean(by[n]):.2f}, {min(by[n]):.2f}" for n in shown) + " |")
    alike = sorted(mids["copy", c, m] / t for (n, c, m), t in mids.items() if n == ours[0])
    print(f"\nThe same binary against its copy: {alike[len(alike) // 50]:.2f} to {alike[-1 - len(alike) // 50]:.2f} in 96% of the cases, "
          f"{alike[0]:.2f} to {alike[-1]:.2f} in all.")
    groups = collections.defaultdict(list)
    for name, case, _, _, best, ratio, _ in rows:
        f = case.split(".")
        if name == ours[0]: groups[".".join([f[0], f[1], *f[4:]]) if len(f) == 6 else case].append((ratio, case, best))
    lost = sorted((min(v), k, sum(r < 1 for r, _, _ in v), len(v)) for k, v in groups.items() if min(v)[0] < 1)
    print(f"\n<details><summary>Groups in which FISK is faster ({len(lost)} of {len(groups)})</summary>\n")
    print("| Group | Lost | Lowest ratio | FISK's method there |\n|---|---|---|---|")
    for (ratio, _, best), key, n, of in lost:
        print(f"| {key} | {n}/{of} | {ratio:.2f} | {best} |")
    chosen = collections.Counter(row[4] for row in rows if row[0] == ours[0])
    print("\nFastest methods of FISK: " + "; ".join(f"{m} {n}" for m, n in chosen.most_common()) + ".\n</details>")
    reads = collections.Counter(row[6] for row in rows if row[0] == ours[0] and ".block." in row[1])
    if len(reads) > 1: print("\nFastest way to read the blocks of Bitloom: " + "; ".join(f"{m} {n}" for m, n in reads.most_common()) + ".")
    print(f"\nResults that differ: {', '.join(wrong) or 'none'}.")
    return rows


def main():
    os.makedirs(TARGET, exist_ok=True)
    src = fetch()
    programs, ours = {}, ["Bitloom", "copy"]
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        # One core compiles Bitloom while the others begin with FISK.
        own = {"Bitloom": pool.submit(build_bitloom, ROOT, "bitloom")}
        if a.base:
            root, rev = base_checkout()
            own[rev] = pool.submit(build_bitloom, root, "base-" + rev)
            ours.append(rev)
        links = {cxx: build_fisk(src, cxx, pool) for cxx in a.cxx}
        for cxx, link in links.items():
            programs["FISK " + os.path.basename(shlex.split(cxx)[0])] = [link()]
        programs |= {name: job.result() for name, job in own.items()}
    this = programs["Bitloom"]
    programs["copy"] = [shutil.copy2(exe, os.path.join(TARGET, f"copy{i}")) for i, exe in enumerate(this)]
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    print(f"Built in {time.monotonic() - START:.0f} s, largest process {peak / 1e9:.1f} GB", file=sys.stderr)
    print(f"## Bitloom {run('git', '-C', ROOT, 'rev-parse', '--short', 'HEAD').strip()} against FISK {FISK_REV[:7]}\n")
    print(f"A ratio above 1 means that Bitloom is faster. Built for `{a.cpu}`, {a.laps} laps, "
          f"k {'known at run time only' if a.runtime_k else 'constant on the side of Bitloom'}. Speeds of single cases move between runs.\n\n```")
    for name, exes in programs.items():
        if name != "copy": print(f"{name}: " + launch(exes[0], "info", make_input("uniform")).strip().replace("\n", "\n    "))
    print("```")
    failed, found = False, 0
    for kind in a.input:
        bases, times, wrong = compare(kind, programs)
        rows = report(kind, times, wrong, ours)
        failed |= bool(wrong)
        found += len(rows)
        sys.stdout.flush()
        if a.save:
            os.makedirs(a.save, exist_ok=True)
            with open(os.path.join(a.save, kind + ".csv"), "w", newline="") as f:
                csv.writer(f).writerows([("program", "case", "ns", "fisk_ns", "fisk_method", "ratio", "method"), *rows])
            with open(os.path.join(a.save, kind + "-laps.csv"), "w", newline="") as f:
                csv.writer(f).writerows([("program", "case", "method", "bases", "ns of every lap"),
                                         *((*k, bases, *v) for k, v in times.items())])
    sys.exit(failed or not found)


main()
