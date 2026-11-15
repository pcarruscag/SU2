#!/usr/bin/env python3
"""Run regression cases with two SU2_CFD executables and check that the results are identical.

A pure renaming must not change any result: the history files (without time columns) and the screen
output (with timings masked) are compared exactly. Cases are taken from TestCases/parallel_regression.py and
hybrid_regression.py (SU2_CFD only, run on one process), with the iterations limited like the regression scripts do.

Usage: compare_cases.py OLD_SU2_CFD NEW_SU2_CFD WORK_DIR [--regex NAME_REGEX] [-j N] [--timeout S]
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

TESTCASES = os.path.join(os.path.dirname(__file__), "..", "..", "TestCases")
TIMING = re.compile(r"(time|sec|wall|elapsed|mpts)", re.I)


def load_cases():
    cases, seen = [], set()
    for suite in ("parallel_regression.py", "hybrid_regression.py"):
        src = open(os.path.join(TESTCASES, suite)).read()
        for var, name, body in re.findall(
            r"(\w+)\s*=\s*TestCase\('([^']+)'\)\s*\n((?:\s+\1\.\w+\s*=.*\n)+)", src
        ):
            d = {
                k: v.strip().strip("\"'")
                for k, v in re.findall(r"\.(\w+)\s*=\s*(.*)", body)
            }
            # Only the cases run by SU2_CFD itself, without options (the default command).
            command = re.findall(r"[\"']([^\"']*)[\"']", d.get("command", ""))
            if not d.get("test_iter", "").isdigit() or any(
                c and not c.startswith("mpirun") and c != "SU2_CFD" for c in command
            ):
                continue
            case = (
                re.sub(r"\W+", "_", name),
                d["cfg_dir"],
                d["cfg_file"],
                int(d["test_iter"]),
            )
            if case not in seen:
                seen.add(case)
                cases.append(case)
    return cases


def prepare(case, label, work):
    name, cfg_dir, cfg_file, test_iter = case
    dst = os.path.join(work, label, name)
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(os.path.join(TESTCASES, cfg_dir), dst, symlinks=True)
    path = os.path.join(dst, cfg_file)
    lines = open(path).read().split("\n")
    keys = {
        l.split("=")[0].strip()
        for l in lines
        if "=" in l and not l.lstrip().startswith("%")
    }
    key = (
        "TIME_ITER"
        if "TIME_ITER" in keys
        else "OUTER_ITER"
        if "OUTER_ITER" in keys
        else "ITER"
    )
    out = [
        l
        for l in lines
        if not (
            "=" in l
            and l.split("=")[0].strip() == key
            and not l.lstrip().startswith("%")
        )
    ]
    out.append(f"{key}= {test_iter + 1}")
    open(path, "w").write("\n".join(out) + "\n")
    return dst


def run(exe, case, label, work, timeout):
    dst = prepare(case, label, work)
    try:
        p = subprocess.run(
            [exe, case[2]],
            cwd=dst,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
        )
        code = p.returncode
        stdout = p.stdout
    except subprocess.TimeoutExpired:
        code, stdout = "timeout", ""
    open(os.path.join(dst, "stdout.txt"), "w").write(stdout)
    return dst, code, stdout


def histories(d):
    out = {}
    for f in sorted(os.listdir(d)):
        if f.startswith("history") and f.endswith((".csv", ".dat")):
            rows = list(csv.reader(open(os.path.join(d, f), errors="replace")))
            if not rows:
                continue
            keep = [i for i, h in enumerate(rows[0]) if not TIMING.search(h)]
            out[f] = [[r[i].strip() for i in keep if i < len(r)] for r in rows]
    return out


def screen(text):
    lines = []
    for l in text.split("\n"):
        if TIMING.search(l) or "Wall" in l:
            continue
        lines.append(re.sub(r"/\S+", "<path>", l))
    return lines


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("old")
    parser.add_argument("new")
    parser.add_argument("work")
    parser.add_argument("--regex", default="")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--timeout", type=int, default=900)
    args = parser.parse_args()

    cases = [c for c in load_cases() if re.search(args.regex, c[0])]
    cases = [c for c in cases if os.path.isfile(os.path.join(TESTCASES, c[1], c[2]))]

    def both(case):
        a = run(args.old, case, "old", args.work, args.timeout)
        b = run(args.new, case, "new", args.work, args.timeout)
        return case, a, b

    results = {"same": [], "different": [], "failed both": [], "failed one": []}
    with ThreadPoolExecutor(args.j) as pool:
        for case, (da, ca, sa), (db, cb, sb) in pool.map(both, cases):
            name = case[0]
            if ca != 0 and cb != 0:
                results["failed both"].append(name)
                continue
            if ca != cb:
                results["failed one"].append(f"{name} (old: {ca}, new: {cb})")
                continue
            ha, hb = histories(da), histories(db)
            if ha == hb and screen(sa) == screen(sb):
                results["same"].append(
                    f"{name} ({sum(len(v) for v in ha.values())} history rows)"
                )
            else:
                results["different"].append(name)
            print(
                f"{name}: {'same' if ha == hb and screen(sa) == screen(sb) else 'DIFFERENT'}",
                flush=True,
            )
    for k, v in results.items():
        print(f"\n== {k}: {len(v)}")
        for x in v:
            print("  " + x)


if __name__ == "__main__":
    main()
