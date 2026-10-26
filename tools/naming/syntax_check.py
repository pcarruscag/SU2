#!/usr/bin/env python3
"""Compile every entry of the given meson build directories with -fsyntax-only, in parallel.

A quick check that all configurations still compile, without building dependencies or linking.

Usage: syntax_check.py BUILD_DIR [BUILD_DIR ...] [-j N] [--regex REGEX]
"""

import argparse
import json
import os
import re
import shlex
import subprocess
from concurrent.futures import ThreadPoolExecutor

SU2_DIRS = (
    "Common",
    "SU2_CFD",
    "SU2_DEF",
    "SU2_DOT",
    "SU2_GEO",
    "SU2_SOL",
    "UnitTests",
)


EXTRA_FLAGS = [
    "-fsyntax-only",
    "-fdiagnostics-color=never",
    "-fdiagnostics-column-unit=byte",
    "-fmax-errors=200",
]


def check(entry):
    args = shlex.split(entry["command"])
    out, skip = [], False
    for a in args:
        if skip:
            skip = False
        elif a in ("-o", "-MQ", "-MF", "-MT"):
            skip = True
        elif a not in ("-MD", "-MMD"):
            out.append(a)
    proc = subprocess.run(
        out + EXTRA_FLAGS, cwd=entry["directory"], capture_output=True, text=True
    )
    return entry, proc.returncode, proc.stderr


def load_entries(build_dirs, regex=""):
    entries = []
    for build_dir in build_dirs:
        with open(os.path.join(build_dir, "compile_commands.json")) as f:
            for e in json.load(f):
                path = os.path.normpath(os.path.join(e["directory"], e["file"]))
                if any(f"/{d}/" in path for d in SU2_DIRS) and re.search(regex, path):
                    entries.append(e)
    return entries


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("build_dirs", nargs="+")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    args = parser.parse_args()

    entries = []
    for build_dir in args.build_dirs:
        with open(os.path.join(build_dir, "compile_commands.json")) as f:
            for e in json.load(f):
                path = os.path.normpath(os.path.join(e["directory"], e["file"]))
                if any(f"/{d}/" in path for d in SU2_DIRS) and re.search(
                    args.regex, path
                ):
                    entries.append(e)

    failed = 0
    with ThreadPoolExecutor(args.j) as pool:
        for i, (entry, code, stderr) in enumerate(pool.map(check, entries)):
            if code != 0:
                failed += 1
                errors = [l for l in stderr.splitlines() if "error" in l]
                print(
                    f"FAILED {entry['output']}\n  " + "\n  ".join(errors[:10]),
                    flush=True,
                )
    print(f"{len(entries)} compile commands, {failed} failed.")


if __name__ == "__main__":
    main()
