#!/usr/bin/env python3
"""Propagate the renames into macro arguments that the compiler does not see (on the renamed tree).

The arguments of assert (NDEBUG), of the OpenMP pragma macros (stringified), etc. are not seen by
clang-tidy. For each file, the original -> current mapping of identifiers is taken from the tokens
outside such arguments (git HEAD, same line and token position); inside the arguments, each token
gets the current name of its original, if the file renames that original consistently, which also
undoes wrong renames (a name that is not renamed anywhere else in the file goes back to the original).

Usage: fix_macro_args.py [--apply]
"""

import argparse
import re
import subprocess
from collections import defaultdict

TOKEN = re.compile(rb"[A-Za-z_]\w*")
MACROS = re.compile(
    rb"\b(assert|SU2_OMP|SU2_OMP_PARALLEL_|SU2_OMP_PARALLEL_ON|SU2_OMP_FOR_|SU2_OMP_FOR_DYN|SU2_OMP_FOR_STAT|PRAGMIZE|"
    rb"SU2_DEVICE_REGION|SU2_ZONE_SCOPED_N)\s*\(|#\s*pragma\s+omp\b"
)


def regions(text):
    """(start, end) byte ranges of the arguments of the macros."""
    out = []
    for m in MACROS.finditer(text):
        if m.group(0).startswith(b"#"):
            end = text.find(b"\n", m.end())
            out.append((m.end(), end if end >= 0 else len(text)))
            continue
        depth, end = 1, m.end()
        while depth and end < len(text):
            depth += {ord("("): 1, ord(")"): -1}.get(text[end], 0)
            end += 1
        out.append((m.end(), end))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    files = subprocess.run(
        ["git", "diff", "--name-only", "HEAD", "--", "Common", "SU2_*", "UnitTests"],
        capture_output=True,
        text=True,
    ).stdout.split()
    total = 0
    for path in files:
        old = subprocess.run(
            ["git", "show", "HEAD:" + path], capture_output=True
        ).stdout
        with open(path, "rb") as f:
            new = f.read()
        if old.count(b"\n") != new.count(b"\n"):
            print(f"skipping {path}: line count changed")
            continue
        spans = regions(new)
        if not spans:
            continue
        # Pairs of (original, current) tokens, aligned by line.
        pairs = []
        offset = 0
        for a, b in zip(old.split(b"\n"), new.split(b"\n")):
            ta, tb = list(TOKEN.finditer(a)), list(TOKEN.finditer(b))
            if len(ta) == len(tb):
                pairs += [
                    (
                        x.group().decode(),
                        y.group().decode(),
                        offset + y.start(),
                        offset + y.end(),
                    )
                    for x, y in zip(ta, tb)
                ]
            offset += len(b) + 1

        def inside(pos):
            return any(s <= pos < e for s, e in spans)

        mapping = defaultdict(set)
        for o, c, s, _ in pairs:
            if not inside(s):
                mapping[o].add(c)
        edits = []
        for o, c, s, e in pairs:
            if not inside(s):
                continue
            targets = mapping.get(o)
            if targets and len(targets) == 1:
                target = next(iter(targets))
                if target != c:
                    edits.append((s, e, target))
            elif targets and c not in targets:
                print(
                    f"{path}: {o} is renamed inconsistently ({sorted(targets)}), left as {c}"
                )
        if edits:
            print(f"{path}: {len(edits)}")
            total += len(edits)
            for s, e, target in sorted(edits, reverse=True):
                new = new[:s] + target.encode() + new[e:]
            if args.apply:
                with open(path, "wb") as f:
                    f.write(new)
    print(
        f"{total} tokens in macro arguments"
        + (" changed." if args.apply else " to change.")
    )


if __name__ == "__main__":
    main()
