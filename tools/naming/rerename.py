#!/usr/bin/env python3
"""Change the new name of an identifier on the renamed tree: tokens currently NEW whose original token
(git HEAD, same line and position) was OLD become BETTER. Relies on the renames replacing identifiers
one for one without changing lines.

Usage: rerename.py OLD NEW BETTER [--path REGEX] [--apply]
"""

import argparse
import re
import subprocess

TOKEN = re.compile(rb"[A-Za-z_]\w*")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("old")
    parser.add_argument("new")
    parser.add_argument("better")
    parser.add_argument("--path", default="")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    files = subprocess.run(
        ["git", "grep", "-lw", args.new, "--", "Common", "SU2_*", "UnitTests"],
        capture_output=True,
        text=True,
    ).stdout.split()
    total = 0
    for path in files:
        if not re.search(args.path, path):
            continue
        old_lines = subprocess.run(
            ["git", "show", "HEAD:" + path], capture_output=True
        ).stdout.split(b"\n")
        with open(path, "rb") as f:
            new_lines = f.read().split(b"\n")
        if len(old_lines) != len(new_lines):
            print(f"skipping {path}: line count changed")
            continue
        count = 0
        for i, (a, b) in enumerate(zip(old_lines, new_lines)):
            ta, tb = list(TOKEN.finditer(a)), list(TOKEN.finditer(b))
            if len(ta) != len(tb):
                continue
            for x, y in reversed(list(zip(ta, tb))):
                if y.group() == args.new.encode() and x.group() == args.old.encode():
                    b = b[: y.start()] + args.better.encode() + b[y.end() :]
                    count += 1
            new_lines[i] = b
        if count:
            print(f"{path}: {count}")
            total += count
            if args.apply:
                with open(path, "wb") as f:
                    f.write(b"\n".join(new_lines))
    print(f"{total} tokens" + (" changed." if args.apply else " (dry run)."))


if __name__ == "__main__":
    main()
