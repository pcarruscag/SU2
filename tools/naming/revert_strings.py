#!/usr/bin/env python3
"""Revert identifiers changed inside string and character literals (on the renamed tree).

Renaming must not change strings (option names, output, file names). clang-tidy does not touch them,
but token-based repair passes could. Lines are aligned with git HEAD (renames do not change lines),
and every token inside a literal that differs from the original is restored.

Usage: revert_strings.py [--apply]
"""

import argparse
import re
import subprocess

TOKEN = re.compile(rb"[A-Za-z_]\w*")
LITERAL = re.compile(rb'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'')
COMMENT = re.compile(rb"//.*$")


def literal_spans(line):
    """Byte spans of string/char literals on a line, ignoring // comments."""
    spans = []
    pos = 0
    while pos < len(line):
        m = LITERAL.search(line, pos)
        c = COMMENT.search(line, pos)
        if c and (not m or c.start() < m.start()):
            break
        if not m:
            break
        spans.append((m.start(), m.end()))
        pos = m.end()
    return spans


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
        ).stdout.split(b"\n")
        with open(path, "rb") as f:
            new = f.read().split(b"\n")
        if len(old) != len(new):
            print(f"skipping {path}: line count changed")
            continue
        changed = 0
        for i, (a, b) in enumerate(zip(old, new)):
            if a == b or b'"' not in b and b"'" not in b:
                continue
            ta, tb = list(TOKEN.finditer(a)), list(TOKEN.finditer(b))
            if len(ta) != len(tb):
                continue
            spans = literal_spans(b)
            text = b
            for x, y in reversed(list(zip(ta, tb))):
                if x.group() != y.group() and any(s <= y.start() < e for s, e in spans):
                    print(
                        f"{path}:{i + 1}: {y.group().decode()} -> {x.group().decode()}"
                    )
                    text = text[: y.start()] + x.group() + text[y.end() :]
                    changed += 1
            new[i] = text
        if changed:
            total += changed
            if args.apply:
                with open(path, "wb") as f:
                    f.write(b"\n".join(new))
    print(
        f"{total} tokens in literals" + (" restored." if args.apply else " to restore.")
    )


if __name__ == "__main__":
    main()
