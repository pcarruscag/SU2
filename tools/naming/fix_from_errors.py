#!/usr/bin/env python3
"""Fix the uses that clang-tidy did not rename, at the exact locations reported by the compiler.

Compiles (-fsyntax-only) the selected entries, and for errors like
  'X' was not declared in this scope; did you mean 'Y'?
  'X' is not a member of 'T'; did you mean 'Y'?
  'T' has no member named 'X'; did you mean 'Y'?
  'X' does not name a type; did you mean 'Y'?
  no declaration matches '... T::X(...)'
replaces X by its new name at the reported line and column, if the text there is X and the renames
map X to a unique new name (equal to Y, when the compiler suggests one). Repeats until no more fixes.

Usage: fix_from_errors.py RENAMES.json BUILD_DIR [BUILD_DIR ...] [--regex REGEX] [-j N]
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from syntax_check import check, load_entries  # noqa: E402

MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")
LOCATION = r"^(?P<file>[^:\s]+):(?P<line>\d+):(?P<col>\d+): error: "
ERRORS = [
    re.compile(
        LOCATION
        + r"‘(?P<old>\w+)’ was not declared in this scope(; did you mean ‘(?P<new>[\w:]+)’\?)?"
    ),
    re.compile(
        LOCATION
        + r"‘(?P<old>\w+)’ is not a member of ‘[^’]+’(; did you mean ‘(?P<new>[\w:]+)’\?)?"
    ),
    re.compile(
        LOCATION
        + r"‘[^’]+’ has no member named ‘(?P<old>\w+)’(; did you mean ‘(?P<new>[\w:]+)’\?)?"
    ),
    re.compile(
        LOCATION
        + r"‘(?P<old>\w+)’ does not name a type(; did you mean ‘(?P<new>[\w:]+)’\?)?"
    ),
    re.compile(LOCATION + r"‘(?P<old>\w+)’ has not been declared"),
    re.compile(
        LOCATION
        + r"‘(?P<old>\w+)’ is not a (class, namespace, or enumeration|template|class template)"
    ),
    re.compile(LOCATION + r"no declaration matches ‘.*?(?P<old>\w+)\("),
    re.compile(LOCATION + r"‘(?P<old>\w+)’ in ‘[^’]+’ does not name a type"),
    re.compile(
        LOCATION
        + r"there are no arguments to ‘(?P<old>\w+)’ that depend on a template parameter"
    ),
]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("renames")
    parser.add_argument("build_dirs", nargs="+")
    parser.add_argument("--regex", default="")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--max-rounds", type=int, default=20)
    args = parser.parse_args()

    with open(args.renames) as f:
        diagnostics = json.load(f)["diagnostics"]
    news = defaultdict(set)
    for d in diagnostics:
        m = MESSAGE.match(d["message"])
        if m and d["replacements"]:
            news[m.group(2)].add(d["replacements"][0][3])

    entries = load_entries(args.build_dirs, args.regex)
    for round_ in range(args.max_rounds):
        fixes = {}  # (path, line, col) -> (old, new)
        unresolved = defaultdict(int)
        with ThreadPoolExecutor(args.j) as pool:
            for entry, code, stderr in pool.map(check, entries):
                if code == 0:
                    continue
                for line in stderr.splitlines():
                    line = re.sub(r"^\s*", "", line)
                    for pattern in ERRORS:
                        m = pattern.match(line)
                        if not m:
                            continue
                        old, new = m.group("old"), m.groupdict().get("new")
                        candidates = news.get(old, set())
                        if new:
                            new = new.split("::")[-1]
                            candidates = candidates & {new}
                        if len(candidates) != 1:
                            unresolved[old] += 1
                            break
                        path = os.path.normpath(
                            os.path.join(entry["directory"], m.group("file"))
                        )
                        fixes[(path, int(m.group("line")), int(m.group("col")))] = (
                            old,
                            next(iter(candidates)),
                        )
                        break
        if not fixes:
            break
        applied = 0
        by_file = defaultdict(list)
        for (path, line, col), (old, new) in fixes.items():
            by_file[path].append((line, col, old, new))
        for path, items in by_file.items():
            with open(path, "rb") as f:
                lines = f.read().split(b"\n")
            # Right to left so that columns stay valid.
            for line, col, old, new in sorted(items, key=lambda x: (x[0], -x[1])):
                text = lines[line - 1]
                start = col - 1
                if text[start : start + len(old)] == old.encode():
                    lines[line - 1] = (
                        text[:start] + new.encode() + text[start + len(old) :]
                    )
                    applied += 1
                else:  # the location can be the start of a qualified name, or the call parenthesis
                    hits = [
                        m.start()
                        for m in re.finditer(rb"\b" + old.encode() + rb"\b", text)
                    ]
                    if hits:
                        s = min(hits, key=lambda h: abs(h - start))
                        lines[line - 1] = text[:s] + new.encode() + text[s + len(old) :]
                        applied += 1
            with open(path, "wb") as f:
                f.write(b"\n".join(lines))
        print(f"round {round_ + 1}: {applied} fixes applied", flush=True)
        if not applied:
            break
    if unresolved:
        print(
            "Errors without a unique fix:",
            ", ".join(f"{k} ({v})" for k, v in sorted(unresolved.items())),
        )


if __name__ == "__main__":
    main()
