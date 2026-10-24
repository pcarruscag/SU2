#!/usr/bin/env python3
"""List the compiler warnings (e.g. -Wshadow-all) that are new after the renaming.

Warnings are compared per file and message, ignoring line numbers. Identifiers quoted in the messages
of the baseline are translated with the renames, so that renamed warnings are not reported as new.

Usage: diff_warnings.py BEFORE.json AFTER.json RENAMES.json [--checks REGEX]
"""

import argparse
import json
import os
import re
from collections import Counter, defaultdict

MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("before")
    parser.add_argument("after")
    parser.add_argument("renames")
    parser.add_argument("--checks", default=r"^clang-diagnostic-")
    args = parser.parse_args()

    with open(args.renames) as f:
        renames = json.load(f)["diagnostics"]
    new_names = defaultdict(set)
    for d in renames:
        m = MESSAGE.match(d["message"])
        new = next(
            (
                r[3]
                for r in d["replacements"]
                if r[0] == d["file"] and r[1] == d["offset"]
            ),
            None,
        )
        if m and new:
            new_names[m.group(2)].add(new)

    def translate(message):
        def sub(m):
            names = new_names.get(m.group(1), set())
            return f"'{next(iter(names))}'" if len(names) == 1 else m.group(0)

        return re.sub(r"'(\w+)'", sub, message)

    def load(path, rename):
        with open(path) as f:
            diags = [
                d
                for d in json.load(f)["diagnostics"]
                if re.search(args.checks, d["check"])
            ]
        keyed = defaultdict(list)
        for d in diags:
            message = translate(d["message"]) if rename else d["message"]
            keyed[(os.path.relpath(d["file"]), d["check"], message)].append(d["line"])
        return keyed

    before, after = load(args.before, True), load(args.after, False)
    added = 0
    for key, lines in sorted(after.items()):
        extra = len(lines) - len(before.get(key, []))
        if extra > 0:
            added += extra
            path, check, message = key
            print(
                f"{path}:{','.join(map(str, sorted(lines)))}: {message} [{check}] (+{extra})"
            )
    total = lambda k: sum(len(v) for v in k.values())
    print(f"\n{total(before)} warnings before, {total(after)} after, {added} new.")


if __name__ == "__main__":
    main()
