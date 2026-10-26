#!/usr/bin/env python3
"""Rewrite the new names proposed by readability-identifier-naming to preserve acronyms.

clang-tidy capitalizes each word and lowercases the rest (CUpwAUSMPLUSUP2_Flow -> CUpwAusmplusuP2Flow).
Here the original word boundaries and capitalization are kept, only underscores are removed and the
first letter adjusted (CUpwAUSMPLUSUP2Flow). The style (CamelCase, camelBack, UPPER_CASE) is taken from
the name proposed by clang-tidy, and the result still satisfies the check.

Names listed in overrides.txt (next to this script, or the file given as third argument) take
precedence.

Usage: convert_names.py IN.json OUT [OVERRIDES]  (writes OUT.json and OUT.yaml)
"""

import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from run_tidy import write_fixes  # noqa: E402

MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")
STYLES = {
    "UPPER_CASE": re.compile(r"^[A-Z][A-Z0-9_]*$"),
    "CamelCase": re.compile(r"^[A-Z][a-zA-Z0-9]*$"),
    "camelBack": re.compile(r"^[a-z][a-zA-Z0-9]*$"),
}


def style_of(name):
    if STYLES["UPPER_CASE"].match(name) and (name.isupper() or len(name) == 1):
        return "UPPER_CASE"
    return "CamelCase" if name[0].isupper() else "camelBack"


def convert(old, style):
    segments = [s for s in old.split("_") if s]
    if style == "UPPER_CASE":
        words = []
        for s in segments:
            s = re.sub(r"(?<=[a-z])(?=[A-Z])|(?<=[0-9])(?=[A-Z][a-z])", "_", s)
            s = re.sub(r"(?<=[A-Z])(?=[A-Z][a-z])", "_", s)
            words.append(s.upper())
        return "_".join(words)
    if old.upper() == old:
        # All caps (ENUM_REGIME), the segments are words, not acronyms.
        segments = [s.capitalize() for s in segments]
    if style == "camelBack":
        # Lowercase the leading acronym (CFL_Local -> cflLocal, MGLevel -> mgLevel), or the first letter.
        first = segments[0]
        m = re.match(r"^[A-Z]+(?=[A-Z][a-z])", first)
        if first.isupper() and len(first) > 1:
            first = first.lower()
        elif m and len(m.group()) > 1:
            first = m.group().lower() + first[m.end() :]
        else:
            first = first[0].lower() + first[1:]
        return first + "".join(s[0].upper() + s[1:] for s in segments[1:])
    return "".join(s[0].upper() + s[1:] for s in segments)


def drop_invalid(diagnostics):
    """Drops replacements whose original text is not the old name (clang-tidy sometimes "renames" a
    template template parameter to the class it is instantiated with). Returns how many were dropped."""
    files = {}
    dropped = 0
    for d in diagnostics:
        m = MESSAGE.match(d["message"])
        old = m.group(2).encode() if m else None
        valid = []
        for r in d["replacements"]:
            if r[0] not in files:
                with open(r[0], "rb") as f:
                    files[r[0]] = f.read()
            original = files[r[0]][r[1] : r[1] + r[2]]
            if old is None or original == old:
                valid.append(r)
            else:
                dropped += 1
                print(
                    f"dropping {r[3]} at {r[0]}:{r[1]}, found '{original.decode()}'",
                    file=sys.stderr,
                )
        d["replacements"] = valid
    return dropped


def load_overrides(path):
    """Returns {old: [(path_regex, new)]} from the overrides file (accept lines are ignored here)."""
    overrides = {}
    with open(path) as f:
        for line in f:
            fields = line.split("#")[0].split()
            if len(fields) == 3 and fields[0] != "accept":
                overrides.setdefault(fields[0], []).append(
                    (re.compile(fields[2]), fields[1])
                )
    return overrides


def main():
    with open(sys.argv[1]) as f:
        data = json.load(f)
    overrides_file = os.path.join(os.path.dirname(__file__), "overrides.txt")
    overrides = load_overrides(sys.argv[3] if len(sys.argv) > 3 else overrides_file)
    changed = invalid = manual = 0
    for d in data["diagnostics"]:
        m = MESSAGE.match(d["message"])
        if not m or not d["replacements"]:
            continue
        old = m.group(2)
        manual_name = next(
            (new for regex, new in overrides.get(old, []) if regex.search(d["file"])),
            None,
        )
        if manual_name is not None:
            manual += 1
            keep = manual_name == old
            d["replacements"] = (
                []
                if keep
                else [[r[0], r[1], r[2], manual_name] for r in d["replacements"]]
            )
            continue
        proposed = {r[3] for r in d["replacements"]}
        if len(proposed) != 1:
            continue
        proposed = proposed.pop()
        style = style_of(proposed)
        new = convert(old, style)
        if not STYLES[style].match(new) or new == old:
            invalid += 1
            print(
                f"keeping clang-tidy name for {old}: {new} is not {style}",
                file=sys.stderr,
            )
            continue
        if new != proposed:
            changed += 1
            d["replacements"] = [[r[0], r[1], r[2], new] for r in d["replacements"]]
    drop_invalid(data["diagnostics"])
    with open(sys.argv[2] + ".json", "w") as f:
        json.dump(data, f, indent=0)
    write_fixes(data["diagnostics"], sys.argv[2] + ".yaml")
    print(
        f"{changed} names changed, {invalid} kept as proposed by clang-tidy, {manual} overridden.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
