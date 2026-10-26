#!/usr/bin/env python3
"""Find parameters/locals of a function that the renaming gave the same name (on the renamed tree).

Two declarations of a function with the same current name but different original names (git HEAD,
found by line and token position) are either a compile error (same scope) or, worse, silent shadowing
(nested scopes). With --apply, the declarations that were renamed are given a distinct name
(see distinct_name) and so are their references in the function.

Usage (from the venv with the clang==14 bindings):
  check_locals.py -p build_tidy [-j N] [--apply]
"""

import argparse
import json
import os
import re
import shlex
import subprocess
import sys
from collections import defaultdict
from multiprocessing import Pool

import clang.cindex as ci

sys.path.insert(0, os.path.dirname(__file__))
from fix_params import CLASSES, FUNCTIONS, LIBCLANG  # noqa: E402
from fix_shadowing import loc_of  # noqa: E402
from run_tidy import is_su2  # noqa: E402

K = ci.CursorKind
TOKEN = re.compile(rb"[A-Za-z_]\w*")


def parse(entry):
    args = shlex.split(entry["command"])[1:]
    clean, skip = [], False
    for a in args:
        if skip:
            skip = False
        elif a in ("-o", "-MQ", "-MF", "-MT"):
            skip = True
        elif (
            a not in ("-c", "-MD", "-MMD")
            and os.path.normpath(os.path.join(entry["directory"], a)) != entry["file"]
        ):
            clean.append(a)
    os.chdir(entry["directory"])
    tu = ci.Index.create().parse(entry["file"], args=clean)
    out = []  # (function key, end line, [(name, file, line, col)])

    def visit(cursor):
        for child in cursor.get_children():
            loc = loc_of(child)
            if loc is None or not is_su2(loc[0]):
                continue
            if child.kind in FUNCTIONS and child.is_definition():
                decls = {}
                for c in child.walk_preorder():
                    if c.kind in (K.PARM_DECL, K.VAR_DECL) and c.spelling and loc_of(c):
                        decls[loc_of(c)] = (
                            c.spelling,
                            loc_of(c)[0],
                            c.location.line,
                            c.location.column,
                        )
                key = (loc[0], child.extent.start.line)
                out.append((key, child.extent.end.line, list(decls.values())))
            if child.kind in CLASSES | {K.NAMESPACE, K.LINKAGE_SPEC}:
                visit(child)

    visit(tu.cursor)
    return out


def init_worker():
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)


def distinct_names(current, originals, taken):
    """New names for the original names that clash on current. The original equal to current (or
    else the one without a trailing underscore) keeps it; one that differs from it only in the case of
    the first letter gets a cap prefix (Area vs area -> capArea), the others a number (jVertex_ ->
    jVertex2)."""
    order = sorted(originals, key=lambda o: (o != current, o.endswith("_"), len(o), o))
    keep = order[0]
    names = {keep: current}
    n = 2
    for o in order[1:]:
        if o[:1].lower() + o[1:] == keep[:1].lower() + keep[1:] and o != keep:
            new = "cap" + current[0].upper() + current[1:]
        else:
            new = f"{current}{n}"
            n += 1
        while new in taken:
            new = f"{current}{n}"
            n += 1
        taken.add(new)
        names[o] = new
    return names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--apply", action="store_true")
    parser.add_argument(
        "--repair",
        action="append",
        default=[],
        help="Output of a previous run to redo.",
    )
    args = parser.parse_args()

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    seen, entries = set(), []
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
        if e["file"] not in seen:
            seen.add(e["file"])
            entries.append(e)

    functions, ends = {}, {}
    with Pool(args.j, initializer=init_worker) as pool:
        for i, out in enumerate(pool.imap_unordered(parse, entries, chunksize=2)):
            for key, end, decls in out:
                functions[key] = decls
                ends[key] = end
            print(f"\r[{i + 1}/{len(entries)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    cache = {}

    def lines_of(path):
        if path not in cache:
            old = subprocess.run(
                ["git", "show", "HEAD:" + os.path.relpath(path)], capture_output=True
            ).stdout
            with open(path, "rb") as f:
                cache[path] = (old.split(b"\n"), f.read().split(b"\n"))
        return cache[path]

    def original(path, line, col):
        old, new = lines_of(path)
        starts = [m.start() for m in TOKEN.finditer(new[line - 1])]
        if col - 1 not in starts:
            return None
        tokens = TOKEN.findall(old[line - 1])
        return (
            tokens[starts.index(col - 1)].decode()
            if len(tokens) == len(starts)
            else None
        )

    # Clash groups: (function key, current name) -> {original name: new name}.
    groups = {}
    for (fpath, fline), decls in sorted(functions.items()):
        by_name = defaultdict(set)
        for name, path, line, col in decls:
            orig = original(path, line, col)
            if orig:
                by_name[name].add(orig)
        for name, originals in by_name.items():
            if len(originals) < 2:
                continue
            print(f"{os.path.relpath(fpath)}:{fline}: {name} <- {sorted(originals)}")
            names = distinct_names(name, originals, {d[0] for d in decls})
            for orig, new in sorted(names.items()):
                if new != name:
                    print(f"    {orig} -> {new}")
            groups[((fpath, fline), name)] = names
    conflicts = len(groups)
    for log in args.repair:  # groups fixed by a previous run, to redo their references
        group = None
        for line in open(log):
            m = re.match(r"^(\S+):(\d+): (\w+) <- \[(.*)\]$", line)
            if m:
                key = ((os.path.abspath(m.group(1)), int(m.group(2))), m.group(3))
                originals = re.findall(r"'(\w+)'", m.group(4))
                group = groups.setdefault(key, {o: m.group(3) for o in originals})
                continue
            m = re.match(r"^\s+(\w+) -> (\w+)", line)
            if m and group is not None:
                group[m.group(1)] = m.group(2)

    # Within the function, every token spelled with a name of the group gets the name of its original.
    edits = 0
    changed = set()
    for ((fpath, fline), name), names in groups.items():
        if (fpath, fline) not in ends:
            print(f"function not found: {os.path.relpath(fpath)}:{fline}")
            continue
        old, new = lines_of(fpath)
        spellings = {name, *names.values()}
        for line in range(fline, ends[(fpath, fline)] + 1):
            ta, tb = list(TOKEN.finditer(old[line - 1])), list(
                TOKEN.finditer(new[line - 1])
            )
            if len(ta) != len(tb):
                continue
            text = new[line - 1]
            for a, b in reversed(list(zip(ta, tb))):
                current, orig = b.group().decode(), a.group().decode()
                target = names.get(orig)
                if current in spellings and target and target != current:
                    text = text[: b.start()] + target.encode() + text[b.end() :]
                    edits += 1
            if text != new[line - 1]:
                new[line - 1] = text
                changed.add(fpath)
    if args.apply:
        for path in changed:
            with open(path, "wb") as f:
                f.write(b"\n".join(lines_of(path)[1]))
    print(f"{edits} tokens" + (" changed." if args.apply else " to change."))
    print(f"{conflicts} clashes" + (" fixed." if args.apply else "."))


if __name__ == "__main__":
    main()
