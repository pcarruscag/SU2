#!/usr/bin/env python3
"""Restore member references that fix_shadowing.py renamed together with a shadowing local.

In the renamed (not compiling) tree, a reference to a member could resolve to a local that shadowed
it (Coord(i, j) = coord -> coord(i, j) = coord), and was renamed with the local. The renames replace
identifiers one for one and do not change lines, so each identifier can be traced to the original
source (git HEAD) by line and position. A reference to the local valX whose original spelling differs
from the original spelling of the declaration of the local referred to the member, and is renamed to
the member's name (x).

Usage (from the venv with the clang==14 bindings):
  fix_member_refs.py -p build_tidy RENAMES.json [-j N] [--apply]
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
VAL = re.compile(r"^val[A-Z]\w*$")
TOKEN = re.compile(rb"[A-Za-z_]\w*")
MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")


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
    out = (
        []
    )  # (file, name, decl line, decl col, function start line, function end line)

    def visit(cursor):
        for child in cursor.get_children():
            loc = loc_of(child)
            if loc is None or not is_su2(loc[0]):
                continue
            if child.kind in FUNCTIONS and child.is_definition():
                ext = child.extent
                for c in child.walk_preorder():
                    if c.kind in (K.PARM_DECL, K.VAR_DECL) and VAL.match(
                        c.spelling or ""
                    ):
                        out.append(
                            (
                                loc[0],
                                c.spelling,
                                c.location.line,
                                c.location.column,
                                ext.start.line,
                                ext.end.line,
                            )
                        )
            if child.kind in CLASSES | {K.NAMESPACE, K.LINKAGE_SPEC}:
                visit(child)

    visit(tu.cursor)
    return out


def init_worker():
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("renames")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    with open(args.renames) as f:
        news = defaultdict(set)
        for d in json.load(f)["diagnostics"]:
            m = MESSAGE.match(d["message"])
            if m and d["replacements"]:
                news[m.group(2)].add(d["replacements"][0][3])

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    seen, entries = set(), []
    for (
        e
    ) in database:  # one compile command per source is enough to find the declarations
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
        if e["file"] not in seen:
            seen.add(e["file"])
            entries.append(e)

    decls = set()
    with Pool(args.j, initializer=init_worker) as pool:
        for i, out in enumerate(pool.imap_unordered(parse, entries, chunksize=2)):
            decls.update(out)
            print(f"\r[{i + 1}/{len(entries)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    cache = {}

    def lines_of(path):
        if path not in cache:
            rel = os.path.relpath(path)
            old = subprocess.run(
                ["git", "show", "HEAD:" + rel], capture_output=True
            ).stdout.split(b"\n")
            with open(path, "rb") as f:
                new = f.read().split(b"\n")
            cache[path] = (old, new)
        return cache[path]

    def original_token(path, line, start):
        old, new = lines_of(path)
        idx = [m.start() for m in TOKEN.finditer(new[line - 1])].index(start)
        return TOKEN.findall(old[line - 1])[idx].decode()

    fixes = defaultdict(list)  # path -> (line, start, old, new)
    report = defaultdict(int)
    for path, name, dline, dcol, fstart, fend in sorted(decls):
        old, new = lines_of(path)
        decl_original = original_token(path, dline, dcol - 1)
        member = name[3].lower() + name[4:]
        for line in range(fstart, fend + 1):
            for m in re.finditer(rb"\b" + name.encode() + rb"\b", new[line - 1]):
                if (line, m.start()) == (dline, dcol - 1):
                    continue
                orig = original_token(path, line, m.start())
                if orig == decl_original:
                    continue  # the local
                if member in news.get(orig, ()) or orig == member:
                    fixes[path].append((line, m.start(), name, member))
                    report[(os.path.relpath(path), orig, name, member)] += 1

    applied = 0
    for path, items in fixes.items():
        old, new = lines_of(path)
        for line, start, name, member in sorted(set(items), reverse=True):
            text = new[line - 1]
            if text[start : start + len(name)] == name.encode():
                new[line - 1] = (
                    text[:start] + member.encode() + text[start + len(name) :]
                )
                applied += 1
        if args.apply:
            with open(path, "wb") as f:
                f.write(b"\n".join(new))
    for (path, orig, name, member), n in sorted(report.items())[:50]:
        print(f"{path}: {n}x {name} -> {member} (originally {orig})")
    print(
        f"{applied} references restored to the member"
        + (" (applied)." if args.apply else " (dry run).")
    )


if __name__ == "__main__":
    main()
