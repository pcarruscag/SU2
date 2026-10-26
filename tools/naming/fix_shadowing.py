#!/usr/bin/env python3
"""Rename parameters and locals that shadow a renamed member (run after applying the renames).

A member renamed to the name of an existing parameter or local of a method (Coord -> coord in
SetCoord(..., su2double coord) { Coord(i, j) = coord; }) makes the local shadow the member, which
changes the meaning of the code, sometimes silently (Density = density -> density = density).
Such locals are renamed to valName (and their references in the function, and the \\param name in
the doc comment), the same convention as the val_ parameters that could not be stripped.

Only members whose name changed are considered, shadowing that existed before the renaming is kept.

Usage (from the venv with the clang==14 bindings):
  fix_shadowing.py -p build_tidy RENAMES.json [-j N] [--apply]
"""

import argparse
import json
import os
import re
import shlex
import sys
from collections import defaultdict
from multiprocessing import Pool

import clang.cindex as ci

sys.path.insert(0, os.path.dirname(__file__))
from fix_params import (
    CLASSES,
    FUNCTIONS,
    KEYWORDS,
    LIBCLANG,
    STD_NAMES,
    doc_comment,
)  # noqa: E402
from run_tidy import is_su2  # noqa: E402

MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")
K = ci.CursorKind
RENAMED_MEMBERS = set()  # (file, line, new name) of the renamed members


def loc_of(cursor):
    loc = cursor.location
    if loc.file is None:
        return None
    return (os.path.abspath(os.path.normpath(loc.file.name)), loc.offset)


def members(cls, cache):
    usr = cls.get_usr()
    if usr in cache:
        return cache[usr]
    cache[usr] = set()
    names = set()
    for child in cls.get_children():
        if child.kind == K.CXX_BASE_SPECIFIER:
            decl = child.type.get_declaration()
            if decl is None or decl.kind.is_invalid():
                decl = child.referenced
            if decl is not None and not decl.kind.is_invalid():
                tmpl = ci.conf.lib.clang_getSpecializedCursorTemplate(decl)
                names |= members(
                    tmpl if tmpl is not None and not tmpl.kind.is_invalid() else decl,
                    cache,
                )
        elif child.kind in (K.FIELD_DECL, K.VAR_DECL) and child.spelling:
            loc = child.location
            # Renames do not change line numbers, so (file, line, name) identifies a renamed member.
            if loc.file is not None:
                key = (
                    os.path.abspath(os.path.normpath(loc.file.name)),
                    loc.line,
                    child.spelling,
                )
                names.add((child.spelling, key in RENAMED_MEMBERS))
    cache[usr] = names
    return names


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
    cache, files = {}, {}
    found = []  # (decl loc, name, new name, [reference locs], doc comment range)

    def visit_function(fn):
        cls = fn.semantic_parent
        if cls is None or cls.kind not in CLASSES:
            return
        shadowed = {name for name, renamed in members(cls, cache) if renamed}
        if not shadowed:
            return
        decls = [
            c
            for c in fn.walk_preorder()
            if c.kind in (K.PARM_DECL, K.VAR_DECL) and c.spelling in shadowed
        ]
        if not decls:
            return
        used = {c.spelling for c in fn.walk_preorder() if c.spelling} | {
            n for n, _ in members(cls, cache)
        }
        comment = doc_comment(fn, files)
        for d in decls:
            dloc = loc_of(d)
            if not dloc or not is_su2(dloc[0]):
                continue
            new = "val" + d.spelling[0].upper() + d.spelling[1:]
            n = 2
            while new in used or new in KEYWORDS | STD_NAMES:
                new = f"val{d.spelling[0].upper()}{d.spelling[1:]}{n}"
                n += 1
            refs = [
                loc_of(c)
                for c in fn.walk_preorder()
                if c.kind == K.DECL_REF_EXPR
                and c.referenced is not None
                and loc_of(c.referenced) == dloc
            ]
            is_param = d.kind == K.PARM_DECL and d.semantic_parent == fn
            found.append(
                (
                    dloc,
                    d.spelling,
                    new,
                    [r for r in refs if r],
                    comment if is_param else None,
                )
            )

    def visit(cursor):
        for child in cursor.get_children():
            loc = loc_of(child)
            if loc is None or not is_su2(loc[0]):
                continue
            if child.kind in FUNCTIONS and child.is_definition():
                visit_function(child)
            if child.kind in CLASSES | {K.NAMESPACE, K.LINKAGE_SPEC}:
                visit(child)

    visit(tu.cursor)
    return found


def init_worker(renamed):
    global RENAMED_MEMBERS
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)
    RENAMED_MEMBERS = renamed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("renames")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    with open(args.renames) as f:
        diagnostics = json.load(f)["diagnostics"]
    renamed = set()
    for d in diagnostics:
        m = MESSAGE.match(d["message"])
        if (
            m
            and d["replacements"]
            and m.group(1)
            in (
                "member",
                "class member",
                "private member",
                "protected member",
                "public member",
            )
        ):
            if d["replacements"][0][3] != m.group(2):
                renamed.add((d["file"], d["line"], d["replacements"][0][3]))

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
    database = [e for e in database if re.search(args.regex, e["file"])]

    edits = {}  # (file, offset) -> (old, new)
    decls = {}
    with Pool(args.j, initializer=init_worker, initargs=(renamed,)) as pool:
        for i, found in enumerate(pool.imap_unordered(parse, database, chunksize=2)):
            for dloc, old, new, refs, comment in found:
                decls[dloc] = (old, new)
                for loc in [dloc] + refs:
                    edits[loc] = (old, new)
                if comment:
                    path, start, end = comment
                    with open(path, "rb") as f:
                        text = f.read()[start:end]
                    pattern = re.compile(
                        rb"(\\param(\[[a-z, ]*\])?\s+)"
                        + re.escape(old.encode())
                        + rb"\b"
                    )
                    for m in pattern.finditer(text):
                        edits[
                            (os.path.abspath(path), start + m.start() + len(m.group(1)))
                        ] = (old, new)
            print(f"\r[{i + 1}/{len(database)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    by_file = defaultdict(list)
    for (path, offset), (old, new) in edits.items():
        by_file[path].append((offset, old, new))
    applied = 0
    for path, items in sorted(by_file.items()):
        with open(path, "rb") as f:
            data = f.read()
        for offset, old, new in sorted(items, reverse=True):
            if data[offset : offset + len(old)] == old.encode():
                data = data[:offset] + new.encode() + data[offset + len(old) :]
                applied += 1
        if args.apply:
            with open(path, "wb") as f:
                f.write(data)
    for (path, offset), (old, new) in sorted(decls.items())[:40]:
        print(f"{os.path.relpath(path)}@{offset}: {old} -> {new}")
    print(
        f"{len(decls)} parameters/locals shadow a renamed member; {applied} edits"
        + (" applied." if args.apply else " (dry run).")
    )


if __name__ == "__main__":
    main()
