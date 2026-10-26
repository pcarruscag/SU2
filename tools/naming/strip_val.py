#!/usr/bin/env python3
"""Strip the val prefix of parameters (valIPoint -> iPoint) on the renamed tree, where it is safe, and
make the \\param names of doc comments match the parameter names.

valX becomes x unless x is a name used in the function (declarations or references), a member of the
class or its bases, a keyword, or a common std name. The decision is taken per function parameter,
for all the declarations and definitions of the function.

Usage (from the venv with the clang==14 bindings):
  strip_val.py -p build_tidy [-j N] [--apply]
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
from convert_names import convert  # noqa: E402
from fix_params import (
    CLASSES,
    FUNCTIONS,
    KEYWORDS,
    LIBCLANG,
    STD_NAMES,
    doc_comment,
)  # noqa: E402
from fix_shadowing import loc_of  # noqa: E402
from run_tidy import is_su2  # noqa: E402

K = ci.CursorKind
VAL = re.compile(r"^val[A-Z]\w*$")
PARAM_DOC = re.compile(rb"(\\param(?:\[[a-z, ]*\])?\s+)(\w+)")


def class_members(cls, cache):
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
                names |= class_members(
                    tmpl if tmpl is not None and not tmpl.kind.is_invalid() else decl,
                    cache,
                )
        elif child.spelling:
            names.add(child.spelling)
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
    out = []  # (key, index, name, decl loc, [ref locs], blocked names, doc comment)

    def visit_function(fn):
        plist = [c for c in fn.get_children() if c.kind == K.PARM_DECL]
        if not plist:
            return
        key = fn.canonical.get_usr() or str(loc_of(fn))
        used = {c.spelling for c in fn.walk_preorder() if c.spelling}
        cls = fn.semantic_parent
        if cls is not None and cls.kind in CLASSES:
            used |= class_members(cls, cache)
        comment = doc_comment(fn, files)
        comment = comment if comment and is_su2(comment[0]) else None
        for i, p in enumerate(plist):
            ploc = loc_of(p)
            if not ploc or not is_su2(ploc[0]):
                continue
            refs = []
            if VAL.match(p.spelling):
                refs = [
                    loc_of(c)
                    for c in fn.walk_preorder()
                    if c.kind == K.DECL_REF_EXPR
                    and c.referenced is not None
                    and loc_of(c.referenced) == ploc
                ]
            out.append(
                (
                    key,
                    i,
                    p.spelling,
                    ploc,
                    [r for r in refs if r],
                    sorted(used),
                    comment,
                )
            )

    def visit(cursor):
        for child in cursor.get_children():
            loc = loc_of(child)
            if loc is None or not is_su2(loc[0]):
                continue
            if child.kind in FUNCTIONS:
                visit_function(child)
            if child.kind in CLASSES | {K.NAMESPACE, K.LINKAGE_SPEC}:
                visit(child)

    visit(tu.cursor)
    return out


def init_worker():
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    parser.add_argument("--apply", action="store_true")
    parser.add_argument(
        "--explain", action="store_true", help="Print why some names keep the prefix."
    )
    args = parser.parse_args()

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
    database = [e for e in database if re.search(args.regex, e["file"])]

    names = defaultdict(dict)  # (key, index) -> {decl loc: name}
    refs = defaultdict(set)  # decl loc -> ref locs
    blocked = defaultdict(set)  # key -> names
    comments = defaultdict(set)  # comment -> {(key, index, decl loc)}
    with Pool(args.j, initializer=init_worker) as pool:
        for i, out in enumerate(pool.imap_unordered(parse, database, chunksize=2)):
            for key, index, name, ploc, rlocs, used, comment in out:
                names[(key, index)][ploc] = name
                refs[ploc].update(rlocs)
                blocked[key].update(used)
                if comment:
                    comments[comment].add((key, index, ploc))
            print(f"\r[{i + 1}/{len(database)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    # Final name of each parameter (per function parameter, for all its declarations).
    final = {}
    stripped = kept = 0
    explained = []
    params_of = defaultdict(set)
    for (key, index), decls in names.items():
        params_of[key] |= set(decls.values())
    for (key, index), decls in names.items():
        current = set(decls.values())
        vals = [n for n in current if VAL.match(n)]
        if not vals:
            continue
        candidate = convert(vals[0][3:], "camelBack")
        others = params_of[key] - current - {candidate}
        ok = (
            all(n in (vals[0], candidate) for n in current)
            and re.match(r"^[a-z][a-zA-Z0-9]*$", candidate)
            and candidate not in KEYWORDS | STD_NAMES
            and candidate not in (blocked[key] - current)
            and candidate not in others
        )
        target = candidate if ok else vals[0]
        if not ok and args.explain and len(explained) < 40:
            why = (
                "member/used"
                if candidate in blocked[key] - current
                else "other param"
                if candidate in others
                else "mixed names"
                if not all(n in (vals[0], candidate) for n in current)
                else "keyword/std/invalid"
            )
            explained.append(f"{vals[0]} -> {candidate}: {why} ({key[-50:]})")
        stripped += ok
        kept += not ok
        for ploc, n in decls.items():
            if n != target:
                final[ploc] = (n, target)

    edits = {}  # (path, offset) -> (old, new)
    for ploc, (old, new) in final.items():
        edits[ploc] = (old, new)
        for r in refs[ploc]:
            edits[r] = (old, new)
    # Doc comments: \param names that are not the (final) name of a parameter of the function.
    stale = 0
    for (path, start, end), params in comments.items():
        with open(path, "rb") as f:
            text = f.read()[start:end]
        current = {}
        for key, index, ploc in params:
            name = names[(key, index)][ploc]
            current[name] = final.get(ploc, (name, name))[1]
        finals = set(current.values())
        for m in PARAM_DOC.finditer(text):
            doc = m.group(2).decode()
            if doc in finals:
                continue
            options = {current.get(doc)}
            options |= {
                convert(doc, "camelBack"),
                convert(doc[4:], "camelBack") if doc.startswith("val_") else None,
            }
            options |= {
                "val" + convert(doc[4:], "CamelCase")
                if doc.startswith("val_") and len(doc) > 4
                else None
            }
            match = [n for n in finals if n in options]
            if len(match) == 1:
                edits[(path, start + m.start(2))] = (doc, match[0])
                stale += 1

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
    print("\n".join(explained))
    print(
        f"val stripped for {stripped} function parameters, kept for {kept}; {stale} \\param names fixed; "
        f"{applied} edits" + (" applied." if args.apply else " (dry run).")
    )


if __name__ == "__main__":
    main()
