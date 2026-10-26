#!/usr/bin/env python3
"""Fix parameters/locals that the renaming made clash with a member (on the renamed tree).

In a method, a parameter or local whose current name is the name of a member of the class (or of a
base), but whose original name (git HEAD, by line and token position) differs from the original name
of that member, shadows the member only because of the renaming. The local is renamed to valName, and
within the function only the tokens whose original spelling was the local's are changed (references
to the member keep the member's name). Shadowing that existed before the renaming is kept.

Usage (from the venv with the clang==14 bindings):
  fix_member_clash.py -p build_tidy [-j N] [--apply]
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
from fix_params import CLASSES, FUNCTIONS, KEYWORDS, LIBCLANG, STD_NAMES  # noqa: E402
from fix_shadowing import loc_of  # noqa: E402
from run_tidy import is_su2  # noqa: E402

K = ci.CursorKind
TOKEN = re.compile(rb"[A-Za-z_]\w*")


def members(cls, cache):
    """{name: {(file, line, col)}} of the data members of the class and its bases."""
    usr = cls.get_usr()
    if usr in cache:
        return cache[usr]
    cache[usr] = {}
    out = defaultdict(set)
    for child in cls.get_children():
        if child.kind == K.CXX_BASE_SPECIFIER:
            decl = child.type.get_declaration()
            if decl is None or decl.kind.is_invalid():
                decl = child.referenced
            if decl is not None and not decl.kind.is_invalid():
                tmpl = ci.conf.lib.clang_getSpecializedCursorTemplate(decl)
                base = tmpl if tmpl is not None and not tmpl.kind.is_invalid() else decl
                for name, locs in members(base, cache).items():
                    out[name] |= locs
        elif (
            child.kind in (K.FIELD_DECL, K.VAR_DECL)
            and child.spelling
            and loc_of(child)
        ):
            out[child.spelling].add(
                (loc_of(child)[0], child.location.line, child.location.column)
            )
    cache[usr] = dict(out)
    return cache[usr]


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
    cache = {}
    out = (
        []
    )  # (file, start, end, [(name, line, col)], {member name: member locs}, used names)

    def visit(cursor):
        for child in cursor.get_children():
            loc = loc_of(child)
            if loc is None or not is_su2(loc[0]):
                continue
            if child.kind in FUNCTIONS and child.is_definition():
                cls = child.semantic_parent
                if cls is not None and cls.kind in CLASSES:
                    mem = members(cls, cache)
                    decls = [
                        (c.spelling, c.location.line, c.location.column)
                        for c in child.walk_preorder()
                        if c.kind in (K.PARM_DECL, K.VAR_DECL)
                        and c.spelling in mem
                        and loc_of(c)
                        and loc_of(c)[0] == loc[0]
                    ]
                    if decls:
                        used = {
                            c.spelling for c in child.walk_preorder() if c.spelling
                        } | set(mem)
                        out.append(
                            (
                                loc[0],
                                child.extent.start.line,
                                child.extent.end.line,
                                decls,
                                {d[0]: mem[d[0]] for d in decls},
                                used,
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
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    seen, entries = set(), []
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
        if e["file"] not in seen and re.search(args.regex, e["file"]):
            seen.add(e["file"])
            entries.append(e)

    functions = {}
    with Pool(args.j, initializer=init_worker) as pool:
        for i, out in enumerate(pool.imap_unordered(parse, entries, chunksize=2)):
            for path, start, end, decls, mem, used in out:
                f = functions.setdefault(
                    (path, start), [end, set(), defaultdict(set), set()]
                )
                f[1].update(decls)
                for name, locs in mem.items():
                    f[2][name] |= locs
                f[3] |= used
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
        if line > len(new):
            return None
        starts = [m.start() for m in TOKEN.finditer(new[line - 1])]
        tokens = TOKEN.findall(old[line - 1])
        if col - 1 not in starts or len(tokens) != len(starts):
            return None
        return tokens[starts.index(col - 1)].decode()

    clashes = edits = 0
    changed = set()
    for (path, start), (end, decls, mem, used) in sorted(functions.items()):
        renames = {}  # original name of the local -> (current name, new name)
        for name, line, col in decls:
            orig = original(path, line, col)
            member_origs = {original(*m) for m in mem[name]}
            if orig is None or orig in member_origs or None in member_origs:
                continue
            new = "val" + name[0].upper() + name[1:]
            n = 2
            while new in used or new in KEYWORDS | STD_NAMES:
                new = f"val{name[0].upper()}{name[1:]}{n}"
                n += 1
            used.add(new)
            renames[orig] = (name, new)
            clashes += 1
            print(
                f"{os.path.relpath(path)}:{line}: {name} (originally {orig}) clashes with member "
                f"(originally {sorted(member_origs)}) -> {new}"
            )
        if not renames:
            continue
        old, new_lines = lines_of(path)
        for line in range(start, end + 1):
            ta, tb = list(TOKEN.finditer(old[line - 1])), list(
                TOKEN.finditer(new_lines[line - 1])
            )
            if len(ta) != len(tb):
                continue
            text = new_lines[line - 1]
            for a, b in reversed(list(zip(ta, tb))):
                r = renames.get(a.group().decode())
                if r and b.group().decode() == r[0]:
                    text = text[: b.start()] + r[1].encode() + text[b.end() :]
                    edits += 1
            if text != new_lines[line - 1]:
                new_lines[line - 1] = text
                changed.add(path)
    if args.apply:
        for path in changed:
            with open(path, "wb") as f:
                f.write(b"\n".join(lines_of(path)[1]))
    print(
        f"{clashes} clashes, {edits} tokens"
        + (" changed." if args.apply else " to change.")
    )


if __name__ == "__main__":
    main()
