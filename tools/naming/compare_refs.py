#!/usr/bin/env python3
"""Check that every identifier refers to the same declaration before and after the renaming.

The same translation unit is parsed in the original tree and in the renamed tree (lines and token
positions are the same, renames replace identifiers one for one). For each reference in SU2's sources,
the declaration it resolves to is identified by (file, line, token index) in both trees; any reference
that resolves to a different declaration after the renaming is a change of meaning.

Usage (from the venv with the clang==14 bindings):
  compare_refs.py OLD_BUILD OLD_ROOT NEW_BUILD NEW_ROOT [--regex FILES] [-j N]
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

LIBCLANG = "/usr/lib/llvm-14/lib/libclang.so.1"
SU2_DIRS = (
    "Common",
    "SU2_CFD",
    "SU2_DEF",
    "SU2_DOT",
    "SU2_GEO",
    "SU2_SOL",
    "UnitTests",
)
TOKEN = re.compile(rb"[A-Za-z_]\w*")
K = ci.CursorKind
REFS = {
    K.DECL_REF_EXPR,
    K.MEMBER_REF_EXPR,
    K.MEMBER_REF,
    K.TYPE_REF,
    K.TEMPLATE_REF,
    K.NAMESPACE_REF,
    K.VARIABLE_REF,
    K.OVERLOADED_DECL_REF,
    K.CALL_EXPR,
}


class Tree:
    def __init__(self, root):
        self.root = os.path.realpath(root)
        self.lines = {}

    def rel(self, path):
        path = os.path.realpath(path)
        if not path.startswith(self.root + "/"):
            return None
        rel = os.path.relpath(path, self.root)
        return rel if rel.split("/")[0] in SU2_DIRS else None

    def key(self, location):
        """(relative file, line, token index) of a source location."""
        if location.file is None:
            return None
        rel = self.rel(location.file.name)
        if rel is None:
            return None
        if rel not in self.lines:
            with open(os.path.join(self.root, rel), "rb") as f:
                self.lines[rel] = f.read().split(b"\n")
        line = (
            self.lines[rel][location.line - 1]
            if location.line <= len(self.lines[rel])
            else b""
        )
        starts = [m.start() for m in TOKEN.finditer(line)]
        col = location.column - 1
        if col not in starts:
            return None
        return (rel, location.line, starts.index(col))


def parse(args):
    entry, root = args
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)
    cmd = shlex.split(entry["command"])[1:]
    clean, skip = [], False
    for a in cmd:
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
    tree = Tree(root)
    refs = defaultdict(set)
    for c in tu.cursor.walk_preorder():
        try:
            if c.kind not in REFS:
                continue
        except ValueError:  # cursor kind unknown to the Python bindings
            continue
        k = tree.key(c.location)
        if k is None:
            continue
        ref = c.referenced
        if ref is None:
            continue
        target = tree.key(ref.location)
        if target is None:  # outside SU2 (std, codi, ...): identify by spelling
            target = ("<external>", ref.spelling, ref.kind.name)
        refs[k].add(target)
    errors = [str(d) for d in tu.diagnostics if d.severity >= 3][:3]
    return dict(refs), errors


def load(build, root, regex):
    with open(os.path.join(build, "compile_commands.json")) as f:
        database = json.load(f)
    out = {}
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
        rel = os.path.relpath(os.path.realpath(e["file"]), os.path.realpath(root))
        if rel.split("/")[0] in SU2_DIRS and re.search(regex, rel) and rel not in out:
            out[rel] = e
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("old_build")
    parser.add_argument("old_root")
    parser.add_argument("new_build")
    parser.add_argument("new_root")
    parser.add_argument("--regex", default="")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    args = parser.parse_args()
    args.old_root, args.new_root = os.path.abspath(args.old_root), os.path.abspath(
        args.new_root
    )

    old = load(args.old_build, args.old_root, args.regex)
    new = load(args.new_build, args.new_root, args.regex)
    files = sorted(set(old) & set(new))
    jobs = [(old[f], args.old_root) for f in files] + [
        (new[f], args.new_root) for f in files
    ]
    with Pool(args.j) as pool:
        results = pool.map(parse, jobs, chunksize=1)
    n = len(files)
    differences = defaultdict(set)
    compared = 0
    for i, f in enumerate(files):
        (ro, eo), (rn, en) = results[i], results[n + i]
        if eo or en:
            print(f"{f}: parse errors old={eo} new={en}")
        common = ro.keys() & rn.keys()
        compared += len(common)
        if len(common) < 0.9 * max(len(ro), len(rn)):
            print(f"{f}: only {len(common)} of {len(ro)}/{len(rn)} references aligned")
        for k in common:
            if ro[k] != rn[k]:
                differences[k] = (frozenset(ro[k]), frozenset(rn[k]))
    for (rel, line, idx), (o, nw) in sorted(differences.items()):
        with open(os.path.join(args.new_root, rel), "rb") as fh:
            text = fh.read().split(b"\n")[line - 1].decode(errors="replace").strip()
        print(f"{rel}:{line} token {idx}: {text[:100]}")
        print(f"    old -> {sorted(o)}")
        print(f"    new -> {sorted(nw)}")
    print(
        f"{len(files)} files, {compared} references compared, {len(differences)} resolve differently."
    )


if __name__ == "__main__":
    main()
