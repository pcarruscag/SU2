#!/usr/bin/env python3
"""Find renames that make two different declarations share a name in the same scope.

Clashes of local variables with members are caught by -Wshadow, and some clashes are compile errors,
but these can silently change behavior:
  - two methods of a class (or of its bases/derived classes) get the same name, merging overload sets
    or hiding/overriding each other;
  - a field of a derived class gets the name of a field of a base class (hiding);
  - two free functions of a namespace get the same name (overloads).

Each translation unit is parsed with libclang to collect the declarations of every class (with its
bases) and namespace defined in SU2's sources. Then the renames are applied, and every group of
declarations with different original names but the same final name, in a class hierarchy or a
namespace, is reported.

Usage (from the venv with the clang==14 bindings):
  check_collisions.py -p build_tidy NAMING.json [-j N]
"""

import argparse
import json
import os
import re
import shlex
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
MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")

K = ci.CursorKind
CLASSES = {
    K.CLASS_DECL,
    K.STRUCT_DECL,
    K.CLASS_TEMPLATE,
    K.CLASS_TEMPLATE_PARTIAL_SPECIALIZATION,
    K.UNION_DECL,
}
CALLABLES = {K.CXX_METHOD, K.FUNCTION_DECL, K.FUNCTION_TEMPLATE, K.CONVERSION_FUNCTION}
DATA = {K.FIELD_DECL, K.VAR_DECL}
TYPES = CLASSES | {
    K.ENUM_DECL,
    K.TYPEDEF_DECL,
    K.TYPE_ALIAS_DECL,
    K.TYPE_ALIAS_TEMPLATE_DECL,
}

ROOT = ""
POST = False  # check the renamed tree, declarations identified by (file, line)


def is_su2(path):
    return path.startswith(ROOT) and any(
        path.startswith(os.path.join(ROOT, d) + "/") for d in SU2_DIRS
    )


def location(cursor):
    loc = cursor.location
    if loc.file is None:
        return None
    # Header paths are relative to the directory of the compile command (the cwd of the worker).
    path = os.path.abspath(os.path.normpath(loc.file.name))
    if not is_su2(path):
        return None
    return (path, loc.line) if POST else (path, loc.offset)


def template_of(decl):
    """For a class template specialization, returns the template cursor."""
    tmpl = ci.conf.lib.clang_getSpecializedCursorTemplate(decl)
    return tmpl if tmpl is not None and not tmpl.kind.is_invalid() else decl


def collect(cursor, scope, scopes):
    """Records the declarations of SU2 classes and namespaces into scopes[usr]."""
    for child in cursor.get_children():
        loc = location(child)
        if loc is None:
            continue
        kind = child.kind
        if kind == K.NAMESPACE:
            usr = "ns:" + child.get_usr()
            scopes.setdefault(
                usr, {"name": child.spelling, "bases": [], "decls": set()}
            )
            collect(child, usr, scopes)
            continue
        if kind == K.LINKAGE_SPEC:
            collect(child, scope, scopes)
            continue
        # Skip out-of-line definitions, they are recorded in their class or namespace.
        parent = child.semantic_parent
        if parent is None:
            continue
        if cursor.kind == K.TRANSLATION_UNIT:
            if parent.kind != K.TRANSLATION_UNIT:
                continue
        elif parent != cursor:
            continue
        if child.spelling and (
            kind in CALLABLES | DATA | TYPES or kind == K.ENUM_CONSTANT_DECL
        ):
            scopes[scope]["decls"].add((child.spelling, kind.name, loc))
        if kind in CLASSES and child.is_definition():
            usr = child.get_usr()
            entry = scopes.setdefault(
                usr, {"name": child.spelling, "bases": [], "decls": set()}
            )
            for base in child.get_children():
                if base.kind == K.CXX_BASE_SPECIFIER:
                    decl = base.type.get_declaration()
                    if decl.kind.is_invalid():
                        decl = base.referenced
                    if decl is not None and not decl.kind.is_invalid():
                        base_usr = template_of(decl).get_usr()
                        if base_usr and base_usr not in entry["bases"]:
                            entry["bases"].append(base_usr)
            collect(child, usr, scopes)
        elif kind == K.ENUM_DECL and not child.is_scoped_enum():
            # Unscoped enumerators live in the enclosing scope.
            for value in child.get_children():
                vloc = location(value)
                if vloc:
                    scopes[scope]["decls"].add((value.spelling, value.kind.name, vloc))


def init_worker(root, post):
    global ROOT, POST
    ROOT, POST = root, post
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)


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
    tu = ci.Index.create().parse(
        entry["file"], args=clean, options=ci.TranslationUnit.PARSE_SKIP_FUNCTION_BODIES
    )
    scopes = {"ns:": {"name": "", "bases": [], "decls": set()}}
    collect(tu.cursor, "ns:", scopes)
    return scopes


def main():
    global ROOT, POST
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-p", required=True, help="Build directory with compile_commands.json."
    )
    parser.add_argument("naming_json")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="", help="Only parse sources matching this.")
    parser.add_argument(
        "--overrides", default=os.path.join(os.path.dirname(__file__), "overrides.txt")
    )
    args = parser.parse_args()
    ROOT = os.path.abspath(".")
    POST = args.post

    accepted = set()
    with open(args.overrides) as f:
        for line in f:
            fields = line.split("#")[0].split()
            if len(fields) == 3 and fields[0] == "accept":
                accepted.add((fields[1], fields[2]))

    with open(args.naming_json) as f:
        diagnostics = json.load(f)["diagnostics"]
    final_name = {}
    for d in diagnostics:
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
            final_name[(d["file"], d["offset"])] = new

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
    database = [e for e in database if re.search(args.regex, e["file"])]

    scopes = {}
    with Pool(args.j, initializer=init_worker, initargs=(ROOT, POST)) as pool:
        for i, tu_scopes in enumerate(
            pool.imap_unordered(parse, database, chunksize=4)
        ):
            for usr, s in tu_scopes.items():
                entry = scopes.setdefault(
                    usr, {"name": s["name"], "bases": [], "decls": set()}
                )
                entry["decls"] |= s["decls"]
                entry["bases"] += [b for b in s["bases"] if b not in entry["bases"]]
            print(f"\r[{i + 1}/{len(database)}]", end="", flush=True)
    print()

    def ancestors(usr, seen=None):
        seen = set() if seen is None else seen
        for b in scopes.get(usr, {}).get("bases", []):
            if b not in seen:
                seen.add(b)
                ancestors(b, seen)
        return seen

    conflicts = {}
    for usr, scope in scopes.items():
        group = [usr] + ([] if usr.startswith("ns:") else sorted(ancestors(usr)))
        by_final = defaultdict(set)
        for s in group:
            for name, kind, loc in scopes.get(s, {}).get("decls", ()):
                if POST:  # name is the final name, recover the original one
                    original = final_name.get((loc[0], loc[1], name), name)
                    by_final[name].add((original, kind, loc, scopes[s]["name"]))
                else:
                    by_final[final_name.get(loc, name)].add(
                        (name, kind, loc, scopes[s]["name"])
                    )
        for final, decls in by_final.items():
            if (final, scope["name"]) in accepted:
                continue
            if POST:
                renamed = any(d[0] != final for d in decls)
            else:
                renamed = any(d[2] in final_name for d in decls)
            if len({d[0] for d in decls}) > 1 and renamed:
                key = (final, frozenset((d[0], d[2]) for d in decls))
                conflicts[key] = (scope["name"], decls)

    print(f"=== {len(conflicts)} conflicts (final name: original names in scope)")
    for (final, _), (scope_name, decls) in sorted(
        conflicts.items(), key=lambda x: x[0][0]
    ):
        print(f"\n{final}  [in {scope_name or '<global>'}]")
        for name, kind, (path, offset), owner in sorted(decls):
            if POST:
                line = offset
            else:
                with open(path, "rb") as f:
                    line = f.read(offset).count(b"\n") + 1
            print(f"    {name:32} {kind:20} {owner:28} {os.path.relpath(path)}:{line}")


if __name__ == "__main__":
    main()
