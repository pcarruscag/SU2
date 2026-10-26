#!/usr/bin/env python3
"""Strip the val_ prefix of parameters where it is safe, and update the \\param names in doc comments.

val_X becomes X (camelBack) unless, after all the renames, X is the name of another parameter or a
local variable of the function, of something referenced in its body, or of a member of its class or
base classes (e.g. SetDensity(val_density) { Density = val_density; } keeps valDensity because
the member becomes density). The decision is taken per function parameter, for all the declarations
of the function.

clang-tidy does not update comments, so the \\param lines of the doc comment of each function are
updated for every renamed parameter.

Usage (from the venv with the clang==14 bindings):
  fix_params.py -p build_tidy RENAMES.json OUT [-j N]   (writes OUT.json and OUT.yaml)
"""

import argparse
import hashlib
import json
import os
import re
import shlex
import sys
from collections import defaultdict
from multiprocessing import Pool

import clang.cindex as ci

sys.path.insert(0, os.path.dirname(__file__))
from convert_names import convert, drop_invalid  # noqa: E402
from run_tidy import is_su2, write_fixes  # noqa: E402

LIBCLANG = "/usr/lib/llvm-14/lib/libclang.so.1"
MESSAGE = re.compile(r"invalid case style for (.+) '(\w+)'")
K = ci.CursorKind
FUNCTIONS = {K.FUNCTION_DECL, K.CXX_METHOD, K.CONSTRUCTOR, K.FUNCTION_TEMPLATE}
CLASSES = {
    K.CLASS_DECL,
    K.STRUCT_DECL,
    K.CLASS_TEMPLATE,
    K.CLASS_TEMPLATE_PARTIAL_SPECIALIZATION,
}
REFERENCES = {
    K.DECL_REF_EXPR,
    K.MEMBER_REF_EXPR,
    K.MEMBER_REF,
    K.OVERLOADED_DECL_REF,
    K.TYPE_REF,
    K.TEMPLATE_REF,
    K.NAMESPACE_REF,
    K.VARIABLE_REF,
}
KEYWORDS = set(
    """alignas alignof and and_eq asm auto bitand bitor bool break case catch char char16_t
char32_t class compl const constexpr const_cast continue decltype default delete do double dynamic_cast
else enum explicit export extern false float for friend goto if inline int long mutable namespace new
noexcept not not_eq nullptr operator or or_eq private protected public register reinterpret_cast return
short signed sizeof static static_assert static_cast struct switch template this thread_local throw
true try typedef typeid typename union unsigned using virtual void volatile wchar_t while xor xor_eq
override final""".split()
)
# Names from std that SU2 uses unqualified (using namespace std), confusing as parameter names.
STD_NAMES = set(
    """vector string array map set list pair tuple function max min abs fabs pow sqrt exp log
size data begin end swap move copy fill sort find count distance array norm real imag isnan isinf
floor ceil round sin cos tan atan atan2 tanh erf hypot accumulate numeric_limits cout cerr endl
ifstream ofstream stringstream""".split()
)

# Set in each worker: {(file, offset): final name}, {old name: set of new names}.
FINAL = {}
NEW_OF_OLD = {}


def loc_of(cursor):
    loc = cursor.location
    if loc.file is None:
        return None
    # Header paths are relative to the directory of the compile command (the cwd of the worker).
    return (os.path.abspath(os.path.normpath(loc.file.name)), loc.offset)


def final(cursor):
    loc = loc_of(cursor)
    return FINAL.get(loc, cursor.spelling) if loc else cursor.spelling


def names_with_renames(names):
    """Adds the possible new names of each name (for references that cannot be resolved, e.g. dependent)."""
    out = set(names)
    for n in names:
        out |= NEW_OF_OLD.get(n, set())
    return out


def class_members(cls, cache):
    usr = cls.get_usr()
    if usr in cache:
        return cache[usr]
    cache[usr] = set()  # guard against recursion
    members = set()
    for child in cls.get_children():
        if child.kind == K.CXX_BASE_SPECIFIER:
            decl = child.type.get_declaration()
            if decl is None or decl.kind.is_invalid():
                decl = child.referenced
            if decl is not None and not decl.kind.is_invalid():
                tmpl = ci.conf.lib.clang_getSpecializedCursorTemplate(decl)
                members |= class_members(
                    tmpl if tmpl is not None and not tmpl.kind.is_invalid() else decl,
                    cache,
                )
        elif child.spelling:
            members |= {child.spelling, final(child)}
    cache[usr] = members
    return members


def doc_comment(cursor, files):
    """Returns (file, start, end) of the /*! ... */ or /// block right before the declaration."""
    loc = cursor.extent.start
    if loc.file is None:
        return None
    path = os.path.abspath(os.path.normpath(loc.file.name))
    if path not in files:
        with open(path, "rb") as f:
            files[path] = f.read()
    text = files[path]
    before = text[: loc.offset]
    # Allow template<...> and whitespace between the comment and the declaration.
    stripped = re.sub(rb"(\s|template\s*<[^;{}]*?>)*$", b"", before)
    if stripped.endswith(b"*/"):
        start = stripped.rfind(b"/*")
        return (path, start, len(stripped)) if start >= 0 else None
    return None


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
    variant = hashlib.md5(
        " ".join(a for a in clean if a.startswith("-D")).encode()
    ).hexdigest()[:8]

    cache = {}
    files = {}
    params = []  # (function key, index, param loc, old, blocked)
    docs = []  # (comment range, [(old name, param loc, function key, index)])

    def visit_function(fn):
        plist = [c for c in fn.get_children() if c.kind == K.PARM_DECL]
        if not plist:
            return
        key = fn.canonical.get_usr() or str(loc_of(fn))
        blocked = set()
        for p in plist:
            blocked |= {p.spelling, final(p)}
        cls = fn.semantic_parent
        if cls is not None and cls.kind in CLASSES:
            blocked |= class_members(cls, cache)
        body = next((c for c in fn.get_children() if c.kind == K.COMPOUND_STMT), None)
        init = [
            c
            for c in fn.get_children()
            if c.kind in (K.MEMBER_REF, K.CALL_EXPR, K.DECL_REF_EXPR)
        ]
        for node in ([body] if body else []) + init:
            for c in node.walk_preorder():
                if c.kind in (K.VAR_DECL, K.PARM_DECL):
                    blocked |= {c.spelling, final(c)}
                elif c.kind in REFERENCES:
                    ref = c.referenced
                    blocked |= names_with_renames(
                        {c.spelling} | ({final(ref)} if ref is not None else set())
                    )
        blocked = names_with_renames(blocked)
        for i, p in enumerate(plist):
            ploc = loc_of(p)
            if ploc and is_su2(ploc[0]):
                params.append((key, i, ploc, p.spelling, sorted(blocked)))
        comment = doc_comment(fn, files)
        if comment and is_su2(comment[0]):
            docs.append(
                (
                    comment,
                    [(p.spelling, loc_of(p), key, i) for i, p in enumerate(plist)],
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
    return variant, params, docs


def init_worker(final_map, new_of_old):
    global FINAL, NEW_OF_OLD
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)
    FINAL, NEW_OF_OLD = final_map, new_of_old


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("renames")
    parser.add_argument("out")
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    args = parser.parse_args()

    with open(args.renames) as f:
        data = json.load(f)
    final_map, new_of_old, param_diag = {}, defaultdict(set), {}
    for d in data["diagnostics"]:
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
            final_map[(d["file"], d["offset"])] = new
            new_of_old[m.group(2)].add(new)
            if m.group(1) == "parameter":
                param_diag[(d["file"], d["offset"])] = d

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    for e in database:
        e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
    database = [e for e in database if re.search(args.regex, e["file"])]

    # (function key, index) -> names a stripped parameter must not take.
    blocked = {}
    param_locs = defaultdict(set)
    old_names = {}
    docs = {}
    with Pool(
        args.j, initializer=init_worker, initargs=(final_map, new_of_old)
    ) as pool:
        for i, (_, params, tu_docs) in enumerate(
            pool.imap_unordered(parse, database, chunksize=2)
        ):
            for key, index, ploc, old, names in params:
                k = (key, index)
                param_locs[k].add(ploc)
                old_names[ploc] = old
                blocked.setdefault(k, set()).update(names)
            for comment, plist in tu_docs:
                docs.setdefault(comment, set()).update(
                    (old, ploc, key, index) for old, ploc, key, index in plist
                )
            print(f"\r[{i + 1}/{len(database)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    # Decide the new names.
    stripped = kept = 0
    final_param = {}
    for k, locs in param_locs.items():
        olds = {old_names[l] for l in locs}
        if len(olds) != 1:
            continue  # declarations use different names, leave them alone
        old = olds.pop()
        if not old.startswith("val_"):
            continue
        candidate = convert(old[len("val_") :], "camelBack") if len(old) > 4 else ""
        others = set()
        for (key2, i2), locs2 in param_locs.items():
            if key2 == k[0] and i2 != k[1]:
                others |= {final_map.get(l, old_names[l]) for l in locs2}
        ok = (
            re.match(r"^[a-z][a-zA-Z0-9]*$", candidate)
            and candidate not in KEYWORDS | STD_NAMES
            and candidate not in blocked[k]
            and candidate not in others
            and all(l in param_diag and param_diag[l]["replacements"] for l in locs)
        )
        if ok:
            stripped += 1
            for l in locs:
                final_param[l] = candidate
        else:
            kept += 1
    # Two stripped parameters of the same function with the same name.
    by_function = defaultdict(list)
    for (key, index), locs in param_locs.items():
        for l in locs:
            if l in final_param:
                by_function[key].append((final_param[l], l))
    for key, entries in by_function.items():
        names = defaultdict(set)
        for name, l in entries:
            names[name].add(l)
        for name, ls in names.items():
            indices = {
                k[1] for k, locs in param_locs.items() if k[0] == key and locs & ls
            }
            if len(indices) > 1:
                for l in ls:
                    final_param.pop(l)

    for loc, name in final_param.items():
        d = param_diag[loc]
        d["replacements"] = [[r[0], r[1], r[2], name] for r in d["replacements"]]

    # Doc comments.
    doc_fixes = []
    for (path, start, end), plist in docs.items():
        with open(path, "rb") as f:
            text = f.read()[start:end]
        for old, ploc, _, _ in plist:
            new = final_param.get(ploc) or final_map.get(ploc)
            if not new or new == old:
                continue
            pattern = re.compile(
                rb"(\\param(\[[a-z, ]*\])?\s+)" + re.escape(old.encode()) + rb"\b"
            )
            for m in pattern.finditer(text):
                offset = start + m.start() + len(m.group(1))
                doc_fixes.append((path, offset, len(old.encode()), new))
    by_file = defaultdict(set)
    for fix in doc_fixes:
        by_file[fix[0]].add(fix)
    for path, fixes in sorted(by_file.items()):
        data["diagnostics"].append(
            {
                "check": "doc-param",
                "message": "update \\param names",
                "file": path,
                "offset": 0,
                "line": 1,
                "replacements": sorted(fixes),
            }
        )

    drop_invalid(data["diagnostics"])
    with open(args.out + ".json", "w") as f:
        json.dump(data, f, indent=0)
    write_fixes(data["diagnostics"], args.out + ".yaml")
    print(
        f"val_ stripped for {stripped} parameters, kept for {kept}; {len(set(doc_fixes))} \\param names updated."
    )


if __name__ == "__main__":
    main()
