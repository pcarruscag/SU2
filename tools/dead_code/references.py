#!/usr/bin/env python3
"""Extract the reference graph of SU2's declarations from the compile database of one build.

Every translation unit is parsed with libclang (with -UNDEBUG, so the arguments of assert are seen),
and for each declaration in SU2's sources (functions, methods, fields, variables, types, enumerators)
this records which other declarations it references. reachability.py then marks as live everything
reachable from the roots (main, the Python wrapper API, globals with side effects, ...).

Declarations are identified by their USR within a build, and by their source locations across builds
(the USR of a function depends on its parameter types, e.g. su2double differs in AD builds).

Also recorded, for each SU2 file, the lines that the preprocessor skipped in every translation unit
(inactive #ifdef branches), so that the uses of declarations in code that this build does not compile
are not lost.

Usage (from the venv with the clang==14 bindings):
  references.py BUILD_DIR OUT.json.gz [-j N] [--regex REGEX]
"""

import argparse
import ctypes
import gzip
import hashlib
import json
import os
import re
import shlex
import subprocess
import shutil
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
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SWIG_INTERFACES = ("SU2_PY/pySU2/pySU2.i", "SU2_PY/pySU2/pySU2ad.i")

K = ci.CursorKind
CLASSES = {
    K.CLASS_DECL.value,
    K.STRUCT_DECL.value,
    K.CLASS_TEMPLATE.value,
    K.CLASS_TEMPLATE_PARTIAL_SPECIALIZATION.value,
    K.UNION_DECL.value,
}
FUNCS = {
    K.FUNCTION_DECL.value,
    K.CXX_METHOD.value,
    K.FUNCTION_TEMPLATE.value,
    K.CONSTRUCTOR.value,
    K.DESTRUCTOR.value,
    K.CONVERSION_FUNCTION.value,
}
TYPES = CLASSES | {
    K.ENUM_DECL.value,
    K.TYPEDEF_DECL.value,
    K.TYPE_ALIAS_DECL.value,
    K.TYPE_ALIAS_TEMPLATE_DECL.value,
}
DATA = {K.FIELD_DECL.value, K.VAR_DECL.value}
TEMPLATES = {
    K.FUNCTION_TEMPLATE.value,
    K.CLASS_TEMPLATE.value,
    K.CLASS_TEMPLATE_PARTIAL_SPECIALIZATION.value,
}
TRACKED = FUNCS | TYPES | DATA | {K.ENUM_CONSTANT_DECL.value}
SCOPES = {K.NAMESPACE.value, K.LINKAGE_SPEC.value, K.UNEXPOSED_DECL.value}
REFS = {
    K.DECL_REF_EXPR.value,
    K.MEMBER_REF_EXPR.value,
    K.MEMBER_REF.value,
    K.TYPE_REF.value,
    K.TEMPLATE_REF.value,
    K.CALL_EXPR.value,
    K.OVERLOADED_DECL_REF.value,
    K.VARIABLE_REF.value,
}
# References that cannot be resolved in templates (dependent names) are kept by name.
BY_NAME = {
    K.DECL_REF_EXPR.value,
    K.MEMBER_REF_EXPR.value,
    K.CALL_EXPR.value,
    K.OVERLOADED_DECL_REF.value,
}
# Cursor kinds of the OpenMP directives (OMPParallelDirective ... in libclang 14).
OMP_DIRECTIVES = (K.OMP_PARALLEL_DIRECTIVE.value, 300)
# Members that can be used implicitly (construction, destruction, operators, range-for): live with
# their class.
IMPLICIT = re.compile(r"^(~|operator\W|operator [\w:]|begin$|end$|cbegin$|cend$)")


class RangeList(ctypes.Structure):
    _fields_ = [("count", ctypes.c_uint), ("ranges", ctypes.POINTER(ci.SourceRange))]


def init_worker():
    ci.Config.loaded or ci.Config.set_library_file(LIBCLANG)
    lib = ci.conf.lib
    lib.clang_getAllSkippedRanges.argtypes = [ctypes.c_void_p]
    lib.clang_getAllSkippedRanges.restype = ctypes.POINTER(RangeList)
    lib.clang_disposeSourceRangeList.argtypes = [ctypes.POINTER(RangeList)]
    lib.clang_getOverriddenCursors.argtypes = [
        ci.Cursor,
        ctypes.POINTER(ctypes.POINTER(ci.Cursor)),
        ctypes.POINTER(ctypes.c_uint),
    ]
    lib.clang_disposeOverriddenCursors.argtypes = [ctypes.POINTER(ci.Cursor)]
    global SEEN, PATHS, GUARDS, API_FILES
    SEEN, PATHS, GUARDS = set(), {}, {}
    API_FILES = python_api_files()


def python_api_files():
    """The headers whose public methods SWIG exposes to Python."""
    files = set()
    for interface in SWIG_INTERFACES:
        with open(os.path.join(ROOT, interface)) as f:
            for line in f:
                m = re.match(r'\s*%include\s+"(\.\./\.\./[^"]+)"', line)
                if m:
                    path = os.path.normpath(
                        os.path.join(ROOT, os.path.dirname(interface), m[1])
                    )
                    files.add(os.path.relpath(path, ROOT))
    return files


def su2_path(name):
    """Path relative to the repository if the file is one of SU2's sources, otherwise None."""
    path = PATHS.get(name)
    if path is None:
        full = os.path.abspath(name)
        rel = os.path.relpath(full, ROOT)
        path = rel if any(rel.startswith(d + "/") for d in SU2_DIRS) else ""
        PATHS[name] = path
    return path or None


def location(cursor):
    loc = cursor.location
    if loc.file is None:
        return None
    path = su2_path(loc.file.name)
    return (path, loc.line, loc.column) if path else None


def template_of(cursor):
    """For a specialization or instantiation, the template it comes from (else the cursor)."""
    tmpl = ci.conf.lib.clang_getSpecializedCursorTemplate(cursor)
    if tmpl is None or tmpl.kind.is_invalid():
        return cursor
    tmpl._tu = cursor._tu
    return tmpl


def targets(ref):
    """USRs that a reference to ref uses: ref itself and the template it was instantiated from."""
    # Declarations are keyed by their first declaration, the USR of others can differ (e.g. a
    # definition with top-level const parameters).
    # Members of instantiated class templates may not lead back to the template's declaration through
    # their USR, but they have its location: "@location" refers to all declarations at a location.
    usrs = {ref.canonical.get_usr()}
    for cursor in (ref, ref.canonical):
        loc = location(cursor)
        if loc is not None:
            usrs.add("@" + ":".join(map(str, loc)))
    for _ in range(3):
        tmpl = template_of(ref)
        if tmpl == ref:
            break
        usrs.add(tmpl.canonical.get_usr())
        ref = tmpl
    return usrs


def overridden(cursor):
    out = ctypes.POINTER(ci.Cursor)()
    num = ctypes.c_uint()
    ci.conf.lib.clang_getOverriddenCursors(cursor, ctypes.byref(out), ctypes.byref(num))
    bases = []
    for i in range(num.value):
        base = out[i]
        base._tu = cursor._tu
        bases.append(template_of(base))
    if num.value:
        ci.conf.lib.clang_disposeOverriddenCursors(out)
    return bases


def add_tokens(cursor, user, by_name):
    """Names that may only be resolved when a template is instantiated (dependent names) are not
    exposed by libclang (e.g. T::member, or calls whose arguments depend on T), so every identifier
    in the body of a template is taken as a use by name."""
    for token in cursor.get_tokens():
        if token.kind == ci.TokenKind.IDENTIFIER:
            by_name.add((user, token.spelling))


def qualified_name(cursor):
    parts = []
    while cursor is not None and cursor.kind != K.TRANSLATION_UNIT:
        parts.append(cursor.spelling or "(anonymous)")
        cursor = cursor.semantic_parent
    return "::".join(reversed(parts))


def visit(tu, key, out):
    """Walks the SU2 declarations of the translation unit, recording nodes and edges into out."""
    nodes, edges, by_name, overrides, roots = (
        out["nodes"],
        out["edges"],
        out["by_name"],
        out["overrides"],
        out["roots"],
    )
    main_file = su2_path(tu.spelling)

    def push(cursor, user, kind, in_template):
        children = list(cursor.get_children())
        for i, child in enumerate(children):
            stack.append((child, user, kind, in_template))
            if OMP_DIRECTIVES[0] <= child._kind_id < OMP_DIRECTIVES[1]:
                # libclang does not expose the statement of an OpenMP directive, and the extent of the
                # directive is only the pragma: use the identifiers up to the next statement.
                end = (
                    children[i + 1].extent.start
                    if i + 1 < len(children)
                    else cursor.extent.end
                )
                start = child.extent.start
                if start.file and end.file and start.file.name == end.file.name:
                    # Plain file locations (the directive comes from a macro, which cannot be tokenized).
                    extent = ci.SourceRange.from_locations(
                        ci.SourceLocation.from_position(
                            tu, start.file, start.line, start.column
                        ),
                        ci.SourceLocation.from_position(
                            tu, end.file, end.line, end.column
                        ),
                    )
                    for token in tu.get_tokens(extent=extent):
                        if token.kind == ci.TokenKind.IDENTIFIER:
                            by_name.add((user, token.spelling))

    stack = [(c, "", -1, False) for c in tu.cursor.get_children()]
    while stack:
        cursor, user, parent_kind, in_template = stack.pop()
        try:
            kind = cursor._kind_id
        except ValueError:
            continue
        if kind in SCOPES or kind in TRACKED:
            loc = location(cursor)
            if loc is None:
                continue
            if loc[0] != main_file:
                # With the USR: headers included several times with different macros declare
                # different things at the same location (special_vectorization.hpp).
                seen = (key, loc, kind, cursor.get_usr() if kind in TRACKED else "")
                if seen in SEEN:
                    continue
                SEEN.add(seen)
        if kind in SCOPES:
            push(cursor, "", kind, in_template)
            continue

        if kind in TRACKED:
            parent = cursor.semantic_parent
            pkind = parent._kind_id if parent is not None else -1
            if kind == K.VAR_DECL.value and pkind not in CLASSES | SCOPES | {
                K.TRANSLATION_UNIT.value
            }:
                # A local variable.
                push(cursor, user, kind, in_template)
                continue
            # Template parameters, lambdas, etc. are not tracked.
            usr = cursor.canonical.get_usr() or cursor.get_usr()
            if not usr:
                push(cursor, user, kind, in_template)
                continue
            node = nodes.get(usr)
            if node is None:
                node = nodes[usr] = {
                    "name": cursor.spelling,
                    "qual": qualified_name(cursor),
                    "kind": K.from_id(kind).name,
                    "locs": [],
                    "parent": "",
                    "flags": [],
                }
                if pkind in CLASSES or kind == K.ENUM_CONSTANT_DECL.value:
                    # An enumerator keeps its enum (which may be anonymous).
                    node["parent"] = parent.canonical.get_usr()
                if pkind in CLASSES:
                    node["flags"].append(cursor.access_specifier.name.lower())
                if (
                    kind in FUNCS
                    and kind != K.FUNCTION_TEMPLATE.value
                    and cursor.is_virtual_method()
                ):
                    node["flags"].append("virtual")
            if list(loc) not in node["locs"]:
                node["locs"].append(list(loc))
            if cursor.is_definition() and "defined" not in node["flags"]:
                node["flags"].append("defined")

            if node["parent"]:
                # A member keeps its class, and the class keeps the members it may use implicitly.
                edges.add((usr, node["parent"]))
                if (
                    kind in (K.CONSTRUCTOR.value, K.DESTRUCTOR.value)
                    or IMPLICIT.match(cursor.spelling)
                    or cursor.spelling.split("<")[0] == parent.spelling.split("<")[0]
                ):
                    # Constructor templates are FUNCTION_TEMPLATE.
                    edges.add((node["parent"], usr))
            if kind == K.FUNCTION_DECL.value and cursor.spelling == "main":
                roots.add(usr)
            if kind in FUNCS and loc[0] in API_FILES and "public" in node["flags"]:
                roots.add(usr)
                if "python" not in node["flags"]:
                    node["flags"].append("python")
            if kind == K.VAR_DECL.value and pkind not in CLASSES:
                if not cursor.type.is_const_qualified():
                    roots.add(usr)  # globals may have constructors with side effects
            if kind == K.CXX_METHOD.value and "virtual" in node["flags"]:
                for base in overridden(cursor):
                    if location(base) is None:
                        roots.add(usr)  # overrides a method of an external library
                    else:
                        overrides.add((base.canonical.get_usr(), usr))
            # A class template keeps its explicit/partial specializations and vice-versa.
            tmpl = template_of(cursor)
            if tmpl != cursor and tmpl.get_usr():
                edges.add((tmpl.canonical.get_usr(), usr))
            in_template = in_template or kind in TEMPLATES or pkind in TEMPLATES
            if in_template and kind in FUNCS | DATA:
                add_tokens(cursor, usr, by_name)
            push(cursor, usr, kind, in_template)
            continue

        if kind == K.LAMBDA_EXPR.value:
            # The parameters of a generic lambda are dependent too.
            add_tokens(cursor, user, by_name)

        if kind in REFS:
            # The member names of a constructor's initializer list do not make a field used.
            if not (kind == K.MEMBER_REF.value and parent_kind == K.CONSTRUCTOR.value):
                ref = cursor.referenced
                if ref is not None and location(ref) is not None:
                    for target in targets(ref):
                        edges.add((user, target))
                elif kind in BY_NAME and ref is None and cursor.spelling:
                    by_name.add((user, cursor.spelling))
                if kind == K.OVERLOADED_DECL_REF.value and cursor.spelling:
                    by_name.add((user, cursor.spelling))
        push(cursor, user, kind, in_template)


def skipped_lines(tu):
    """{file: [[first, last], ...]} lines skipped by the preprocessor, and the SU2 files included."""
    files = set()
    main_file = su2_path(tu.spelling)
    if main_file:
        files.add(main_file)
    for inc in tu.get_includes():
        path = su2_path(inc.include.name)
        if path:
            files.add(path)
    skipped = {f: [] for f in files}
    ranges = ci.conf.lib.clang_getAllSkippedRanges(tu.obj)
    for i in range(ranges.contents.count):
        r = ranges.contents.ranges[i]
        if r.start.file is None:
            continue
        path = su2_path(r.start.file.name)
        # The range spans from the #if/#else/#elif line to the #endif line. Skip the include guards
        # (a header included again is skipped entirely).
        if path and r.end.line - r.start.line > 1 and r.start.line != guard_line(path):
            skipped.setdefault(path, []).append([r.start.line, r.end.line])
    ci.conf.lib.clang_disposeSourceRangeList(ranges)
    return skipped


def guard_line(path):
    """The line of the #ifndef of the include guard of the file, if it has one."""
    if path not in GUARDS:
        GUARDS[path] = 0
        with open(os.path.join(ROOT, path), errors="replace") as f:
            directives = [
                (i, line.split())
                for i, line in enumerate(f, 1)
                if line.lstrip().startswith("#") and len(line.split()) >= 2
            ][:2]
        if (
            len(directives) == 2
            and directives[0][1][0] == "#ifndef"
            and directives[1][1][:2] == ["#define", directives[0][1][1]]
        ):
            GUARDS[path] = directives[0][0]
    return GUARDS[path]


def compile_args(entry):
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
    return clean


def parse(task):
    entry, extra = task
    args = compile_args(entry) + extra
    # Translation units with the same macros see the same headers.
    # Unit tests are kept apart (to find code that only the tests use), so their headers are walked
    # again.
    is_test = os.path.relpath(entry["file"], ROOT).startswith("UnitTests/")
    key = hashlib.md5(
        " ".join(a for a in args if a.startswith(("-D", "-U"))).encode()
    ).hexdigest() + ("T" if is_test else "")
    os.chdir(entry["directory"])
    tu = ci.Index.create().parse(
        entry["file"],
        args=args,
        options=ci.TranslationUnit.PARSE_DETAILED_PROCESSING_RECORD,
    )
    errors = [str(d) for d in tu.diagnostics if d.severity >= ci.Diagnostic.Error]
    out = {
        "nodes": {},
        "edges": set(),
        "by_name": set(),
        "overrides": set(),
        "roots": set(),
    }
    visit(tu, key, out)
    out["skipped"] = skipped_lines(tu)
    out["file"] = os.path.relpath(entry["file"], ROOT)
    out["errors"] = errors[:20]
    out["is_test"] = is_test
    for k in ("edges", "by_name", "overrides", "roots"):
        out[k] = list(out[k])
    return out


def clang_extra_args(out_dir):
    """clang has no omp.h of its own (use gcc's), and asserts are analyzed (-UNDEBUG)."""
    shim = os.path.join(out_dir, "include_shim")
    os.makedirs(shim, exist_ok=True)
    gcc_inc = subprocess.run(
        ["gcc", "-print-file-name=include"], capture_output=True, text=True
    ).stdout.strip()
    shutil.copy(os.path.join(gcc_inc, "omp.h"), shim)
    # clang reports OpenMP 5.0, which would select the OMPT backend of OpDiLib (needs omp-tools.h).
    return ["-isystem" + shim, "-DFORCE_OPDI_MACRO_BACKEND", "-UNDEBUG"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("build_dir")
    parser.add_argument("out")
    parser.add_argument("-j", type=int, default=min(16, os.cpu_count()))
    parser.add_argument("--regex", default="", help="Only parse sources matching this.")
    args = parser.parse_args()

    build_dir = os.path.abspath(args.build_dir)
    with open(os.path.join(build_dir, "compile_commands.json")) as f:
        database = json.load(f)
    # Each source once per distinct set of macros (the same file can be in several targets).
    entries, keys = [], set()
    for e in database:
        path = os.path.normpath(os.path.join(e["directory"], e["file"]))
        rel = os.path.relpath(path, ROOT)
        if not any(rel.startswith(d + "/") for d in SU2_DIRS) or not re.search(
            args.regex, rel
        ):
            continue
        e["file"] = path
        macros = tuple(sorted(a for a in compile_args(e) if a.startswith(("-D", "-U"))))
        if (path, macros) not in keys:
            keys.add((path, macros))
            entries.append(e)
    extra = clang_extra_args(os.path.join(os.path.dirname(os.path.abspath(args.out))))

    result = {
        "build": os.path.relpath(build_dir, ROOT),
        "nodes": {},
        "edges": set(),
        "by_name": set(),
        "overrides": set(),
        "roots": set(),
        "test_edges": set(),
        "test_by_name": set(),
        "test_roots": set(),
        "inactive": {},
        "files": {},
        "errors": {},
    }
    # Lines skipped in every translation unit that includes the file.
    inactive = result["inactive"]
    with Pool(args.j, initializer=init_worker) as pool:
        tasks = [(e, extra) for e in entries]
        for i, out in enumerate(pool.imap_unordered(parse, tasks)):
            print(f"[{i + 1}/{len(entries)}] {out['file']}", flush=True)
            if out["errors"]:
                result["errors"][out["file"]] = out["errors"]
            for usr, node in out["nodes"].items():
                known = result["nodes"].setdefault(usr, node)
                if known is not node:
                    for loc in node["locs"]:
                        if loc not in known["locs"]:
                            known["locs"].append(loc)
                    for flag in node["flags"]:
                        if flag not in known["flags"]:
                            known["flags"].append(flag)
            prefix = "test_" if out["is_test"] else ""
            for k in ("edges", "by_name", "roots"):
                result[prefix + k].update(
                    map(tuple, out[k]) if k != "roots" else out[k]
                )
            result["overrides"].update(map(tuple, out["overrides"]))
            for path, ranges in out["skipped"].items():
                lines = set()
                for first, last in ranges:
                    lines.update(range(first + 1, last))
                inactive[path] = (
                    lines if path not in inactive else inactive[path] & lines
                )
                result["files"].setdefault(path, 0)
                result["files"][path] += 1

    for k in (
        "edges",
        "by_name",
        "overrides",
        "roots",
        "test_edges",
        "test_by_name",
        "test_roots",
    ):
        result[k] = sorted(result[k])
    result["inactive"] = {p: sorted(l) for p, l in inactive.items() if l}
    with gzip.open(args.out, "wt") as f:
        json.dump(result, f)
    print(
        f"{len(result['nodes'])} declarations, {len(result['edges'])} references, "
        f"{len(result['errors'])} translation units with errors. Wrote {args.out}"
    )


if __name__ == "__main__":
    main()
