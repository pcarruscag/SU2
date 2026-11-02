#!/usr/bin/env python3
"""Remove the dead declarations found by reachability.py (dead.json), with their documentation.

Each location of a dead declaration (the declaration in a header, out-of-line definitions) is found
with libclang in a translation unit of one of the builds that compiles it, which gives its exact
extent and its documentation comment. Declarations that are not where expected, that come from
macros, or that share their statement with other declarations (int a, b;) are not removed but
listed for manual review.

Usage (from the venv with the clang==14 bindings):
  remove.py DEAD.json BUILD_DIR [BUILD_DIR ...] [--dry-run]
"""

import argparse
import json
import os
import re
import subprocess
from collections import defaultdict

import clang.cindex as ci

from references import LIBCLANG, ROOT, clang_extra_args, compile_args

KINDS = {
    "CXX_METHOD",
    "FUNCTION_DECL",
    "FUNCTION_TEMPLATE",
    "CONSTRUCTOR",
    "FIELD_DECL",
    "VAR_DECL",
    "ENUM_DECL",
    "ENUM_CONSTANT_DECL",
    "CLASS_DECL",
    "STRUCT_DECL",
    "CLASS_TEMPLATE",
    "TYPE_ALIAS_DECL",
    "TYPE_ALIAS_TEMPLATE_DECL",
    "TYPEDEF_DECL",
}


def translation_units(build_dir):
    """{file: compile command entry of a translation unit that includes it}."""
    with open(os.path.join(build_dir, "compile_commands.json")) as f:
        by_object = {}
        for e in json.load(f):
            e["file"] = os.path.normpath(os.path.join(e["directory"], e["file"]))
            by_object[e["output"]] = e
    deps = subprocess.run(
        [os.path.join(ROOT, "ninja"), "-C", build_dir, "-t", "deps"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    units = {}
    entry = None
    for line in deps.splitlines():
        if line and not line.startswith(" "):
            entry = by_object.get(line.split(":")[0])
        elif line.strip() and entry is not None:
            path = os.path.relpath(
                os.path.normpath(os.path.join(build_dir, line.strip())), ROOT
            )
            # Prefer the source file itself, then any translation unit other than unit tests.
            rank = (
                0 if entry["file"] == os.path.join(ROOT, path) else 1 + is_test(entry)
            )
            if path not in units or rank < units[path][0]:
                units[path] = (rank, entry)
    return {path: entry for path, (_, entry) in units.items()}


def is_test(entry):
    return os.path.relpath(entry["file"], ROOT).startswith("UnitTests/")


def comment_range(cursor):
    """(start offset, end offset) of the documentation comment of the cursor, or None."""
    r = ci.conf.lib.clang_Cursor_getCommentRange(cursor)
    if r.start.file is None:
        return None
    return r.start.offset, r.end.offset


def find_ranges(tu, path, locs, text):
    """{loc: (start, end) offsets to remove, or an error string}."""
    out = {}
    f = tu.get_file(os.path.join(ROOT, path))
    for loc in locs:
        line, col, name = loc[1], loc[2], loc[3]
        cursor = ci.Cursor.from_location(
            tu, ci.SourceLocation.from_position(tu, f, line, col)
        )
        # The cursor at the name may be a reference (e.g. in a qualified name); go up to the decl.
        while cursor is not None and cursor.kind.name not in KINDS:
            cursor = cursor.semantic_parent if cursor.kind.is_reference() else None
        if (
            name == "(anonymous)"
            and cursor is not None
            and cursor.kind.name == "ENUM_DECL"
        ):
            name = cursor.spelling
        if cursor is None or cursor.spelling.split("<")[0] != name.split("<")[0]:
            out[tuple(loc)] = f"no declaration of {name} found"
            continue
        if cursor.kind.name == "ENUM_CONSTANT_DECL":
            # The only enumerator of an anonymous enum (enum { SIZE = N };): the whole enum.
            enum = cursor.semantic_parent
            if enum.is_anonymous() and len(list(enum.get_children())) == 1:
                cursor = enum
        ext = cursor.extent
        if ext.start.file is None or os.path.relpath(ext.start.file.name, ROOT) != path:
            out[tuple(loc)] = "declared through a macro"
            continue
        start, end = ext.start.offset, ext.end.offset
        # The extent of an alias template (the alias in it) does not include "template <...>".
        m = re.search(r"template\s*<[^;{}]*>\s*$", text[max(start - 300, 0) : start])
        if m and cursor.kind.name == "TYPE_ALIAS_DECL":
            start -= len(m.group(0))
        if cursor.kind.name in ("FIELD_DECL", "VAR_DECL"):
            # Several declarators in one statement (int a, b;) have the same start.
            siblings = sorted(
                (c.location.offset, c.extent.end.offset)
                for c in cursor.semantic_parent.get_children()
                if c.kind == cursor.kind
                and c.extent.start.file is not None
                and c.extent.start.file.name == ext.start.file.name
                and c.extent.start.offset == start
            )
            if len(siblings) > 1:
                out[tuple(loc)] = (
                    "statement",
                    start,
                    tuple(siblings),
                    cursor.location.offset,
                )
                continue
        out[tuple(loc)] = (start, end, comment_range(cursor), cursor.kind.name)
    return out


def expand(text, start, end, comment, kind):
    """Extends a declaration's extent to whole lines, with its ';', trailing and leading comments."""
    n = len(text)
    i = end
    while i < n and text[i] in " \t":
        i += 1
    if kind == "ENUM_CONSTANT_DECL":
        if i < n and text[i] == ",":
            i += 1
    elif i < n and text[i] == ";":
        i += 1
    end = i
    # Trailing comment (/*!< ... */ or // ...).
    # (A /* comment */ that starts on the line may continue on the next ones.)
    m = re.match(r"[ \t]*(//[^\n]*|/\*.*?\*/)?[ \t]*(?=\n)", text[end:], re.S)
    if m:
        end += m.end()
    if (
        comment is not None
        and comment[1] <= start
        and not text[comment[1] : start].strip()
    ):
        start = comment[0]
    # Whole lines when the declaration is alone on them.
    line_start = text.rfind("\n", 0, start) + 1
    if not text[line_start:start].strip():
        start = line_start
        if end < n and text[end] == "\n":
            end += 1
        elif not text[end : text.find("\n", end)].strip():
            end = text.find("\n", end) + 1
    return start, end


def declarator_start(text, offset):
    """Start of the declarator whose name is at offset (with its * and &)."""
    while text[offset - 1] in "*&":
        offset -= 1
    return offset


def trailing(text, i):
    """(end of the ',' or ';' after offset i, end of the comment that follows on the same line)."""
    m = re.match(r"\s*[,;]", text[i:])
    i += m.end()
    m = re.match(r"[ \t]*(//[^\n]*|/\*.*?\*/)", text[i:], re.S)
    return i, i + m.end() if m else i


def rewrite_statement(text, start, declarators, dead):
    """(start, end, replacement) of a statement with several declarators, without the dead ones."""
    live = [d for d in declarators if d[0] not in dead]
    _, end = trailing(text, declarators[-1][1])
    if not live:
        return start, end, None
    prefix = text[start : declarator_start(text, declarators[0][0])]
    indent = " " * (len(text[text.rfind("\n", 0, start) + 1 : start]) + 4)
    parts = []
    for k, (name, decl_end) in enumerate(live):
        sep_end, comment_end = trailing(text, decl_end)
        part = text[declarator_start(text, name) : decl_end] + (
            "," if k + 1 < len(live) else ";"
        )
        if comment_end > sep_end:
            part += " " + text[sep_end:comment_end].strip()
        parts.append(part)
    # One line if the statement was on one line.
    separator = "\n" + indent if "\n" in text[start:end] else " "
    return start, end, prefix + separator.join(parts)


def remove(path, ranges):
    with open(os.path.join(ROOT, path), encoding="latin-1") as f:
        text = f.read()
    # Ranges nested in others (members of dead classes) go with them.
    spans = []
    for start, end, new in sorted(ranges, key=lambda r: r[:2]):
        if spans and start < spans[-1][1]:
            spans[-1] = (spans[-1][0], max(end, spans[-1][1]), spans[-1][2])
        else:
            spans.append((start, end, new))
    for start, end, new in reversed(spans):
        if new is not None:
            text = text[:start] + new + text[end:]
            continue
        text = text[:start] + text[end:]
        # No double blank lines where something was removed.
        if (
            text[max(start - 2, 0) : start] == "\n\n"
            and text[start : start + 1] == "\n"
        ):
            text = text[:start] + text[start + 1 :]
    # Preprocessor blocks that became empty.
    text = re.sub(r"\n[ \t]*#if[^\n]*\n(\s*\n)*[ \t]*#endif[^\n]*", "", text)
    with open(os.path.join(ROOT, path), "w", encoding="latin-1") as f:
        f.write(text)


ERRORS = re.compile(
    r"^(?P<path>[^:\s]+):(?P<line>\d+):(?P<col>\d+): error: (?:"
    r"(?P<override>.*marked ‘(?:override|final)’, but (?:does not override|is not virtual))|"
    r"class ‘[^’]+’ does not have any field named ‘(?P<field>\w+)’)"
)


def matching(text, i):
    """Offset after the bracket that closes the one at offset i."""
    depth = 0
    for j in range(i, len(text)):
        if text[j] in "({[":
            depth += 1
        elif text[j] in ")}]":
            depth -= 1
            if depth == 0:
                return j + 1
    raise ValueError("unbalanced")


def fix_errors(build_dir, log):
    """Repairs the uses of removed declarations that the compiler reports in the log: override/final
    of methods whose base was removed, and members initialized in constructors."""
    fixes = defaultdict(set)
    with open(log, errors="replace") as f:
        for line in f:
            m = ERRORS.match(line.strip())
            if m is None:
                continue
            path = os.path.relpath(
                os.path.normpath(os.path.join(build_dir, m["path"])), ROOT
            )
            if os.path.isabs(m["path"]):
                path = os.path.relpath(m["path"], ROOT)
            kind = "override" if m["override"] else "field"
            fixes[path].add((int(m["line"]), int(m["col"]), kind, m["field"] or ""))
    for path, items in fixes.items():
        with open(os.path.join(ROOT, path), encoding="latin-1") as f:
            text = f.read()
        starts = [0] + [i + 1 for i, c in enumerate(text) if c == "\n"]
        edits = []
        for line, col, kind, field in items:
            i = starts[line - 1] + col - 1
            if kind == "override":
                # The specifier after the parameter list of the declaration at i.
                m = re.compile(r"\s+(override|final)\b").search(
                    text, matching(text, text.index("(", i))
                )
                edits.append((m.start(), m.end(), ""))
            else:
                assert text.startswith(field, i), (path, line, text[i : i + 40])
                end = matching(text, i + len(field))
                after = re.compile(r"\s*,\s*").match(text, end)
                before = re.compile(r",\s*$|:\s*$").search(text[:i])
                if after:
                    edits.append((i, after.end(), ""))
                elif before.group(0).startswith(","):
                    edits.append((before.start(), end, ""))
                else:
                    # The only initializer: also the ':'.
                    edits.append((before.start(), end, " "))
        for start, end, new in sorted(set(edits), reverse=True):
            text = text[:start] + new + text[end:]
        with open(os.path.join(ROOT, path), "w", encoding="latin-1") as f:
            f.write(text)
        print(f"{path}: {len(set(edits))} fixes")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("dead")
    parser.add_argument("build_dirs", nargs="+")
    parser.add_argument(
        "--fix-errors",
        metavar="LOG",
        help="Instead of removing, repair the errors in the build log of the (single) build dir.",
    )
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument(
        "--keep", default="^$", help="Keep the declarations whose name matches this."
    )
    parser.add_argument(
        "--regex", default="", help="Only remove in the files that match this."
    )
    args = parser.parse_args()
    if args.fix_errors:
        fix_errors(os.path.abspath(args.build_dirs[0]), args.fix_errors)
        return
    ci.Config.set_library_file(LIBCLANG)
    ci.conf.lib.clang_Cursor_getCommentRange.argtypes = [ci.Cursor]
    ci.conf.lib.clang_Cursor_getCommentRange.restype = ci.SourceRange

    with open(args.dead) as f:
        dead = json.load(f)
    # Short name of each declaration (the cursor's spelling).
    pending = defaultdict(list)
    for d in dead:
        if re.search(args.keep, d["name"]):
            continue
        name = d["name"].split("::")[-1]
        if d["kind"] == "CONSTRUCTOR":
            name = d["name"].split("::")[-2]
        for path, line, col in d["locs"]:
            if re.search(args.regex, path):
                pending[path].append([path, line, col, name, d["name"]])

    extra = clang_extra_args(os.path.join(os.path.dirname(os.path.abspath(args.dead))))
    ranges, problems = defaultdict(set), {}
    statements = defaultdict(
        dict
    )  # path -> start -> [declarators, offsets of the dead names]
    for build_dir in args.build_dirs:
        if not pending:
            break
        units = translation_units(os.path.abspath(build_dir))
        by_unit = defaultdict(list)
        for path in pending:
            if path in units:
                by_unit[units[path]["file"]].append(path)
        for source, paths in sorted(by_unit.items()):
            entry = units[paths[0]]
            os.chdir(entry["directory"])
            tu = ci.Index.create().parse(
                entry["file"], args=compile_args(entry) + extra, options=0
            )
            for path in paths:
                with open(os.path.join(ROOT, path), encoding="latin-1") as f:
                    text = f.read()
                found = find_ranges(tu, path, pending[path], text)
                left = []
                for loc in pending[path]:
                    result = found[tuple(loc)]
                    if isinstance(result, str):
                        problems[tuple(loc)] = result
                        left.append(loc)
                    elif result[0] == "statement":
                        problems.pop(tuple(loc), None)
                        stmt = statements[path].setdefault(
                            result[1], [result[2], set()]
                        )
                        stmt[1].add(result[3])
                    else:
                        problems.pop(tuple(loc), None)
                        ranges[path].add(expand(text, *result) + (None,))
                if left:
                    pending[path] = left
                else:
                    del pending[path]
            print(f"{os.path.relpath(source, ROOT)}: {len(paths)} files", flush=True)

    for path, stmts in statements.items():
        with open(os.path.join(ROOT, path), encoding="latin-1") as f:
            text = f.read()
        for start, (declarators, dead_names) in stmts.items():
            start, end, new = rewrite_statement(text, start, declarators, dead_names)
            if new is None:
                start, end = expand(text, start, end, None, "")
            ranges[path].add((start, end, new))
            if args.dry_run:
                print(f"{path}:\n{text[start:end]}\n->\n{new}\n")

    for path, locs in pending.items():
        for loc in locs:
            problems.setdefault(tuple(loc), "no translation unit compiles it")
    for loc, why in sorted(problems.items()):
        print(f"NOT REMOVED {loc[0]}:{loc[1]}:{loc[2]} {loc[4]}: {why}")
    print(
        f"{sum(len(r) for r in ranges.values())} ranges in {len(ranges)} files, {len(problems)} not removed"
    )
    if not args.dry_run:
        for path, r in ranges.items():
            remove(path, r)


if __name__ == "__main__":
    main()
