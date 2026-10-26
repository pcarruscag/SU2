#!/usr/bin/env python3
"""Run clang-tidy in parallel over a compile database and merge the results of all translation units.

The fixes of a header are exported once per translation unit that includes it, and each translation
unit only contains the usages it sees. This script takes the union of the replacements of each
diagnostic (keyed by check, message and location) and writes:
  OUT.json  all diagnostics, with file, line, and replacements;
  OUT.yaml  the merged replacements, for clang-apply-replacements (only with --fixes).

Run from the repository root.

Usage: run_tidy.py -p build_tidy --checks='-*,readability-identifier-naming' --out naming [--fixes]
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed


SU2_DIRS = (
    "Common",
    "SU2_CFD",
    "SU2_DEF",
    "SU2_DOT",
    "SU2_GEO",
    "SU2_SOL",
    "UnitTests",
)
ROOT = os.path.abspath(".")


def is_su2(path):
    """True for normalized paths in SU2's own sources (not externals/ or subprojects/)."""
    return any(path.startswith(os.path.join(ROOT, d) + os.sep) for d in SU2_DIRS)


def unquote(value):
    value = value.strip()
    if value.startswith("'") and value.endswith("'"):
        return value[1:-1].replace("''", "'")
    if value.startswith('"') and value.endswith('"'):
        return json.loads(value)
    return value


def parse_export(path):
    """Minimal parser for the YAML written by clang-tidy --export-fixes."""
    diags = []
    diag = repl = None
    with open(path) as f:
        for line in f:
            key, _, value = line.strip().lstrip("- ").partition(":")
            if key == "DiagnosticName":
                diag = {"check": unquote(value), "replacements": []}
                diags.append(diag)
                repl = None
            elif diag is None:
                continue
            elif key == "Message" and "message" not in diag:
                diag["message"] = unquote(value)
            elif key == "FilePath" and repl is None and "file" not in diag:
                diag["file"] = unquote(value)
            elif key == "FileOffset" and "offset" not in diag:
                diag["offset"] = int(value)
            elif key == "Message":
                repl = None  # start of a note
            elif key == "Replacements":
                in_notes = diag.get("in_notes", False)
                repl = None if value.strip() == "[]" or in_notes else {}
            elif key == "FilePath" and repl is not None:
                repl = {"file": unquote(value)}
                diag["replacements"].append(repl)
            elif key == "Offset" and repl is not None:
                repl["offset"] = int(value)
            elif key == "Length" and repl is not None:
                repl["length"] = int(value)
            elif key == "ReplacementText" and repl is not None:
                repl["text"] = unquote(value)
            elif key == "BuildDirectory":
                diag["dir"] = unquote(value)
            elif key == "Notes":
                diag["in_notes"] = True
                repl = None
            elif key == "Ranges":
                repl = None
    return diags


def run_one(args, source):
    with tempfile.NamedTemporaryFile(suffix=".yaml", delete=False) as tmp:
        export = tmp.name
    cmd = [
        args.clang_tidy,
        "-p",
        args.p,
        "--quiet",
        f"--checks={args.checks}",
        f"--export-fixes={export}",
        source,
    ]
    cmd += [f"--extra-arg={a}" for a in args.extra_arg]
    proc = subprocess.run(
        cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True
    )
    errors = [l for l in proc.stderr.splitlines() if "error:" in l]
    diags = parse_export(export) if os.path.exists(export) else []
    os.remove(export)
    return source, diags, errors


def line_of(path, offset, cache={}):
    if path not in cache:
        with open(path, "rb") as f:
            data = f.read()
        cache[path] = [m.start() for m in re.finditer(b"\n", data)]
    import bisect

    return bisect.bisect_left(cache[path], offset) + 1


def write_fixes(diagnostics, path):
    """Writes the replacements of the diagnostics in the format of clang-apply-replacements."""
    with open(path, "w") as f:
        f.write("---\nMainSourceFile: ''\nDiagnostics:\n")
        for d in diagnostics:
            if not d["replacements"]:
                continue
            f.write(f"  - DiagnosticName: {d['check']}\n    DiagnosticMessage:\n")
            f.write(f"      Message: {json.dumps(d['message'])}\n")
            f.write(
                f"      FilePath: {json.dumps(d['file'])}\n      FileOffset: {d['offset']}\n"
            )
            f.write("      Replacements:\n")
            for rpath, offset, length, text in d["replacements"]:
                f.write(
                    f"        - FilePath: {json.dumps(rpath)}\n          Offset: {offset}\n"
                )
                f.write(
                    f"          Length: {length}\n          ReplacementText: {json.dumps(text)}\n"
                )
        f.write("...\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-p", required=True, help="Build directory with compile_commands.json."
    )
    parser.add_argument("--checks", required=True)
    parser.add_argument("--extra-arg", action="append", default=[])
    parser.add_argument("--out", required=True, help="Output prefix.")
    parser.add_argument(
        "--fixes", action="store_true", help="Also write the merged fixes as YAML."
    )
    parser.add_argument(
        "--regex",
        default=r"\.(cpp|cc|cxx)$",
        help="Only process sources matching this.",
    )
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--clang-tidy", default="clang-tidy-14")
    args = parser.parse_args()

    with open(os.path.join(args.p, "compile_commands.json")) as f:
        database = json.load(f)
    sources = sorted(
        {os.path.normpath(os.path.join(e["directory"], e["file"])) for e in database}
    )
    sources = [s for s in sources if re.search(args.regex, s)]

    merged = {}
    failed = {}
    with ThreadPoolExecutor(args.j) as pool:
        futures = [pool.submit(run_one, args, s) for s in sources]
        for i, future in enumerate(as_completed(futures)):
            source, diags, errors = future.result()
            if errors:
                failed[source] = errors[:5]
            for d in diags:
                base = d.get("dir", args.p)
                path = (
                    os.path.normpath(os.path.join(base, d["file"]))
                    if d.get("file")
                    else ""
                )
                # HeaderFilterRegex sees unnormalized paths (SU2_CFD/include/../../subprojects/...).
                if path and not is_su2(path):
                    continue
                key = (d["check"], d.get("message", ""), path, d.get("offset", -1))
                repls = merged.setdefault(key, set())
                for r in d["replacements"]:
                    if "offset" not in r or "length" not in r:
                        continue
                    rpath = os.path.normpath(os.path.join(base, r["file"]))
                    if is_su2(rpath):
                        repls.add((rpath, r["offset"], r["length"], r.get("text", "")))
            print(
                f"[{i + 1}/{len(sources)}] {os.path.relpath(source)}",
                file=sys.stderr,
                flush=True,
            )

    result = []
    for (check, message, path, offset), repls in sorted(merged.items()):
        line = line_of(path, offset) if path and offset >= 0 else 0
        result.append(
            {
                "check": check,
                "message": message,
                "file": path,
                "offset": offset,
                "line": line,
                "replacements": sorted(repls),
            }
        )
    with open(args.out + ".json", "w") as f:
        json.dump({"diagnostics": result, "failed": failed}, f, indent=0)

    if args.fixes:
        write_fixes(result, args.out + ".yaml")

    print(
        f"{len(result)} diagnostics, {len(failed)} sources with errors.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
