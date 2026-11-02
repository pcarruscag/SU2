#!/usr/bin/env python3
"""Find the functions and variables that no SU2 executable reaches, with the linker's garbage collection.

The sources are compiled with -ffunction-sections -fdata-sections (each function and variable in its
own section). Then every SU2 executable is relinked with SU2's static libraries whole (otherwise the
objects that nothing uses are not even loaded) and --gc-sections, and the linker lists the sections it
removes. A symbol is dead in a build if some executable removed it and none kept it.

This sees across translation units, but only functions compiled out-of-line: inline functions that
are always inlined, or never used in their translation unit, are not compiled at all ("not emitted"
in the report of reachability.py). Virtual methods are kept by their vtables.

Usage:
  gc_sections.py setup OUT_ROOT [CONFIG ...]   configure the builds of the CI matrix
                                               (.github/workflows/regression.yml) in OUT_ROOT/CONFIG
  gc_sections.py build OUT_ROOT/CONFIG ...     build them
  gc_sections.py analyze BUILD_DIR OUT.json.gz relink and write the dead and live symbols
"""

import argparse
import gzip
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
from collections import defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SU2_DIRS = (
    "Common",
    "SU2_CFD",
    "SU2_DEF",
    "SU2_DOT",
    "SU2_GEO",
    "SU2_SOL",
    "UnitTests",
)
# Options that cannot be built locally, or are irrelevant.
DROP = re.compile(
    r"^(--warnlevel=\d|-Werror|--werror|-Denable-pywrapper=true|-Denable-cantera=true|-Dinstall-mpp=true)$"
)
SECTIONS = "-ffunction-sections -fdata-sections"
REMOVED = re.compile(r"removing unused section '([^']+)' in file '([^']+)'")
# Section names are e.g. .text._Z..., .text.unlikely._Z... (cold paths), .data.rel.ro._Z...
SYMBOL = re.compile(
    r"^\.(?:text|data|bss|rodata|tbss|tdata)(?:\.(?:unlikely|hot|startup|exit|rel\.ro\.local|rel\.ro|rel\.local|rel))?\.(.+)$"
)


def ci_matrix():
    """{config_set: [meson flags]} of the build job of the regression workflow."""
    with open(os.path.join(ROOT, ".github/workflows/regression.yml")) as f:
        text = f.read()
    # From the first matrix to the next job.
    job = re.split(r"\n  [\w-]+:\n", text.split("config_set: [", 1)[1], maxsplit=1)[0]
    matrix = {}
    for name, flags in re.findall(r"- config_set: (\S+)\s+flags: '([^']*)'", job):
        flags = re.sub(r"\$\{\{[^}]*\}\}", "", flags).split()
        matrix[name] = [f for f in flags if not DROP.match(f)]
    return matrix


def setup(out_root, configs):
    matrix = ci_matrix()
    for name in configs or matrix:
        build_dir = os.path.join(out_root, name)
        if os.path.exists(build_dir):
            print(f"{build_dir} exists, skipping")
            continue
        cmd = [
            sys.executable,
            os.path.join(ROOT, "meson.py"),
            "setup",
            build_dir,
            f"-Dc_args={SECTIONS}",
            f"-Dcpp_args={SECTIONS}",
        ] + matrix[name]
        print(shlex.join(cmd), flush=True)
        subprocess.run(cmd, cwd=ROOT, check=True)


def build(build_dirs):
    for build_dir in build_dirs:
        subprocess.run([os.path.join(ROOT, "ninja"), "-C", build_dir], check=True)


def executables(build_dir):
    with open(os.path.join(build_dir, "meson-info", "intro-targets.json")) as f:
        targets = json.load(f)
    out = []
    for t in targets:
        rel = os.path.relpath(t["filename"][0], build_dir)
        if t["type"] == "executable" and rel.split("/")[0] in SU2_DIRS:
            out.append(rel)
    return out


def is_su2_archive(arg):
    return arg.endswith(".a") and arg.split("/")[0] in SU2_DIRS


def relink(build_dir, target, output):
    """Relinks target with garbage collection, returns the removed sections {symbol: [objects]}."""
    commands = (
        subprocess.run(
            [os.path.join(ROOT, "ninja"), "-C", build_dir, "-t", "commands", target],
            capture_output=True,
            text=True,
            check=True,
        )
        .stdout.strip()
        .split("\n")
    )
    args = shlex.split(commands[-1])
    new, seen, skip = [], set(), False
    for a in args:
        if skip:
            new.append(output)
            skip = False
        elif a == "-o":
            new.append(a)
            skip = True
        elif is_su2_archive(a):
            # Whole archives, once (they are already in a --start-group).
            if a not in seen:
                seen.add(a)
                new += ["-Wl,--whole-archive", a, "-Wl,--no-whole-archive"]
        else:
            new.append(a)
    new += [
        "-Wl,--gc-sections",
        "-Wl,--print-gc-sections",
        # Objects that nothing used may have unresolved or duplicate symbols.
        "-Wl,--unresolved-symbols=ignore-all",
        "-Wl,--allow-multiple-definition",
    ]
    proc = subprocess.run(new, cwd=build_dir, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Relinking {target} failed:\n{proc.stderr[-3000:]}")
    removed = defaultdict(list)
    for section, obj in REMOVED.findall(proc.stderr):
        m = SYMBOL.match(section)
        if m is None or ("/" in obj and obj.split("/")[0] not in SU2_DIRS):
            continue
        removed[m.group(1)].append(obj)
    return removed


def defined_symbols(binary):
    out = subprocess.run(
        ["nm", "--defined-only", binary], capture_output=True, text=True, check=True
    ).stdout
    return {line.split()[-1] for line in out.splitlines() if len(line.split()) >= 3}


def demangle(symbols):
    proc = subprocess.run(
        ["c++filt"],
        input="\n".join(symbols),
        capture_output=True,
        text=True,
        check=True,
    )
    return proc.stdout.split("\n")


def base_name(demangled):
    """Qualified name without return type, template arguments and parameters."""
    name = re.sub(r" \[clone [^\]]*\]|\[abi:\w+\]", "", demangled)
    out, depth, i = [], 0, 0
    while i < len(name):
        if name.startswith("operator", i) and depth == 0:
            # operator(), operator<, operator<< ...: keep the operator token.
            m = re.match(
                r"operator(\(\)|\[\]|<<=|>>=|<<|>>|<=|>=|->|[^\w\s(])?", name[i:]
            )
            out.append(m.group(0))
            i += len(m.group(0))
            continue
        ch = name[i]
        if ch == "<":
            depth += 1
        elif ch == ">":
            depth = max(depth - 1, 0)
        elif depth == 0:
            if ch == "(":
                break
            out.append(ch)
        i += 1
    name = "".join(out).strip()
    # Function templates are demangled with their return type first.
    if "operator" in name:
        return name[name.rfind(" ", 0, name.index("operator")) + 1 :]
    return name.split(" ")[-1]


def analyze(build_dir, out_path):
    build_dir = os.path.abspath(build_dir)
    removed_by, kept = defaultdict(set), set()
    with tempfile.TemporaryDirectory() as tmp:
        for target in executables(build_dir):
            output = os.path.join(tmp, os.path.basename(target))
            removed = relink(build_dir, target, output)
            defined = defined_symbols(output)
            print(
                f"{target}: {len(removed)} sections removed, {len(defined)} symbols kept",
                flush=True,
            )
            for symbol, objects in removed.items():
                removed_by[symbol].update(objects)
            kept |= defined
            os.remove(output)
    # Vtables, typeinfo, guard variables etc. are not interesting.
    dead = sorted(
        s for s in removed_by if s not in kept and not s.startswith(("_ZT", "_ZGV"))
    )
    live = sorted(s for s in kept if s.startswith("_Z"))
    result = {"build": os.path.relpath(build_dir, ROOT), "dead": {}, "live": []}
    for symbol, name in zip(dead, demangle(dead)):
        result["dead"].setdefault(base_name(name), []).append(
            {"symbol": name, "objects": sorted(removed_by[symbol])}
        )
    result["live"] = sorted({base_name(n) for n in demangle(live)})
    with gzip.open(out_path, "wt") as f:
        json.dump(result, f, indent=0)
    print(f"{len(result['dead'])} dead names ({len(dead)} symbols). Wrote {out_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("setup")
    p.add_argument("out_root")
    p.add_argument("configs", nargs="*")
    p = sub.add_parser("build")
    p.add_argument("build_dirs", nargs="+")
    p = sub.add_parser("analyze")
    p.add_argument("build_dir")
    p.add_argument("out")
    args = parser.parse_args()
    if args.command == "setup":
        setup(args.out_root, args.configs)
    elif args.command == "build":
        build(args.build_dirs)
    else:
        analyze(args.build_dir, args.out)


if __name__ == "__main__":
    main()
