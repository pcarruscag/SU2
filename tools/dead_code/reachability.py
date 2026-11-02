#!/usr/bin/env python3
"""Find unused declarations from the reference graphs of several builds (see references.py).

In each build, a declaration is live if it is reachable from the roots: main, the public methods that
SWIG exposes to Python, global variables (their constructors may have side effects), overrides of
methods of external libraries, and code outside functions. A reference from a live declaration makes
the referenced one live; calling a virtual method makes its overrides live; a class makes its
constructors, destructor and operators live; names that cannot be resolved in templates make every
declaration with that name live.

The builds are then combined, matching declarations by source location, and each declaration that is
not live everywhere it is compiled is classified as:
  dead         not used in any build, nor by code that no build compiles (inactive #ifdef branches);
  inactive     only named in code that no build compiles (inactive #ifdef branches, CUDA sources),
               see the "inactive uses" column;
  tests        used only by the unit tests;
  conditional  used (outside the unit tests) only in some of the builds that compile it: it should be
               moved into the #ifdef of those builds rather than removed;
  python       used only from Python (through the SWIG wrapper).
A member of a class with the same classification is not listed separately.

If linker results are given (gc_sections.py), the "linker" column says whether the linker also
found the function unreachable ("dead"), kept some function of that name ("live", overloads and
template instances are not told apart), or did not see it (inlined everywhere or not compiled to a
separate function).

Usage: reachability.py OUT_DIR REFS.json.gz [REFS.json.gz ...] [--gc GC.json.gz ...]
"""

import argparse
import gzip
import json
import os
import re
from collections import defaultdict, deque

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
IDENTIFIER = re.compile(r"\b[A-Za-z_]\w*\b")
CATEGORIES = ("dead", "inactive", "tests", "python", "conditional")


def config_name(path):
    return os.path.basename(path).split(".")[0]


def reachable(data, tests, python):
    """The USRs reachable from the roots of one build."""
    nodes = data["nodes"]
    edges, names = defaultdict(set), defaultdict(set)
    sources = [("edges", "by_name", "roots")]
    if tests:
        sources.append(("test_edges", "test_by_name", "test_roots"))
    roots = set()
    for e, n, r in sources:
        for user, target in data[e]:
            edges[user].add(target)
        for user, name in data[n]:
            names[user].add(name)
        roots.update(
            r
            for r in data[r]
            if python or "python" not in nodes.get(r, {}).get("flags", ())
        )
    for base, derived in data["overrides"]:
        edges[base].add(derived)
    by_name = defaultdict(set)
    for usr, node in nodes.items():
        by_name[node["name"]].add(usr)
        # References by location ("@file:line:column") use every declaration at that location.
        for loc in node["locs"]:
            edges["@" + ":".join(map(str, loc))].add(usr)

    live = set()
    queue = deque(roots | edges[""] | {u for name in names[""] for u in by_name[name]})
    while queue:
        usr = queue.popleft()
        if usr in live:
            continue
        live.add(usr)
        queue.extend(edges[usr] - live)
        for name in names[usr]:
            queue.extend(by_name[name] - live)
    return live


class Groups:
    """Union-find of declarations by source location, across builds."""

    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, locs):
        keys = [":".join(map(str, loc)) for loc in locs]
        first = self.find(keys[0])
        for k in keys[1:]:
            self.parent[self.find(k)] = first
        return first


def strip_templates(name):
    """Qualified name without template arguments, to match the linker's symbols."""
    out, depth = [], 0
    for ch in name:
        if ch == "<":
            depth += 1
        elif ch == ">":
            depth = max(depth - 1, 0)
        elif depth == 0:
            out.append(ch)
    return "".join(out)


def inactive_uses(datas):
    """{identifier: ["file:line", ...]} in lines that no build compiles."""
    lines = {}
    for data in datas:
        for path in data["files"]:
            current = set(data["inactive"].get(path, ()))
            lines[path] = current if path not in lines else lines[path] & current
    # CUDA sources are not compiled by any build of the CI matrix.
    for d in ("Common", "SU2_CFD"):
        for dirpath, _, files in os.walk(os.path.join(ROOT, d)):
            for name in files:
                if name.endswith((".cu", ".cuh")):
                    path = os.path.relpath(os.path.join(dirpath, name), ROOT)
                    with open(os.path.join(ROOT, path), errors="replace") as f:
                        lines[path] = set(range(1, f.read().count("\n") + 2))
    uses = defaultdict(list)
    for path, numbers in lines.items():
        if not numbers:
            continue
        with open(os.path.join(ROOT, path), errors="replace") as f:
            text = f.read().split("\n")
        for n in sorted(numbers):
            line = text[n - 1].split("//")[0]
            for name in set(IDENTIFIER.findall(line)):
                uses[name].append(f"{path}:{n}")
    return uses, lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("out_dir")
    parser.add_argument("refs", nargs="+")
    parser.add_argument("--gc", nargs="*", default=[])
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    configs = [config_name(p) for p in args.refs]
    groups = Groups()
    info = {}  # group -> node info
    status = defaultdict(
        lambda: defaultdict(dict)
    )  # group -> config -> variant -> live
    datas = []
    for path, config in zip(args.refs, configs):
        print(f"Reading {path}", flush=True)
        with gzip.open(path, "rt") as f:
            data = json.load(f)
        datas.append({k: data[k] for k in ("files", "inactive")})
        live = {
            "all": reachable(data, tests=True, python=True),
            "no_tests": reachable(data, tests=False, python=True),
            "no_python": reachable(data, tests=True, python=False),
        }
        usr_group = {}
        for usr, node in data["nodes"].items():
            if not node["locs"]:
                continue
            g = usr_group[usr] = groups.union(node["locs"])
            info.setdefault((config, usr), node)
            for variant, usrs in live.items():
                status[g][config][variant] = (
                    status[g][config].get(variant, False) or usr in usrs
                )
        for usr, node in data["nodes"].items():
            if node["parent"] in usr_group:
                node["parent_group"] = usr_group[node["parent"]]
        if data["errors"]:
            print(
                f"  {len(data['errors'])} translation units with errors, see errors.txt"
            )
            with open(os.path.join(args.out_dir, "errors.txt"), "a") as f:
                for file, errors in data["errors"].items():
                    f.write(f"[{config}] {file}\n  " + "\n  ".join(errors) + "\n")
        del data

    # Re-key the node info by the final groups (unions in later builds may have merged groups).
    nodes = {}
    for (config, usr), node in info.items():
        g = groups.find(":".join(map(str, node["locs"][0])))
        known = nodes.setdefault(g, dict(node, locs=list(node["locs"])))
        for loc in node["locs"]:
            if loc not in known["locs"]:
                known["locs"].append(loc)
    merged = defaultdict(dict)
    for g, per_config in status.items():
        root = groups.find(g)
        for config, variants in per_config.items():
            target = merged[root].setdefault(config, dict.fromkeys(variants, False))
            for variant, value in variants.items():
                target[variant] = target[variant] or value

    uses, inactive_lines = inactive_uses(datas)
    gc = load_gc(args.gc)

    rows = []
    category_of = {}
    for g, per_config in merged.items():
        node = nodes[g]
        if all(loc[0].startswith("UnitTests/") for loc in node["locs"]):
            continue
        if node["kind"] == "DESTRUCTOR":
            continue
        present = sorted(per_config)
        # Not all builds have unit tests, so "conditional" only counts the uses outside the tests.
        live_in = [c for c in present if per_config[c]["no_tests"]]
        if not any(per_config[c]["all"] for c in present):
            category = "inactive" if node["name"] in uses else "dead"
        elif not live_in:
            category = "tests"
        elif not any(per_config[c]["no_python"] for c in present):
            category = "python"
        elif len(live_in) < len(present):
            category = "conditional"
        else:
            continue
        category_of[g] = category
        rows.append((g, category, present, live_in))

    # Do not list members of classes with the same classification.
    listed, hidden = [], defaultdict(int)
    for g, category, present, live_in in rows:
        parent = nodes[g].get("parent_group")
        parent = groups.find(parent) if parent else None
        if parent and category_of.get(parent) == category:
            hidden[parent] += 1
        else:
            listed.append((g, category, present, live_in))

    def location(node):
        locs = sorted(
            node["locs"], key=lambda l: (not l[0].endswith((".hpp", ".h", ".inl")), l)
        )
        return f"{locs[0][0]}:{locs[0][1]}"

    out_rows = []
    for g, category, present, live_in in listed:
        node = nodes[g]
        unused_in = [c for c in present if c not in live_in]
        linker = gc_status(gc, node)
        out_rows.append(
            [
                category,
                node["kind"],
                node["qual"],
                location(node),
                ",".join(f for f in node["flags"] if f in ("virtual", "python")),
                str(hidden.get(g, "")),
                ",".join(live_in) if category == "conditional" else "",
                ",".join(unused_in) if category == "conditional" else "",
                linker,
                " ".join(uses.get(node["name"], [])[:5])
                if category == "inactive"
                else "",
            ]
        )
    out_rows.sort(key=lambda r: (CATEGORIES.index(r[0]), r[3]))
    header = [
        "category",
        "kind",
        "name",
        "location",
        "flags",
        "members_hidden",
        "used_in",
        "unused_in",
        "linker",
        "inactive_uses",
    ]
    with open(os.path.join(args.out_dir, "unused.tsv"), "w") as f:
        f.write("\t".join(header) + "\n")
        for r in out_rows:
            f.write("\t".join(r) + "\n")

    # Every location of the dead declarations, including the members of dead classes, for remove.py.
    dead = [
        {
            "name": nodes[g]["qual"],
            "kind": nodes[g]["kind"],
            "locs": sorted(nodes[g]["locs"]),
        }
        for g, category, _, _ in rows
        if category == "dead"
    ]
    with open(os.path.join(args.out_dir, "dead.json"), "w") as f:
        json.dump(dead, f, indent=1)

    # Files that no build compiles.
    compiled = set()
    for d in datas:
        compiled.update(d["files"])
    sources = []
    for d in ("Common", "SU2_CFD", "SU2_DEF", "SU2_DOT", "SU2_GEO", "SU2_SOL"):
        for dirpath, _, files in os.walk(os.path.join(ROOT, d)):
            for name in files:
                if name.endswith((".cpp", ".hpp", ".h", ".inl", ".c")):
                    sources.append(os.path.relpath(os.path.join(dirpath, name), ROOT))
    not_compiled = sorted(set(sources) - compiled)
    with open(os.path.join(args.out_dir, "not_compiled.txt"), "w") as f:
        f.write("\n".join(not_compiled) + "\n")
    with open(os.path.join(args.out_dir, "inactive_lines.txt"), "w") as f:
        for path in sorted(inactive_lines):
            if inactive_lines[path]:
                f.write(f"{path}: {len(inactive_lines[path])} lines\n")

    counts = defaultdict(int)
    for r in out_rows:
        counts[r[0]] += 1
    print(f"Builds: {', '.join(configs)}")
    for c in CATEGORIES:
        print(f"  {c:12s} {counts[c]}")
    print(
        f"  {len(not_compiled)} source files not compiled in any build (not_compiled.txt)"
    )
    print(f"Wrote {args.out_dir}/unused.tsv")


def load_gc(paths):
    """{name without templates/parameters: {"dead": n, "live": n}} over the builds."""
    gc = defaultdict(lambda: {"dead": 0, "live": 0})
    for path in paths:
        with gzip.open(path, "rt") as f:
            data = json.load(f)
        for status in ("dead", "live"):
            for name in data[status]:
                gc[re.sub(r"\[abi:\w+\]", "", name)][status] += 1
    return gc


def gc_status(gc, node):
    if not gc or node["kind"] not in (
        "CXX_METHOD",
        "FUNCTION_DECL",
        "FUNCTION_TEMPLATE",
        "CONSTRUCTOR",
        "VAR_DECL",
    ):
        return ""
    entry = gc.get(strip_templates(node["qual"]))
    if entry is None:
        return "not emitted"
    return "live" if entry["live"] else "dead"


if __name__ == "__main__":
    main()
