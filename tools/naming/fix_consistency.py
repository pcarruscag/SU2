#!/usr/bin/env python3
"""Make the references to parameters/locals of each function use the current name of the declaration
(on the renamed tree).

Several passes rename declarations (val prefix stripped or added, clashes resolved), and references
the compiler does not resolve reliably in a tree that does not compile can be missed. In each function,
a token whose original spelling (git HEAD, by line and token position) is the original name of a
parameter/local of the function, and whose current spelling is a variant of the declaration's current
name (valMarker vs marker, coord vs valCoord), gets the declaration's name. Tokens after . -> :: (members
of other objects, qualified names) are not changed, nor names declared more than once with different
current names.

Usage (from the venv with the clang==14 bindings):
  fix_consistency.py -p build_tidy [-j N] [--apply]
"""

import argparse
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(__file__))
from check_locals import init_worker, parse  # noqa: E402

TOKEN = re.compile(rb"[A-Za-z_]\w*")


def normalize(name):
    return (
        re.sub(r"\d+$", "", re.sub(r"^(val_|val(?=[A-Z])|cap(?=[A-Z]))", "", name))
        .replace("_", "")
        .lower()
    )


DECL_BEFORE = re.compile(rb"([\w>&*\]]|\bauto)\s*$")
DECL_AFTER = re.compile(rb"^\s*[=({;,:\[)]")


def val_scopes(path, start, end, lines_of, changed, report):
    """Rename the uses of locals declared as valX (textually found) within their enclosing block."""
    old, new = lines_of(path)
    # Tokens of the function: (line index, original, current, start, end).
    tokens = []
    for line in range(start, end + 1):
        ta, tb = list(TOKEN.finditer(old[line - 1])), list(
            TOKEN.finditer(new[line - 1])
        )
        if len(ta) == len(tb):
            tokens += [
                (line - 1, a.group().decode(), b.group().decode(), b.start(), b.end())
                for a, b in zip(ta, tb)
            ]
    # Start of the body: parameters are only in scope from there (not in the member initializer list).
    body = None
    for lj in range(start - 1, end):
        col = new[lj].find(b"{")
        if col >= 0:
            body = (lj, col)
            break
    edits = 0
    for k, (li, o, c, s, e) in enumerate(tokens):
        text = new[li]
        if not re.match(r"^val[A-Z]", c) or o == c or normalize(o) != normalize(c):
            continue
        if not (DECL_BEFORE.search(text[:s]) and DECL_AFTER.match(text[e:])):
            continue
        # End of the enclosing block: first unmatched } after the declaration.
        depth, end_line, end_col = 0, None, None
        for lj in range(li, end):
            seg = new[lj][e:] if lj == li else new[lj]
            base = e if lj == li else 0
            for m in re.finditer(rb"[{}]", seg):
                depth += 1 if m.group() == b"{" else -1
                if depth < 0:
                    end_line, end_col = lj, base + m.start()
                    break
            if end_line is not None:
                break
        if end_line is None:
            continue
        scope_start = body if body and (li, s) < body else (li, s)
        for lj, o2, c2, s2, e2 in tokens[k + 1 :]:
            if (lj, s2) > (end_line, end_col):
                break
            if (lj, s2) < scope_start:
                continue
            if o2 != o or c2 == c:
                continue
            line_text = new[lj]
            if line_text[:s2].rstrip().endswith((b".", b"->", b"::")):
                continue
            if new[lj][s2:e2] != c2.encode():
                continue  # already changed on this line, positions are stale
            new[lj] = line_text[:s2] + c.encode() + line_text[e2:]
            # Shift the positions of the following tokens on the same line.
            delta = len(c) - len(c2)
            tokens = [
                (
                    a,
                    b,
                    cc,
                    ss + delta if a == lj and ss > s2 else ss,
                    ee + delta if a == lj and ss > s2 else ee,
                )
                for a, b, cc, ss, ee in tokens
            ]
            edits += 1
            changed.add(path)
            report[(os.path.relpath(path), c2, c)] += 1
    return edits


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-p", required=True)
    parser.add_argument("-j", type=int, default=os.cpu_count())
    parser.add_argument("--regex", default="")
    parser.add_argument("--apply", action="store_true")
    parser.add_argument(
        "--restore-params",
        metavar="RENAMES_JSON",
        help="Give definition parameters whose current name comes from another declaration "
        "(different original name) the regular rename of their own original name.",
    )
    parser.add_argument(
        "--val-scopes",
        action="store_true",
        help="Also find valX declarations textually (libclang misses some auto declarations "
        "in code that does not compile) and rename the local's uses in their block.",
    )
    parser.add_argument(
        "--stray-val",
        metavar="RENAMES_JSON",
        help="Fix valX tokens whose original is not a local of the function: they get the "
        "unique new name of the original (members, globals), else are reported.",
    )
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
            for key, end, decls in out:
                functions[key] = (end, decls)
            print(f"\r[{i + 1}/{len(entries)}]", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)

    news = defaultdict(set)
    if args.stray_val or args.restore_params:
        with open(args.stray_val or args.restore_params) as f:
            for d in json.load(f)["diagnostics"]:
                m = re.match(r"invalid case style for (.+) '(\w+)'", d["message"])
                if m and d["replacements"]:
                    news[m.group(2)].add(d["replacements"][0][3])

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
        starts = [m.start() for m in TOKEN.finditer(new[line - 1])]
        tokens = TOKEN.findall(old[line - 1])
        if col - 1 not in starts or len(tokens) != len(starts):
            return None
        return tokens[starts.index(col - 1)].decode()

    edits = 0
    changed = set()
    report = defaultdict(int)
    for (path, start), (end, decls) in sorted(functions.items()):
        currents = defaultdict(set)
        old, new = lines_of(path)
        body = next(
            (
                (lj, new[lj].find(b"{"))
                for lj in range(start - 1, end)
                if b"{" in new[lj]
            ),
            None,
        )
        for name, dpath, line, col in decls:
            if dpath == path:
                orig = original(path, line, col)
                if not orig:
                    continue
                is_param = body is not None and (line - 1, col - 1) < body
                if (
                    args.restore_params
                    and is_param
                    and normalize(name) != normalize(orig)
                ):
                    own = news.get(orig, {orig})
                    own = {n for n in own if normalize(n) == normalize(orig)} or own
                    if len(own) == 1 and next(iter(own)) != name:
                        restored = next(iter(own))
                        text = new[line - 1]
                        if text[col - 1 : col - 1 + len(name)] == name.encode():
                            new[line - 1] = (
                                text[: col - 1]
                                + restored.encode()
                                + text[col - 1 + len(name) :]
                            )
                            changed.add(path)
                            edits += 1
                            report[(os.path.relpath(path), name, restored)] += 1
                            name = restored
                currents[orig].add(name)
        target = {o: next(iter(c)) for o, c in currents.items() if len(c) == 1}
        old, new = lines_of(path)
        if args.stray_val:
            local_names = {d[0] for d in decls}
            for line in range(start, end + 1):
                ta, tb = list(TOKEN.finditer(old[line - 1])), list(
                    TOKEN.finditer(new[line - 1])
                )
                if len(ta) != len(tb):
                    continue
                text = new[line - 1]
                for a, b in reversed(list(zip(ta, tb))):
                    c, o = b.group().decode(), a.group().decode()
                    if (
                        not re.match(r"^val[A-Z]", c)
                        or c in local_names
                        or o in currents
                    ):
                        continue
                    globals_ = news.get(o, {o})
                    if c in globals_:
                        continue  # the regular rename (ValHeatSource -> valHeatSource)
                    if len(globals_) == 1:
                        g = next(iter(globals_))
                        text = text[: b.start()] + g.encode() + text[b.end() :]
                        edits += 1
                        report[(os.path.relpath(path), c, g)] += 1
                    else:
                        print(
                            f"STRAY {os.path.relpath(path)}:{line}: {c} (originally {o}, renamed to {sorted(globals_)})"
                        )
                if text != new[line - 1]:
                    new[line - 1] = text
                    changed.add(path)
            continue
        if args.val_scopes:
            edits += val_scopes(path, start, end, lines_of, changed, report)
        # Only the body: in the member initializer list a member can have the original name of a parameter.
        body = next(
            (
                (lj, new[lj].find(b"{"))
                for lj in range(start - 1, end)
                if b"{" in new[lj]
            ),
            None,
        )
        if not target or body is None:
            continue
        # Parameters (declared before the body): in the original body their name always meant the parameter.
        params = {
            original(path, l, c)
            for _, dp, l, c in decls
            if dp == path and (l - 1, c - 1) < body
        }
        for line in range(body[0] + 1, end + 1):
            ta, tb = list(TOKEN.finditer(old[line - 1])), list(
                TOKEN.finditer(new[line - 1])
            )
            if len(ta) != len(tb):
                continue
            text = new[line - 1]
            for a, b in reversed(list(zip(ta, tb))):
                o, c = a.group().decode(), b.group().decode()
                t = target.get(o)
                if (
                    not t
                    or c == t
                    or (o not in params and normalize(c) != normalize(t))
                ):
                    continue
                if line - 1 == body[0] and b.start() < body[1]:
                    continue
                before = text[: b.start()].rstrip()
                if before.endswith((b".", b"->", b"::")):
                    continue
                text = text[: b.start()] + t.encode() + text[b.end() :]
                edits += 1
                report[(os.path.relpath(path), c, t)] += 1
            if text != new[line - 1]:
                new[line - 1] = text
                changed.add(path)
    for (path, c, t), n in sorted(report.items())[:60]:
        print(f"{path}: {n}x {c} -> {t}")
    if args.apply:
        for path in changed:
            with open(path, "wb") as f:
                f.write(b"\n".join(lines_of(path)[1]))
    print(f"{edits} tokens" + (" changed." if args.apply else " to change."))


if __name__ == "__main__":
    main()
