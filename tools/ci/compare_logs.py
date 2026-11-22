#!/usr/bin/env python3
"""compare_logs.py OLD_LOG NEW_LOG [TEST...]: compares two log.txt of run.sh (the same suite, two builds).

Prints the tests that fail only in NEW (new) or only in OLD (fixed), and every test whose computed values
differ, with the largest difference. A test without computed values in one of the logs (it crashed, or
compares files) is reported as such, never as identical. With TEST names, only those are compared.
"""
import re
import sys


def parse(path):
    """Returns {test: computed values} and the set of failed tests of a log."""
    values, failed, tag = {}, set(), None
    for line in open(path, errors="replace"):
        m = re.match(r"=+ Start Test: (\S+)", line)
        if m:
            tag = m[1]
            values.setdefault(tag, None)
        m = re.match(r"sim_vals \(computed\): (.*)", line)
        if m and tag:
            values[tag] = [float(v) for v in m[1].split(",") if v.strip()] or None
        m = re.match(r"\* FAILED - (\S+)", line)
        if m:
            failed.add(m[1])
    return values, failed


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    (old, old_failed), (new, new_failed) = parse(sys.argv[1]), parse(sys.argv[2])
    only = sys.argv[3:]
    if not only:
        print("new failures:", " ".join(sorted(new_failed - old_failed)) or "none")
        print("fixed:", " ".join(sorted(old_failed - new_failed)) or "none")
    for test in only or sorted(set(old) | set(new)):
        a, b = old.get(test), new.get(test)
        if test not in old or test not in new:
            print(f"{test}: only in {'new' if test in new else 'old'} log")
        elif a is None or b is None:
            if a is not None or b is not None or only:
                print(
                    f"{test}: no computed values in {'old' if a is None else 'new'} log"
                )
        elif len(a) != len(b) or a != b:
            diff = max((abs(x - y) for x, y in zip(a, b)), default=float("nan"))
            state = "FAILS" if test in new_failed else "passes"
            print(f"{test}: max difference {diff:.3g} ({state} in new)")
            print("  old", a)
            print("  new", b)


if __name__ == "__main__":
    main()
