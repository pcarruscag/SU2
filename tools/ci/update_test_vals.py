#!/usr/bin/env python3
"""update_test_vals.py LOG SCRIPT [TEST...]: sets the test_vals of SCRIPT to the values computed in LOG.

LOG is a log.txt of run.sh, SCRIPT the regression script that produced it (e.g. TestCases/vandv.py). By
default the failed tests of LOG are updated; with TEST names, only those (failed or not). Only the x86
test_vals are changed (not test_vals_aarch64). Tests without computed values (crashes, file comparisons)
are listed for manual handling. Check that every change is explained before running this, and update the
data used by run.sh afterwards (make_data.sh), since run.sh reads the scripts from there.
"""
import re
import sys


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    log, script, chosen = sys.argv[1], sys.argv[2], set(sys.argv[3:])
    computed, failed, tag = {}, set(), None
    for line in open(log, errors="replace"):
        m = re.match(r"=+ Start Test: (\S+)", line)
        if m:
            tag = m[1]
        m = re.match(r"sim_vals \(computed\): (.*)", line)
        if m and tag and m[1].strip():
            computed[tag] = [v.strip() for v in m[1].split(",") if v.strip()]
        m = re.match(r"\* FAILED - (\S+)", line)
        if m:
            failed.add(m[1])
    wanted = chosen or failed

    text = open(script).read()
    # The definition of each test, VAR = TestCase('TAG'): its test_vals are the first after it (variable
    # names can be reused by later tests).
    definitions = {}
    for m in re.finditer(
        r"^\s*(\w+)\s*=\s*TestCase\(\s*['\"]([^'\"]+)['\"]", text, re.M
    ):
        definitions.setdefault(m[2], (m[1], m.end()))
    updated, manual = [], []
    for test in sorted(wanted):
        if test not in computed or test not in definitions:
            manual.append(test)
            continue
        var, start = definitions[test]
        m = re.compile(
            rf"^(\s*{re.escape(var)}\.test_vals\s*=\s*)\[[^\]]*\]", re.M
        ).search(text, start)
        nxt = re.compile(r"^\s*\w+\s*=\s*TestCase\(", re.M).search(text, start)
        if not m or (nxt and nxt.start() < m.start()):
            manual.append(test)
            continue
        new = m[1] + "[" + ", ".join(computed[test]) + "]"
        text = text[: m.start()] + new + text[m.end() :]
        shift = len(new) - (m.end() - m.start())
        definitions = {
            t: (v, p + shift if p > m.start() else p)
            for t, (v, p) in definitions.items()
        }
        updated.append(test)
    open(script, "w").write(text)
    print(f"updated: {len(updated)}", " ".join(updated))
    if manual:
        print("manual:", " ".join(manual))


if __name__ == "__main__":
    main()
