#!/usr/bin/env python3
"""Merge the compile databases of several meson build directories into one for clang-tidy.

Each source file then appears once per configuration (normal/AD/DD, MPI/serial, ...), and clang-tidy
analyzes all of them, so code in every #ifdef branch is seen. MPI compiler wrappers are replaced by
the plain compiler plus the MPI include path, and a directory with omp.h is added because clang does
not ship one.

Usage: make_compile_db.py OUT_DIR BUILD_DIR [BUILD_DIR ...]
"""

import json
import os
import shlex
import shutil
import subprocess
import sys

SU2_DIRS = (
    "Common",
    "SU2_CFD",
    "SU2_DEF",
    "SU2_DOT",
    "SU2_GEO",
    "SU2_SOL",
    "UnitTests",
)


def mpi_include_flags(wrapper):
    """Returns the -I flags of an MPI compiler wrapper."""
    args = subprocess.run(
        [wrapper, "-show"], capture_output=True, text=True, check=True
    ).stdout.split()
    return [a for a in args if a.startswith("-I")]


def main():
    out_dir = os.path.abspath(sys.argv[1])
    os.makedirs(out_dir, exist_ok=True)

    # clang has no omp.h of its own, use gcc's.
    shim_dir = os.path.join(out_dir, "include_shim")
    os.makedirs(shim_dir, exist_ok=True)
    gcc_inc = subprocess.run(
        ["gcc", "-print-file-name=include"], capture_output=True, text=True
    ).stdout.strip()
    shutil.copy(os.path.join(gcc_inc, "omp.h"), shim_dir)

    entries = []
    wrapper_flags = {}
    for build_dir in sys.argv[2:]:
        with open(os.path.join(build_dir, "compile_commands.json")) as f:
            database = json.load(f)
        for entry in database:
            path = os.path.normpath(os.path.join(entry["directory"], entry["file"]))
            if not any(f"/{d}/" in path for d in SU2_DIRS):
                continue
            args = shlex.split(entry["command"])
            compiler = args[0]
            if compiler.startswith("mpic"):
                if compiler not in wrapper_flags:
                    wrapper_flags[compiler] = mpi_include_flags(compiler)
                args = (
                    ["clang++" if "cxx" in compiler else "clang"]
                    + wrapper_flags[compiler]
                    + args[1:]
                )
            # clang reports OpenMP 5.0, which would select the OMPT backend of OpDiLib (needs omp-tools.h).
            args[1:1] = ["-isystem" + shim_dir, "-DFORCE_OPDI_MACRO_BACKEND"]
            entry["command"] = shlex.join(args)
            entries.append(entry)

    with open(os.path.join(out_dir, "compile_commands.json"), "w") as f:
        json.dump(entries, f, indent=1)
    print(f"Wrote {len(entries)} entries to {out_dir}/compile_commands.json")


if __name__ == "__main__":
    main()
