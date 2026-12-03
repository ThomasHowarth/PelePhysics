#!/usr/bin/env python3
"""Keep only some precisions in MAGMA's library sources.

usage: magma_precisions.py <magma source dir> <precisions, e.g. s,d>

Pele uses MAGMA only through SUNDIALS' MagmaDense matrix and linear solver,
in the precision of amrex::Real, so the complex (c, z) sources need not be
built. This removes the sources of the other precisions from the libmagma_all
list of CMake.src.cuda and CMake.src.hip. The precision of a source comes
from MAGMA's code generation markers (@precisions, @generated); the few
unmarked per-precision files are recognised by name, and any other file is
kept. Mixed-precision sources (ds, zc) are kept only if both precisions are.
"""

import os
import re
import sys

UNMARKED = re.compile(
    r"(?:magmablas(?:_hip)?/|control/magma(?:blas)?_)([sdcz])"
    r"(?:gemm|gemv|herk|syrk|f77|fortran)"
)
GENERATED = re.compile(
    r"@generated\s+(?:from\s+\S+\s+)?(?:normal|mixed)\s+\w+\s*->\s*(\w+)"
)
PRECISIONS = re.compile(r"@precisions\s+(?:normal|mixed)\s+(\w+)\s*->")


def precision(root, source):
    """Return the precision letters of a source, or None if it has none."""
    with open(os.path.join(root, source), errors="replace") as f:
        head = f.read(4000)
    for marker in (GENERATED, PRECISIONS):
        m = marker.search(head)
        if m:
            return m.group(1)
    m = UNMARKED.search(source)
    return m.group(1) if m else None


def filter_list(root, cmake_file, keep):
    """Remove the other precisions from libmagma_all in cmake_file."""
    path = os.path.join(root, cmake_file)
    with open(path) as f:
        lines = f.read().split("\n")
    start = lines.index("set( libmagma_all")
    end = lines.index(")", start)
    kept = []
    for source in lines[start + 1 : end]:
        p = precision(root, source)
        if p is None or set(p) <= keep:
            kept.append(source)
    print(f"{cmake_file}: keeping {len(kept)} of {end - start - 1} sources")
    lines[start + 1 : end] = kept
    with open(path, "w") as f:
        f.write("\n".join(lines))


def main():
    root, keep = sys.argv[1], set(sys.argv[2].split(","))
    for cmake_file in ("CMake.src.cuda", "CMake.src.hip"):
        filter_list(root, cmake_file, keep)


if __name__ == "__main__":
    main()
