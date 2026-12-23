"""Helper functions for printing."""

import re


def comment(string):
    """Comment a string."""
    return f"""// {string}"""


def writer(fstream, string=""):
    """Write string to file followed by newline."""
    fstream.write(string)
    fstream.write("\n")


# Tables of fitted coefficients are named FIT_TABLE: check_mechanisms tolerates
# last-digit differences in them, which come from numpy/LAPACK rounding
FIT_TABLE = "fit"


def table(fstream, ctype, name, literals, row_comments=None):
    """Write a static constexpr table of literals the caller formatted.

    static: the table is not rebuilt at each call (device code included). With
    row_comments, the literals are split into one row per comment, each row on
    its own line, ending in its comment.
    """
    head = f"static constexpr {ctype} {name}[{len(literals)}] = {{"
    if row_comments is None:
        writer(fstream, head + ", ".join(literals) + "};")
        return
    writer(fstream, head)
    n = len(literals) // len(row_comments)
    for i, row_comment in enumerate(row_comments):
        writer(
            fstream,
            ", ".join(literals[i * n : (i + 1) * n]) + "," + comment(row_comment),
        )
    writer(fstream, "};")


def copy_loop(fstream, n, assignments):
    """Write a loop over i < n of the given assignments."""
    writer(fstream, f"for (int i = 0; i < {n}; ++i) {{")
    for assignment in assignments:
        writer(fstream, assignment)
    writer(fstream, "}")


# The qualifiers of the generated functions: inline, or SHARED, compiled once
# in GPU builds with relocatable device code (Source/SharedFunctions.H).
# share_bodies guards the bodies of the SHARED ones.
INLINE = "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE"
SHARED = "PELE_SHARED_HOST_DEVICE"

# What brackets are matched over: comments, literals (skipped) and brackets
_TOKENS = re.compile(
    r"//[^\n]*|/\*.*?\*/|\"(?:\\.|[^\"\\\n])*\"|'(?:\\.|[^'\\\n])*'|[{}()]",
    re.DOTALL,
)
_CLOSING = {"(": ")", "{": "}"}
_MARKED = re.compile(rf"^{SHARED}\b", re.MULTILINE)
_BODY = re.compile(r"\s*\{")


def _match(text, i):
    """Return the index of the bracket closing the one at i."""
    opening = text[i]
    closing = _CLOSING[opening]
    depth = 0
    for tok in _TOKENS.finditer(text, i):
        if tok[0] == opening:
            depth += 1
        elif tok[0] == closing:
            depth -= 1
            if depth == 0:
                return tok.start()
    raise ValueError(f"unmatched {opening} at {i}")


def share_bodies(text):
    """Give each function marked SHARED its body only #if PELE_SHARED_BODY.

    Elsewhere the function is only declared: its callers call the copy that
    SharedFunctions.cpp compiles. The qualifier begins its line, where the
    writers put it.
    """
    out = []
    start = 0
    while (m := _MARKED.search(text, start)) is not None:
        p = _match(text, text.index("(", m.start()))
        body = _BODY.match(text, p + 1)
        assert body, f"{SHARED} without a body: {text[m.start() : p + 1]}"
        b = body.end() - 1
        e = _match(text, b)
        out.append(text[start : p + 1])
        out.append(f"\n#if PELE_SHARED_BODY\n{text[b : e + 1]}\n#else\n;\n#endif\n")
        start = e + 1
    out.append(text[start:])
    return "".join(out)
