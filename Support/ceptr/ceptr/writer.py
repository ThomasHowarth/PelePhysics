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


# The qualifier of the functions compiled once, in mechanism.cpp, in GPU
# builds with relocatable device code (Source/SharedFunctions.H): the large
# ones, whose callers are elsewhere. Elsewhere, and where SharedFunctions.H is
# not found, it is AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE, as for the other
# functions. Their bodies are compiled only where PELE_MECH_BODY (share_bodies).
SHARED = "PELE_MECH_SHARED"


def _skip(text, i):
    """Return the index past a comment or literal starting at i, or i."""
    if text.startswith("//", i):
        j = text.find("\n", i)
        return len(text) if j < 0 else j
    if text.startswith("/*", i):
        return text.index("*/", i) + 2
    if text[i] in "\"'":
        j = i + 1
        while text[j] != text[i]:
            j += 2 if text[j] == "\\" else 1
        return j + 1
    return i


def _match(text, i, opening, closing):
    """Return the index of the bracket closing the one at i."""
    assert text[i] == opening
    depth = 0
    while True:
        j = _skip(text, i)
        if j != i:
            i = j
            continue
        if text[i] == opening:
            depth += 1
        elif text[i] == closing:
            depth -= 1
            if depth == 0:
                return i
        i += 1


def share_bodies(text):
    """Give each function marked SHARED its body only where PELE_MECH_BODY.

    Elsewhere the function is only declared: its callers call the copy that
    mechanism.cpp compiles.
    """
    out = []
    start = 0
    # the qualifier begins its line, where the functions' writers put it
    marked = re.compile(rf"^{SHARED}\b", re.MULTILINE)
    while (m := marked.search(text, start)) is not None:
        i = m.start()
        # the parameter list, then the body
        p = _match(text, text.index("(", i), "(", ")")
        b = p + 1
        while text[b].isspace():
            b += 1
        assert text[b] == "{", f"{SHARED} function without a body: {text[i:b]}"
        e = _match(text, b, "{", "}")
        out.append(text[start:b])
        out.append(f"\n#if PELE_MECH_BODY\n{text[b : e + 1]}\n#else\n;\n#endif\n")
        start = e + 1
    out.append(text[start:])
    return "".join(out)
