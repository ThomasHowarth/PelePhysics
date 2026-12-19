"""Helper functions for printing."""


def comment(string):
    """Comment a string."""
    return f"""// {string}"""


def writer(fstream, string=""):
    """Write string to file followed by newline."""
    fstream.write(string)
    fstream.write("\n")


# The type of T in the functions templated on their value type R (amrex::Real
# or a pack of cells, PackMath.H): one temperature, R deduced from the others
PACK_T = "pele::physics::pack::identity_t<R>"


def cpp_bool(value):
    """Return a C++ bool literal."""
    return "true" if value else "false"


def array_accessor(fstream, name, values, ctype="int"):
    """Write a static accessor of a constant array, name(), host and device.

    The array is static constexpr in the function, so that both host and
    device code read it; an empty one holds a single 0.
    """
    writer(
        fstream,
        f"AMREX_GPU_HOST_DEVICE static const {ctype} * {name}() noexcept {{",
    )
    writer(
        fstream,
        f"static constexpr {ctype} a[{max(len(values), 1)}] ="
        f" {{{', '.join(map(str, values or [0]))}}};",
    )
    writer(fstream, "return a;")
    writer(fstream, "}")
