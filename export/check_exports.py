#!/usr/bin/env python3
"""Check that a shared library exports only HOMPACK symbols (Linux and macOS)."""

import platform
import subprocess
import sys

# C API, then Fortran module procedures as mangled by gfortran and flang. The Mach-O
# prefix adds one underscore.
PREFIXES = ("hompack_", "__hompack_", "_QMhompack", "_hompack_", "___hompack_", "__QMhompack")
# Linker-generated symbols that are not part of the library's own code
IGNORED = {"_init", "_fini", "_edata", "_end", "__bss_start", "_bss_start"}


def main(library: str) -> int:
    if platform.system() == "Darwin":
        command = ["nm", "-gU", library]
    else:
        command = ["nm", "-D", "--defined-only", library]
    output = subprocess.run(command, capture_output=True, text=True, check=True).stdout

    names = [line.split()[-1] for line in output.splitlines() if line.strip()]
    leaked = [n for n in names if not n.startswith(PREFIXES) and n not in IGNORED]
    if not any(n.startswith(PREFIXES) for n in names):
        print(f"{library} exports no HOMPACK symbols at all")
        return 1
    if leaked:
        print(f"{library} exports {len(leaked)} unexpected symbols:")
        for n in sorted(leaked):
            print("  " + n)
        return 1
    print(f"{library} exports {len(names)} symbols, all HOMPACK's")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
