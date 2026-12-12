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
# Compiler runtime (libgcc) linked into the library on macOS: emulated TLS and nested-function
# trampolines. They are not BLAS or LAPACK routines and cannot replace any.
IGNORED_PREFIXES = ("___emutls_", "___gcc_")


def main(library: str) -> int:
    if platform.system() == "Darwin":
        command = ["nm", "-gU", library]
    else:
        command = ["nm", "-D", "--defined-only", library]
    print("Running:", " ".join(command))
    try:
        run = subprocess.run(command, capture_output=True, text=True)
    except OSError as error:
        print(f"Cannot run nm: {error}")
        return 1
    if run.returncode != 0:
        print(f"nm failed with exit status {run.returncode}:\n{run.stderr}{run.stdout}")
        return 1

    names = [line.split()[-1] for line in run.stdout.splitlines() if line.strip()]
    print(f"nm listed {len(names)} symbols; the first ones are:")
    for line in run.stdout.splitlines()[:10]:
        print("  " + line)
    leaked = [n for n in names if not n.startswith(PREFIXES + IGNORED_PREFIXES) and n not in IGNORED]
    if not any(n.startswith(PREFIXES) for n in names):
        print(f"{library} exports no HOMPACK symbols at all")
        return 1
    if leaked:
        print(f"{library} exports {len(leaked)} unexpected symbols:")
        for n in sorted(leaked):
            print("  " + n)
        return 1
    print(f"{library} exports {len(names)} symbols, none of them from BLAS or LAPACK")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
