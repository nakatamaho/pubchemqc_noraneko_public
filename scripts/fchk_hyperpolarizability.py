#!/usr/bin/env python3
"""Read the static first hyperpolarizability from a Gaussian formatted checkpoint file.

The "HyperPolarizability" block holds the 10 unique components of the
static first hyperpolarizability tensor in atomic units. cclib 1.8 does not
parse this block; this helper is intended for the 1.1.0 re-extraction.

Usage:
    python3 fchk_hyperpolarizability.py <file.fchk[.xz]>
"""
import lzma
import sys


def read_hyperpolarizability(path):
    """Return the 10 HyperPolarizability values, or None if the block is absent."""
    opener = lzma.open if path.endswith(".xz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("HyperPolarizability") and line.split()[1] == "R":
                count = int(line.split()[-1])
                values = []
                while len(values) < count:
                    values.extend(float(x) for x in next(fh).split())
                return values[:count]
    return None


if __name__ == "__main__":
    print(read_hyperpolarizability(sys.argv[1]))
