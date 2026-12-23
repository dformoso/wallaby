"""Versions of the programs the engine runs, read from the conda environment they were installed into.

Asking each program is slow, and some print the version of their own source rather than of the package: bwa-mem2
2.3 says 2.2.1. The package list is what was installed, so it is what a result was made with.
"""
import sys
from pathlib import Path

PROGRAMS = ("fastp", "bwa", "bwa-mem2", "samtools", "pysam", "polars", "numpy", "numba", "python")


def package_versions(names=PROGRAMS, prefix=None):
    """{name: version} of the conda packages with these names; empty when this is not a conda environment."""
    meta = Path(prefix or sys.prefix) / "conda-meta"
    found = {}
    if meta.is_dir():
        for file in meta.glob("*.json"):
            parts = file.stem.rsplit("-", 2)  # name-version-build, where the name may hold dashes
            if len(parts) == 3 and parts[0] in names:
                found[parts[0]] = parts[1]
    return found
