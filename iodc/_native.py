"""Locate and load the compiled ``iod-c`` shared library.

The wheel bundles a platform-specific shared library (``_iodc.dll`` on
Windows, ``_iodc.so`` on Linux, ``_iodc.dylib`` on macOS) next to this file.
When running from a source checkout the loader also falls back to the
``build/`` directory produced by ``make dll``.
"""
from __future__ import annotations

import ctypes
import os

# Candidate file names: the wheel-bundled name first, then the
# source-checkout build name.
_LIB_NAMES = (
    "_iodc.dll",
    "_iodc.so",
    "_iodc.dylib",
    "libiod.dll",
    "libiod.so",
    "libiod.dylib",
)


def _candidate_paths():
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    paths = [os.path.join(here, name) for name in _LIB_NAMES]
    paths += [os.path.join(root, "build", name) for name in _LIB_NAMES]
    return paths


def load_library() -> ctypes.CDLL:
    """Return a :class:`ctypes.CDLL` for the iod-c shared library."""
    for path in _candidate_paths():
        if os.path.exists(path):
            try:
                return ctypes.CDLL(path)
            except OSError:
                continue
    raise OSError(
        "iodc: compiled iod-c shared library not found. Install a wheel "
        "(`pip install iod-c`) or build it from the repository root with "
        "`make dll` (produces build/libiod.dll|so)."
    )


library = load_library()