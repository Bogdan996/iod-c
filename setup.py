"""Build script for the ``iod-c`` Python package.

The wheel/sdist must contain the compiled C library.  setuptools' automatic
compiler detection picks MSVC on Windows even when only GNU cc/gcc is present,
so instead we invoke the C compiler directly (gcc / cc / clang / cl) and drop
the resulting shared library next to the Python sources inside ``build_lib``.
"""
from __future__ import annotations

import os
import shlex
import shutil
import sys

from setuptools import setup
from setuptools.command.build_py import build_py
from setuptools.command.bdist_wheel import bdist_wheel as _bdist_wheel
from setuptools.command.install import install as _install

HERE = os.path.abspath(os.path.dirname(__file__))
SRC_DIR = os.path.join(HERE, "src")
INC_DIR = os.path.join(HERE, "include")
PKG = "iodc"


def _c_sources():
    return sorted(
        os.path.join(SRC_DIR, f)
        for f in os.listdir(SRC_DIR)
        if f.endswith(".c")
    )


def _find_compiler():
    """Return the compiler command prefix, or raise a helpful error."""
    if sys.platform == "win32":
        for name in ("gcc", "cc", "clang"):
            if shutil.which(name):
                return [name]
        if shutil.which("cl"):
            return ["cl"]
        raise RuntimeError(
            "iodc: no C compiler found. Install gcc/clang (or MSVC cl) and "
            "ensure it is on PATH."
        )
    cc = os.environ.get("CC")
    if cc:
        return [cc]
    for name in ("cc", "gcc", "clang"):
        if shutil.which(name):
            return [name]
    raise RuntimeError("iodc: no C compiler found (need cc/gcc/clang on PATH).")


def _shared_lib_name():
    """Fixed library name, no per-version ABI tag.

    The C library is plain C (no Python headers, no PyInit) and is loaded
    at runtime via ctypes, so it is independent of the CPython version —
    ``_native.py`` looks for exactly these names.  A fixed name also keeps
    cibuildwheel builds clean: several CPython versions are built
    sequentially in one container sharing the same ``build/lib`` directory,
    and version-tagged names (``_iodc.cpython-312-...so``) would pile up
    there and leak into every subsequent wheel.
    """
    if sys.platform == "win32":
        return "_iodc.dll"
    if sys.platform == "darwin":
        return "_iodc.dylib"
    return "_iodc.so"


class BuildPyWithNative(build_py):
    """Copy the Python package, then compile the C library beside it."""

    def run(self):
        super().run()
        self._compile_native()

    def _compile_native(self):
        compiler = _find_compiler()
        out = os.path.join(self.build_lib, PKG, _shared_lib_name())
        os.makedirs(os.path.dirname(out), exist_ok=True)
        sources = _c_sources()

        if compiler[0] == "cl":  # MSVC
            cmd = compiler + ["/O2", "/LD", "/I" + INC_DIR] + sources + ["/Fe:" + out]
        else:  # gcc / clang / cc
            cmd = compiler + ["-O2", "-std=c99", "-Wall"]
            if sys.platform != "win32":
                cmd.append("-fPIC")
            cmd += ["-I", INC_DIR] + sources + ["-shared", "-o", out]
            if sys.platform == "darwin":
                # Honor cross-compilation flags: cibuildwheel sets ARCHFLAGS
                # (e.g. "-arch x86_64") when building an Intel wheel on an
                # arm64 runner. Without this the dylib would come out in the
                # host architecture and delocate would reject the wheel.
                archflags = os.environ.get("ARCHFLAGS", "")
                if archflags:
                    cmd += shlex.split(archflags)
            if sys.platform != "win32":
                cmd.append("-lm")

        self.announce("compiling iod-c shared library -> %s" % out, level=3)
        # spawn() logs the command and aborts the build on failure
        self.spawn(cmd)


class BdistWheelPlatform(_bdist_wheel):
    """Force a platform-specific wheel tag.

    The compiled C library is built by :class:`BuildPyWithNative` (not by
    ``build_ext``), so setuptools would otherwise see no extension modules and
    tag the wheel ``py3-none-any`` even though it carries a platform binary.
    Marking the root as non-pure yields the correct ``cpXY-<abi>-<platform>``
    tag and installs the package into the platform site-packages.
    """

    def finalize_options(self):
        super().finalize_options()
        self.root_is_pure = False


class InstallPlatlib(_install):
    """Install the package into *platlib* (the wheel root).

    The stock ``install`` command picks ``install_platlib`` only when the
    distribution has extension modules.  We compile the C library in
    :class:`BuildPyWithNative` instead (so ``has_ext_modules()`` is False),
    which would otherwise drop the package under ``<name>.data/purelib`` even
    though :class:`BdistWheelPlatform` already tagged the wheel platform
    specific.  Forcing platlib keeps the tag and the on-disk layout consistent.
    """

    def finalize_options(self):
        super().finalize_options()
        if self.install_platlib:
            self.install_lib = self.install_platlib


setup(
    cmdclass={
        "build_py": BuildPyWithNative,
        "bdist_wheel": BdistWheelPlatform,
        "install": InstallPlatlib,
    },
)