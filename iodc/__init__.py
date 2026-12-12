"""iodc — Python bindings for the `iod-c` angles-only IOD library.

Every angles-only Initial Orbit Determination method implemented in C is
exposed as a function taking topocentric azimuth/elevation observations and
ECI observer (station) positions, and returning an :class:`OrbitState` at the
requested epoch.

    >>> import iodc, numpy as np
    >>> obs  = [(t, az_rad, el_rad), ...]     # >= 3 observations
    >>> site = [(x_km, y_km, z_km), ...]      # station ECI, one per obs
    >>> result = iodc.gooding(obs, site)
    >>> if result.ok:
    ...     r, v = np.array(result.position), np.array(result.velocity)

The library is dependency-free at the C level; this wrapper only needs the
standard library.  ``numpy`` is *not* required (inputs/outputs are plain
sequences of numbers), though it inter-operates naturally.
"""
from __future__ import annotations

import ctypes
import math
from dataclasses import dataclass
from typing import List, Tuple

from . import _native

__version__ = "1.0.0"
__all__ = [
    "MU_EARTH", "EARTH_RADIUS", "DEG2RAD", "RAD2DEG", "MAX_SOLUTIONS",
    "Status", "status_string", "IODMethodError", "OrbitState", "Keplerian",
    "OrbitStateError",
    "determine", "methods",
    "to_keplerian",
]

# --------------------------------------------------------------------------- constants
MU_EARTH = 398600.4418          # km^3 / s^2   (IOD_MU_EARTH)
EARTH_RADIUS = 6378.137         # km           (IOD_EARTH_RADIUS)
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
MAX_SOLUTIONS = 8


class Status:
    """Return codes of the C library (``iod_status_t``)."""
    SUCCESS = 0
    ERR_COMPLEX_ROOTS = -1
    ERR_NO_REAL_SOLUTION = -2
    ERR_SINGULAR_MATRIX = -3
    ERR_NEGATIVE_RANGE = -4
    ERR_NEGATIVE_SMA = -5
    ERR_ECCENTRICITY = -6
    ERR_TOO_FEW_OBS = -7
    ERR_SMALL_ARC = -8
    ERR_ITERATIONS = -9
    ERR_TIMEOUT = -10
    ERR_UNKNOWN = -99


_STATUS_TEXT = {
    0: "SUCCESS",
    -1: "ERR_COMPLEX_ROOTS",
    -2: "ERR_NO_REAL_SOLUTION",
    -3: "ERR_SINGULAR_MATRIX",
    -4: "ERR_NEGATIVE_RANGE",
    -5: "ERR_NEGATIVE_SMA",
    -6: "ERR_ECCENTRICITY",
    -7: "ERR_TOO_FEW_OBS",
    -8: "ERR_SMALL_ARC",
    -9: "ERR_ITERATIONS",
    -10: "ERR_TIMEOUT",
    -99: "ERR_UNKNOWN",
}


def status_string(code: int) -> str:
    return _STATUS_TEXT.get(code, "ERR_UNKNOWN(%d)" % code)


class IODMethodError(RuntimeError):
    """Raised by :meth:`OrbitState.raise_for_status` on a non-success code."""

    def __init__(self, message: str, status: int):
        super().__init__(message)
        self.status = status


class OrbitStateError(IODMethodError):
    pass


# --------------------------------------------------------------------------- ctypes structs
class _Vec3(ctypes.Structure):
    _fields_ = [("x", ctypes.c_double),
                ("y", ctypes.c_double),
                ("z", ctypes.c_double)]


class _Azel(ctypes.Structure):
    _fields_ = [("timestamp", ctypes.c_double),
                ("azimuth", ctypes.c_double),
                ("elevation", ctypes.c_double)]


class _OrbitState(ctypes.Structure):
    _fields_ = [("position", _Vec3),
                ("velocity", _Vec3),
                ("epoch", ctypes.c_double)]


class _Keplerian(ctypes.Structure):
    _fields_ = [("a", ctypes.c_double),
                ("e", ctypes.c_double),
                ("i", ctypes.c_double),
                ("raan", ctypes.c_double),
                ("argp", ctypes.c_double),
                ("nu", ctypes.c_double),
                ("epoch", ctypes.c_double)]


# --------------------------------------------------------------------------- result types
@dataclass(frozen=True)
class OrbitState:
    """Result of an IOD method: Cartesian state at ``epoch`` (ECI, km, km/s)."""
    position: Tuple[float, float, float]
    velocity: Tuple[float, float, float]
    epoch: float
    status: int

    @property
    def ok(self) -> bool:
        return self.status == Status.SUCCESS

    def raise_for_status(self) -> "OrbitState":
        if not self.ok:
            raise OrbitStateError(status_string(self.status), self.status)
        return self

    def __repr__(self) -> str:  # compact, informative
        if self.ok:
            return ("OrbitState(ok, r=%s, v=%s, epoch=%.3f)"
                    % (_fmt3(self.position), _fmt3(self.velocity), self.epoch))
        return "OrbitState(status=%d %s)" % (self.status, status_string(self.status))


@dataclass(frozen=True)
class Keplerian:
    """Classical orbital elements (angles in radians, distances in km)."""
    a: float
    e: float
    i: float
    raan: float
    argp: float
    nu: float
    epoch: float


def _fmt3(t):
    return "(%.3f, %.3f, %.3f)" % tuple(t)


# --------------------------------------------------------------------------- method table
# name -> (C symbol, arity); arity is 3, 4, or "n" (variable number of obs)
_METHODS = {
    # Group A — classical, 3 observations
    "gauss": ("iod_gauss", 3),
    "gooding": ("iod_gooding", 3),
    "laplace": ("iod_laplace", 3),
    "escobal": ("iod_escobal", 3),
    "escobal_true": ("iod_escobal_true", 3),
    "double_r": ("iod_doubleR", 3),
    "circular": ("iod_circular", 3),
    "der_gauss": ("iod_der_gauss", 3),
    # Group N — N observations
    "fg_series": ("iod_fg_series", "n"),
    "multilaplace": ("iod_multilaplace", "n"),
    "admissible": ("iod_admissible", "n"),
    "sysrange": ("iod_sysrange", "n"),
    "ki_link2": ("iod_ki_link2", "n"),
    "gooding_n": ("iod_gooding_n", "n"),
    # Extended — 4 observations
    "baker_jacoby": ("iod_baker_jacoby", 4),
    "der_gauss_4": ("iod_der_gauss_4", 4),
    "mossotti": ("iod_mossotti", 4),
}
# convenience aliases
_METHODS["doubleR"] = _METHODS["double_r"]
_METHODS["dergauss"] = _METHODS["der_gauss"]


def methods() -> List[str]:
    """Sorted list of available method names."""
    return sorted(set(_METHODS.keys()) - {"doubleR", "dergauss"})


# --------------------------------------------------------------------------- conversion helpers
def _as_azel(obs) -> List[_Azel]:
    out = []
    for row in obs:
        t, az, el = row
        out.append(_Azel(float(t), float(az), float(el)))
    return out


def _as_vec3(site) -> List[_Vec3]:
    out = []
    for row in site:
        x, y, z = row
        out.append(_Vec3(float(x), float(y), float(z)))
    return out


def _call(symbol: str, arity, obs, site, mu: float) -> Tuple[int, _OrbitState]:
    azel = _as_azel(obs)
    sta = _as_vec3(site)
    n = len(azel)
    if len(sta) != n:
        raise ValueError("obs and site must have the same length "
                         "(got %d and %d)" % (n, len(sta)))
    if arity == 3 and n != 3:
        raise ValueError("%s needs exactly 3 observations (got %d)" % (symbol, n))
    if arity == 4 and n != 4:
        raise ValueError("%s needs exactly 4 observations (got %d)" % (symbol, n))
    if arity == "n" and n < 3:
        raise ValueError("%s needs at least 3 observations (got %d)" % (symbol, n))

    AzelArr = _Azel * n
    VecArr = _Vec3 * n
    oa = AzelArr(*azel)
    sa = VecArr(*sta)
    st = _OrbitState()

    fn = getattr(_native.library, symbol)
    fn.restype = ctypes.c_int
    if arity == "n":
        fn.argtypes = [ctypes.POINTER(_Azel), ctypes.POINTER(_Vec3),
                       ctypes.c_int, ctypes.c_double,
                       ctypes.POINTER(_OrbitState)]
        rc = fn(oa, sa, n, float(mu), ctypes.byref(st))
    else:
        fn.argtypes = [ctypes.POINTER(_Azel), ctypes.POINTER(_Vec3),
                       ctypes.c_double, ctypes.POINTER(_OrbitState)]
        rc = fn(oa, sa, float(mu), ctypes.byref(st))
    return rc, st


def _run(name: str, obs, site, mu: float) -> OrbitState:
    symbol, arity = _METHODS[name]
    rc, st = _call(symbol, arity, obs, site, mu)
    return OrbitState(
        position=(st.position.x, st.position.y, st.position.z),
        velocity=(st.velocity.x, st.velocity.y, st.velocity.z),
        epoch=st.epoch,
        status=rc,
    )


# --------------------------------------------------------------------------- public API
def determine(method: str, obs, site, mu: float = MU_EARTH) -> OrbitState:
    """Run an IOD ``method`` by name. See :func:`methods` for the list."""
    if method not in _METHODS:
        raise ValueError("unknown IOD method %r; available: %s"
                         % (method, ", ".join(methods())))
    return _run(method, obs, site, mu)


def to_keplerian(state: OrbitState, mu: float = MU_EARTH) -> Keplerian:
    """Convert a Cartesian :class:`OrbitState` to classical elements."""
    r = _Vec3(*state.position)
    v = _Vec3(*state.velocity)
    kep = _Keplerian()
    fn = getattr(_native.library, "rv_to_keplerian")
    fn.restype = None
    fn.argtypes = [ctypes.POINTER(_Vec3), ctypes.POINTER(_Vec3),
                   ctypes.c_double, ctypes.POINTER(_Keplerian)]
    fn(ctypes.byref(r), ctypes.byref(v), float(mu), ctypes.byref(kep))
    return Keplerian(a=kep.a, e=kep.e, i=kep.i, raan=kep.raan,
                     argp=kep.argp, nu=kep.nu, epoch=kep.epoch)


# Generate one public function per method (gauss, gooding, ... , mossotti).
def _make_method(fn_name: str):
    def _fn(obs, site, mu: float = MU_EARTH) -> OrbitState:
        return _run(fn_name, obs, site, mu)
    _fn.__name__ = fn_name
    _fn.__qualname__ = fn_name
    _fn.__doc__ = ("Run the C ``%s`` angles-only IOD method. "
                   "Returns an :class:`OrbitState`." % _METHODS[fn_name][0])
    globals()[fn_name] = _fn
    return _fn


for _name in list(_METHODS.keys()):
    _make_method(_name)

# Make the generated per-method functions (gauss, gooding, ...) part of
# `from iodc import *` as well. Aliases (doubleR, dergauss) are excluded —
# the canonical names are listed by methods().
__all__ += sorted(set(_METHODS) - {"doubleR", "dergauss"})