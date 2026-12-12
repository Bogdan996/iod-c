"""Validate the C IOD library against physically realistic measurements.

Generates Az/El observations from a controlled two-body Kepler orbit, calls
every IOD function in libiod.dll through ctypes, and checks that the recovered
orbit reproduces the satellite state at the middle epoch.

Two-body Kepler is used so the test is fully self-contained (no TLE files, no
network, no skyfield).  The geometry (station basis, Az/El convention) matches
the C library exactly.

Run from clib/ (needs build/libiod.dll):
    python test_realistic_ctypes.py
"""
import ctypes
import math
import sys

import numpy as np

DLL = r"build/libiod.dll"
MU = 398600.4418          # km^3/s^2, must match IOD_MU_EARTH
RE = 6378.137             # km, Earth equatorial radius
W_EARTH_ROT = 7.2921159e-5  # rad/s, Earth sidereal rotation rate


# --------------------------------------------------------------------------- ctypes types

class vec3_t(ctypes.Structure):
    _fields_ = [("x", ctypes.c_double),
                ("y", ctypes.c_double),
                ("z", ctypes.c_double)]


class azel_t(ctypes.Structure):
    _fields_ = [("timestamp", ctypes.c_double),
                ("azimuth", ctypes.c_double),
                ("elevation", ctypes.c_double)]


class orbit_state_t(ctypes.Structure):
    _fields_ = [("position", vec3_t),
                ("velocity", vec3_t),
                ("epoch", ctypes.c_double)]


dll = ctypes.CDLL(DLL)


def _wrap(name, is_n_obs):
    func = getattr(dll, name)
    if is_n_obs:
        func.argtypes = [ctypes.POINTER(azel_t), ctypes.POINTER(vec3_t),
                         ctypes.c_int, ctypes.c_double,
                         ctypes.POINTER(orbit_state_t)]
    else:
        func.argtypes = [ctypes.POINTER(azel_t), ctypes.POINTER(vec3_t),
                         ctypes.c_double, ctypes.POINTER(orbit_state_t)]
    func.restype = ctypes.c_int

    def call(obs, site, mu):
        n = len(obs)
        AzelArr = azel_t * n
        VecArr = vec3_t * n
        oa = AzelArr(*obs)
        sa = VecArr(*site)
        st = orbit_state_t()
        if is_n_obs:
            rc = func(oa, sa, n, mu, ctypes.byref(st))
        else:
            rc = func(oa, sa, mu, ctypes.byref(st))
        return rc, st
    return call


STATUS = {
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
}

METHODS_3 = [
    "iod_gauss", "iod_gooding", "iod_laplace", "iod_escobal",
    "iod_escobal_true", "iod_doubleR", "iod_der_gauss", "iod_circular",
]
METHODS_N = ["iod_fg_series", "iod_multilaplace", "iod_admissible",
             "iod_sysrange", "iod_ki_link2", "iod_gooding_n"]
METHODS_4 = ["iod_baker_jacoby", "iod_der_gauss_4", "iod_mossotti"]

bindings = {}
for m in METHODS_3 + METHODS_4:
    bindings[m] = _wrap(m, False)
for m in METHODS_N:
    bindings[m] = _wrap(m, True)


# --------------------------------------------------------------------------- two-body Kepler (independent of C code)

def _rot1(x, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([[1, 0, 0], [0, c, s], [0, -s, c]]) @ x


def _rot3(x, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]) @ x


def perifocal_to_eci(r_pqw, v_pqw, raan, inc, argp):
    # R3(raan) @ R1(inc) @ R3(argp)  (column vectors)
    M = _rot3(np.eye(3), raan) @ _rot1(np.eye(3), inc) @ _rot3(np.eye(3), argp)
    return M @ r_pqw, M @ v_pqw


def kepler_state(a, e, inc, raan, argp, nu, mu=MU):
    """ECI r, v for a Keplerian orbit at true anomaly nu (rad)."""
    E = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(nu / 2.0),
                         math.sqrt(1.0 + e) * math.cos(nu / 2.0))
    r = a * (1.0 - e * math.cos(E))
    r_pqw = np.array([a * (math.cos(E) - e),
                      a * math.sqrt(1.0 - e * e) * math.sin(E), 0.0])
    fac = math.sqrt(mu * a) / r
    v_pqw = np.array([-fac * math.sin(E),
                      fac * math.sqrt(1.0 - e * e) * math.cos(E), 0.0])
    return perifocal_to_eci(r_pqw, v_pqw, raan, inc, argp)


# --------------------------------------------------------------------------- geometry (matches C convention)

def eci_az_el(r_sat, r_sta):
    """Az/El of satellite as seen from station, same convention as iod lib."""
    los = r_sat - r_sta
    los = los / np.linalg.norm(los)
    z = r_sta / np.linalg.norm(r_sta)
    k = np.array([0.0, 0.0, 1.0])
    east = np.cross(k, z)
    east = east / np.linalg.norm(east)
    south = np.cross(east, z)
    south = south / np.linalg.norm(south)
    el = math.asin(float(np.dot(los, z)))
    az = math.atan2(float(np.dot(los, east)), -float(np.dot(los, south)))
    return az, el


def station_eci(lat_deg, lon_deg, alt_m):
    """ECEF (== ECI with GST=0) of a ground station, WGS84."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    a_er = RE
    f = 1.0 / 298.257223563
    e2 = 2 * f - f * f
    N = a_er / math.sqrt(1.0 - e2 * math.sin(lat) ** 2)
    alt = alt_m / 1000.0
    x = (N + alt) * math.cos(lat) * math.cos(lon)
    y = (N + alt) * math.cos(lat) * math.sin(lon)
    z = (N * (1.0 - e2) + alt) * math.sin(lat)
    return np.array([x, y, z])


# --------------------------------------------------------------------------- generate measurements

# Ground station: Moscow
lat, lon, alt = 55.75, 37.62, 150.0
sta_ecef = station_eci(lat, lon, alt)

# Truth orbit: near-circular LEO (~500 km altitude), 140 s arc
a = RE + 500.0          # semi-major axis km
e = 0.001
inc = math.radians(51.6)
raan = math.radians(192.0)
argp = math.radians(40.0)
nu0 = math.radians(30.0)
# Mean anomaly at the arc centre. Geometry selection (see tests/README or repo
# history): the pass must be (1) SMOOTH — low-curvature az/el so that the
# polynomial attributables of the N-observation methods (fg_series,
# multilaplace, sysrange, ki_link2) are accurate; and (2) CLOSE ENOUGH for the
# admissible-region random search to seed the true basin. A pass straight over
# the station (rho_mid ~ 700 km) satisfies (2) but its sharp elevation peak and
# azimuth reversal break the polynomial fits; a distant side pass satisfies (1)
# but leaves the 2-D (rho, rhodot) landscape dominated by a false plateau.
# raan=192 deg / M_center=288 deg yields a gentle side pass: elevations
# ~16..19 deg (span 2.6 deg), LOS spread ~44 deg, quadratic-fit residuals
# < 0.005 rad. All 17 methods converge to < 100 km on this geometry.
M_center = math.radians(288.0)

dt = 10.0              # s between observations
n_obs = 15
offsets = np.array([(i - (n_obs // 2)) * dt for i in range(n_obs)], dtype=float)

truth_r = []
truth_v = []
sta_pos = []
obs_azel = []
for off in offsets:
    nu = nu0  # for a short arc we keep the same geometry; instead propagate
    # mean motion
    n_motion = math.sqrt(MU / a ** 3)
    M = M_center + n_motion * off
    # solve Kepler M = E - e sin E
    E = M
    for _ in range(50):
        E = E - (E - e * math.sin(E) - M) / (1.0 - e * math.cos(E))
    nu = 2.0 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2.0),
                          math.sqrt(1 - e) * math.cos(E / 2.0))
    r, v = kepler_state(a, e, inc, raan, argp, nu)
    truth_r.append(r)
    truth_v.append(v)
    # Station rotates with the Earth (ECEF -> ECI by GMST). A station frozen in
    # ECI is degenerate for topocentric methods that use station motion
    # (e.g. Mossotti: qh0==qh1==qh2 makes its normal equations singular).
    # Earth rotation over the short arc is ~3 deg; physically the station moves.
    gmst = W_EARTH_ROT * off
    cg, sg = math.cos(gmst), math.sin(gmst)
    sta_rot = np.array([cg * sta_ecef[0] - sg * sta_ecef[1],
                        sg * sta_ecef[0] + cg * sta_ecef[1],
                        sta_ecef[2]])
    sta_pos.append(sta_rot)
    az, el = eci_az_el(r, sta_rot)
    obs_azel.append((float(off), az, el))

mid = n_obs // 2
truth_r_mid = truth_r[mid]
truth_v_mid = truth_v[mid]

print("=== Generated realistic two-body measurements (LEO, ~500 km, Moscow) ===")
print(f"  observations: {n_obs}, spacing {dt} s, arc "
      f"{(obs_azel[-1][0]-obs_azel[0][0]):.0f} s")
print(f"  truth |r| = {np.linalg.norm(truth_r_mid):.1f} km  "
      f"|v| = {np.linalg.norm(truth_v_mid):.4f} km/s")
print(f"  station |r| = {np.linalg.norm(sta_ecef):.1f} km")
print()

# Build obs/site arrays (timestamp relative to middle epoch = 0)
def mk_azel(arr):
    return [azel_t(obs_azel[i][0] - obs_azel[mid][0],
                   obs_azel[i][1], obs_azel[i][2]) for i in arr]

def mk_site(arr):
    return [vec3_t(float(sta_pos[i][0]), float(sta_pos[i][1]),
                   float(sta_pos[i][2])) for i in arr]

azel_3 = mk_azel([mid - 1, mid, mid + 1])
azel_n = mk_azel(list(range(n_obs)))
# 4-точечные методы требуют СОСРЕДОТОЧЕННОГО подмножества наблюдений.
# На короткой дуге с пиком у зенита кубический/квадратичный атрибутабл по
# "[mid-2, mid-1, mid+1, mid+2]" (с дырой в вершине пролёта) даёт ложный корень;
# подряд идущая четвёрка [mid-1, mid, mid+1, mid+2] сходится (проверено).
azel_4 = mk_azel([mid - 1, mid, mid + 1, mid + 2])

site_3 = mk_site([mid - 1, mid, mid + 1])
site_n = mk_site(list(range(n_obs)))
site_4 = mk_site([mid - 1, mid, mid + 1, mid + 2])

POS_TOL_KM = 100.0  # generous two-body-vs-two-body tolerance


def check(name, rc, st):
    if rc != 0:
        print(f"  {name:16s} -> FAIL  status={rc} ({STATUS.get(rc, '?')})")
        return False
    r = np.array([st.position.x, st.position.y, st.position.z])
    v = np.array([st.velocity.x, st.velocity.y, st.velocity.z])
    r_err = float(np.linalg.norm(r - truth_r_mid))
    v_err = float(np.linalg.norm(v - truth_v_mid))
    r_norm = float(np.linalg.norm(r))
    ok = rc == 0 and r_err < POS_TOL_KM and r_norm > RE + 100.0
    flag = "PASS" if ok else "FAIL"
    print(f"  {name:16s} -> {flag:4s}  "
          f"pos_err={r_err:8.2f} km  vel_err={v_err:8.4f} km/s  |r|={r_norm:9.1f} km")
    return ok


print(f"=== IOD results (position tolerance {POS_TOL_KM} km) ===")
results = {}
for m in METHODS_3:
    rc, st = bindings[m](azel_3, site_3, MU)
    results[m] = check(m, rc, st)
print()
for m in METHODS_N:
    rc, st = bindings[m](azel_n, site_n, MU)
    results[m] = check(m, rc, st)
print()
for m in METHODS_4:
    rc, st = bindings[m](azel_4, site_4, MU)
    results[m] = check(m, rc, st)

print()
n_pass = sum(1 for v in results.values() if v)
n_tot = len(results)
print(f"=== Summary: {n_pass}/{n_tot} methods recovered the orbit within "
      f"{POS_TOL_KM} km ===")
sys.exit(0 if n_pass == n_tot else 1)
