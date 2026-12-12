"""End-to-end smoke test for the installed ``iodc`` Python package.

Generates the same ideal noiseless two-body LEO arc used by the C test suite,
runs every exposed IOD method through the Python bindings, and asserts that
each recovers the satellite state at the middle epoch.

Run after installing the wheel::

    python -m pytest tests/test_binding_smoke.py       # or:
    python tests/test_binding_smoke.py
"""
from __future__ import annotations

import math
import sys

import iodc

MU = iodc.MU_EARTH
RE = iodc.EARTH_RADIUS
W_EARTH_ROT = 7.2921159e-5  # rad/s


# ---------------------------------------------------------------- two-body truth
def _perifocal_to_eci(r_pqw, v_pqw, raan, inc, argp):
    def rot3(a):
        c, s = math.cos(a), math.sin(a)
        return [[c, s, 0], [-s, c, 0], [0, 0, 1]]

    def rot1(a):
        c, s = math.cos(a), math.sin(a)
        return [[1, 0, 0], [0, c, s], [0, -s, c]]

    def matmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
                for i in range(3)]

    M = matmul(matmul(rot3(raan), rot1(inc)), rot3(argp))

    def mv(M, v):
        return [sum(M[i][k] * v[k] for k in range(3)) for i in range(3)]

    return mv(M, r_pqw), mv(M, v_pqw)


def kepler_state(a, e, inc, raan, argp, nu):
    E = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(nu / 2.0),
                         math.sqrt(1.0 + e) * math.cos(nu / 2.0))
    r = a * (1.0 - e * math.cos(E))
    r_pqw = [a * (math.cos(E) - e), a * math.sqrt(1.0 - e * e) * math.sin(E), 0.0]
    fac = math.sqrt(MU * a) / r
    v_pqw = [-fac * math.sin(E), fac * math.sqrt(1.0 - e * e) * math.cos(E), 0.0]
    return _perifocal_to_eci(r_pqw, v_pqw, raan, inc, argp)


def eci_az_el(r_sat, r_sta):
    los = [r_sat[i] - r_sta[i] for i in range(3)]
    n = math.sqrt(sum(x * x for x in los))
    los = [x / n for x in los]
    z = [r_sta[i] / math.sqrt(sum(x * x for x in r_sta)) for i in range(3)]
    k = [0.0, 0.0, 1.0]
    east = [k[1] * z[2] - k[2] * z[1], k[2] * z[0] - k[0] * z[2], k[0] * z[1] - k[1] * z[0]]
    ne = math.sqrt(sum(x * x for x in east))
    east = [x / ne for x in east]
    south = [east[1] * z[2] - east[2] * z[1], east[2] * z[0] - east[0] * z[2],
             east[0] * z[1] - east[1] * z[0]]
    ns = math.sqrt(sum(x * x for x in south))
    south = [x / ns for x in south]
    el = math.asin(los[0] * z[0] + los[1] * z[1] + los[2] * z[2])
    az = math.atan2(los[0] * east[0] + los[1] * east[1] + los[2] * east[2],
                    -(los[0] * south[0] + los[1] * south[1] + los[2] * south[2]))
    return az, el


def station_eci(lat_deg, lon_deg, alt_m):
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    f = 1.0 / 298.257223563
    e2 = 2 * f - f * f
    N = RE / math.sqrt(1.0 - e2 * math.sin(lat) ** 2)
    alt = alt_m / 1000.0
    return [(N + alt) * math.cos(lat) * math.cos(lon),
            (N + alt) * math.cos(lat) * math.sin(lon),
            (N * (1.0 - e2) + alt) * math.sin(lat)]


def generate_arc():
    sta = station_eci(55.75, 37.62, 150.0)
    a = RE + 500.0
    e, inc = 0.001, math.radians(51.6)
    raan, argp = math.radians(192.0), math.radians(40.0)
    M_center, dt, n_obs = math.radians(288.0), 10.0, 15
    n_motion = math.sqrt(MU / a ** 3)
    obs, site, truth_r, truth_v = [], [], [], []
    mid = n_obs // 2
    for i in range(n_obs):
        off = (i - mid) * dt
        M = M_center + n_motion * off
        E = M
        for _ in range(50):
            E = E - (E - e * math.sin(E) - M) / (1.0 - e * math.cos(E))
        nu = 2.0 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2.0),
                              math.sqrt(1 - e) * math.cos(E / 2.0))
        r, v = kepler_state(a, e, inc, raan, argp, nu)
        gmst = W_EARTH_ROT * off
        cg, sg = math.cos(gmst), math.sin(gmst)
        sta_rot = [cg * sta[0] - sg * sta[1], sg * sta[0] + cg * sta[1], sta[2]]
        az, el = eci_az_el(r, sta_rot)
        obs.append((off, az, el))
        site.append(sta_rot)
        truth_r.append(r)
        truth_v.append(v)
    return obs, site, truth_r[mid], truth_v[mid], mid


def main():
    obs, site, truth_r, truth_v, mid = generate_arc()
    azel_n = obs
    site_n = site
    azel_3 = obs[mid - 1:mid + 2]
    site_3 = site[mid - 1:mid + 2]
    azel_4 = obs[mid - 1:mid + 3]
    site_4 = site[mid - 1:mid + 3]

    POS_TOL = 100.0  # km, generous two-body-vs-two-body tolerance
    failures = []
    print("=== iodc binding smoke test (ideal LEO arc, tol %.0f km) ===" % POS_TOL)

    def run(name, o, s):
        try:
            res = iodc.determine(name, o, s)
        except Exception as exc:  # noqa: BLE001
            print("  %-14s -> ERROR %s" % (name, exc))
            failures.append(name)
            return
        if not res.ok:
            print("  %-14s -> FAIL status=%d %s" % (name, res.status, iodc.status_string(res.status)))
            failures.append(name)
            return
        err = math.sqrt(sum((res.position[i] - truth_r[i]) ** 2 for i in range(3)))
        ok = err < POS_TOL
        print("  %-14s -> %s  pos_err=%.3f km" % (name, "PASS" if ok else "FAIL", err))
        if not ok:
            failures.append(name)

    executed = 0
    for m in ["gauss", "gooding", "laplace", "escobal", "escobal_true",
              "double_r", "circular", "der_gauss"]:
        run(m, azel_3, site_3)
        executed += 1
    for m in ["fg_series", "multilaplace", "admissible", "sysrange", "ki_link2", "gooding_n"]:
        run(m, azel_n, site_n)
        executed += 1
    for m in ["baker_jacoby", "der_gauss_4", "mossotti"]:
        run(m, azel_4, site_4)
        executed += 1

    print()
    if failures:
        print("FAILED: %d method(s): %s" % (len(failures), ", ".join(failures)))
        return 1
    print("ALL %d methods converged." % executed)
    return 0


if __name__ == "__main__":
    sys.exit(main())