# iod-c

**Angles-only Initial Orbit Determination (IOD) methods in C.**

A small, self-contained C99 library implementing angles-only Initial Orbit
Determination methods — the classical group A (Gauss, Gooding, Laplace,
Escobal/Double-R, Circular), N-observation methods (FG-Series,
MultiLaplace, Admissible Regions, Systematic Range, KI-Link-2) and several
extended IOD methods (Baker-Jacoby, Der-Gauss, Gooding-N, Mossotti). It also
includes the minimal support layer they depend on: 3-vector / 3x3 / 6x6
linear algebra, universal-variable Keplerian propagation, and topocentric
Az/El geometry.

This library contains **IOD methods only**. Refinement/orbit-determination
methods that are *not* IOD — Batch Least Squares, EKF, UKF, Kalman filter,
finite-difference correction and the phased-array noise model — are
intentionally excluded (see the source project `monte_iod` and
`docs/Methods_Verification.md`).

---

## What is included

| File | Method | Observations |
|------|--------|--------------|
| `src/gauss.c` | Gauss (classical angles-only IOD) | 3 |
| `src/gooding.c` | Gooding | 3 |
| `src/laplace.c` | Laplace | 3 |
| `src/escobal.c` | Escobal / Double-R | 3 |
| `src/doubleR.c` | Vallado Double-R (robust) | 3 |
| `src/circular.c` | Circular hypothesis (e ≈ 0) | 3 |
| `src/fg_series.c` | FG-Series (5th-order f/g) | N |
| `src/multilaplace.c` | MultiLaplace (8th-order poly) | N |
| `src/admissible.c` | Admissible Regions | N |
| `src/sysrange.c` | Systematic Range (rho, rhodot) | N |
| `src/ki_link2.c` | KI-Link-2 | N |
| `src/baker_jacoby.c` | Baker-Jacoby (extended) | 4 |
| `src/der_gauss.c` | Der-Gauss + Der-Gauss_4 | 3 / 4 |
| `src/gooding_n.c` | Gooding-N | N |
| `src/mossotti.c` | Mossotti (topocentric) | 4 |
| `src/iodx.c` | Shared helpers for extended IOD | — |
| `src/linalg.c`, `src/kepler.c`, `src/coords.c` | Support layer | — |

All methods share the same C API declared in `include/iod.h`:

```c
iod_status_t iod_<name>(const azel_t obs[], const vec3_t site[],
                        double mu, orbit_state_t* result);
```

`iod_status_t` returns `IOD_SUCCESS (0)` on success or a negative error code
(`IOD_ERR_SINGULAR_MATRIX`, `IOD_ERR_NEGATIVE_RANGE`, `IOD_ERR_ITERATIONS`,
etc.).

---

## Build

### With GNU make

```bash
make            # static library build/libiod.a + tests
make dll        # shared library build/libiod.dll (Windows) / libiod.so (Unix)
make run-tests  # build and run every test in tests/
make clean
```

### Without `make` (direct gcc)

```bash
# shared library (Windows/MinGW)
gcc -O2 -Iinclude -std=c99 -shared src\*.c -o build\libiod.dll -lm

# static library
gcc -O2 -Iinclude -std=c99 -c src\*.c
ar rcs build\libiod.a build\*.o
```

Only a C99 compiler and the math library (`-lm`) are required. There are no
external dependencies.

---

## Usage example (C)

```c
#include "iod.h"
#include <stdio.h>

int main(void) {
    /* 3 angles-only measurements: (timestamp_s, azimuth_rad, elevation_rad) */
    azel_t obs[3] = {
        {  0.0,  45.0 * IOD_DEG2RAD, 25.0 * IOD_DEG2RAD},
        {120.0,  47.5 * IOD_DEG2RAD, 32.0 * IOD_DEG2RAD},
        {240.0,  50.0 * IOD_DEG2RAD, 30.0 * IOD_DEG2RAD},
    };
    /* Station ECI positions at the three epochs (km). */
    vec3_t site[3] = {
        {4200.0, 2500.0, 4600.0},
        {4195.0, 2508.0, 4603.0},
        {4190.0, 2516.0, 4606.0},
    };

    orbit_state_t state;
    iod_status_t rc = iod_doubleR(obs, site, IOD_MU_EARTH, &state);
    if (rc != IOD_SUCCESS) {
        printf("IOD failed: %s\n", iod_status_string(rc));
        return 1;
    }

    printf("r = (%.2f, %.2f, %.2f) km\n",
           state.position.x, state.position.y, state.position.z);
    printf("v = (%.4f, %.4f, %.4f) km/s\n",
           state.velocity.x, state.velocity.y, state.velocity.z);
    return 0;
}
```

Compile and link:

```bash
gcc -O2 -Iinclude example.c build\libiod.dll -o example -lm
```

---

## Testing

Two test suites are provided:

* `tests/test_all.c` — build smoke test exercising Gauss, Gooding, Laplace
  and Escobal on synthetic observations (compiles and links against the
  library, proving the public API works).
* `tests/test_realistic_ctypes.py` — functional test called from Python via
  `ctypes`. It generates physically consistent two-body Kepler measurements
  (a ~500 km LEO pass over Moscow, 7 observations over a 720 s arc) and
  checks that each IOD method recovers the satellite state at the middle
  epoch.

Run the functional test:

```bash
python tests/test_realistic_ctypes.py
```

### Test results (representative run, tolerance 100 km)

| Method | Result | Position error |
|--------|--------|----------------|
| `iod_doubleR` | PASS | 0.00 km |
| `iod_circular` | PASS | 4.36 km |
| `iod_multilaplace` | PASS | 7.39 km |
| `iod_gauss` | PASS | 0.01 km |
| `iod_gooding` | PASS | 0.01 km |
| `iod_laplace` | PASS | 0.01 km |
| `iod_escobal` | PASS | 0.01 km |
| `iod_escobal_true` | PASS | 0.01 km |
| `iod_der_gauss` | FAIL | 584.89 km |
| `iod_fg_series` | FAIL | 13530.68 km |
| `iod_admissible` | FAIL | did not converge |
| `iod_sysrange` | FAIL | 1599.35 km |
| `iod_ki_link2` | FAIL | no real solution |
| `iod_baker_jacoby` | FAIL | 912.74 km |
| `iod_der_gauss_4` | FAIL | 1036.31 km |
| `iod_mossotti` | FAIL | singular matrix |

**8 / 16 methods recover the orbit within the 100 km tolerance on this
particular test arc.**

---

## Important: method convergence

This is a collection of research-grade angles-only IOD implementations. Not
every method converges on every arc:

* The **Gauss-class methods** (`iod_gauss`, `iod_gooding`, `iod_escobal`,
  `iod_laplace`) determine the middle range `r2` from the consistency
  condition `F(r2) = |R2 + rho2(r2)·L2| − r2 = 0`. The classical fixed-point
  iteration `r2 ← |R2 + rho2(r2)·L2|` is an expanding map and can diverge;
  this library instead locates the root with a robust sign-scanning +
  bisection solver (`iodx_gauss_solve_r2` in `src/iodx.c`), which converges
  reliably on physically valid arcs. The order of the Lagrange `f`/`g`
  coefficients used by the solver must match the order used by the method's
  output formulas (4th order for the Escobal/Double-R family) — mixing orders
  yields an inconsistent, less accurate result. On ideal two-body arcs the
  4th-order family converges to ~0.01 km.
* `iod_doubleR` (a robust Double-R variant using Gibbs / Herrick-Gibbs and a
  golden-section search) converged exactly on the test arc.
* `iod_circular` is accurate when the true orbit is near-circular.
* `iod_multilaplace` is robust for the tested N-observation arc.
* The extended/specialized methods (`iod_der_gauss`, `iod_fg_series`,
  `iod_admissible`, `iod_sysrange`, `iod_ki_link2`, `iod_baker_jacoby`,
  `iod_der_gauss_4`, `iod_mossotti`) are more geometry-sensitive and do not
  recover the orbit on this particular short test arc; they target other
  orbit classes and sensor geometries (see `docs/Methods_Verification.md`).

Before using a method in production, verify convergence on a representative
arc for your orbit class and sensor geometry, and check the returned
`iod_status_t`. All methods validate physical plausibility (positive range,
positive semi-major axis, eccentricity < 1).

---

## API reference

See `include/iod.h` for the full declarations. Key types:

* `azel_t` — one measurement: `timestamp`, `azimuth` (rad), `elevation` (rad).
* `vec3_t` — 3-component vector `(x, y, z)`.
* `orbit_state_t` — `position`, `velocity` (km / km/s), `epoch`.
* `keplerian_t` — classical orbital elements.
* `iod_status_t` — return code; `IOD_SUCCESS == 0`.

Constants: `IOD_MU_EARTH` (398600.4418 km³/s²), `IOD_EARTH_RADIUS`
(6378.137 km), `IOD_DEG2RAD`, `IOD_RAD2DEG`.

---

## Relationship to the source project

This library was extracted from the `clib/` directory of the `monte_iod`
project (Monte Carlo angles-only orbit determination). Only angles-only IOD
methods and their support layer were carried over; non-IOD refinement code
(BLS / EKF / UKF / Kalman / finite-difference / noise) was left behind.

---

## License

MIT — see `LICENSE`.
