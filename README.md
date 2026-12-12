# iod-c

**Angles-only Initial Orbit Determination (IOD) methods in C.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Language: C99](https://img.shields.io/badge/language-C99-blue.svg)
![Dependencies: none](https://img.shields.io/badge/dependencies-none-lightgrey.svg)
[![lint](https://github.com/Bogdan996/iod-c/actions/workflows/lint.yml/badge.svg)](https://github.com/Bogdan996/iod-c/actions/workflows/lint.yml)
[![Ideal arc: 17/17 ≤ 20 m](https://img.shields.io/badge/ideal%20arc-17%2F17%20%E2%89%A4%2020%20m-brightgreen.svg)](#test-results-ideal-noiseless-two-body-arc-tolerance-100-km)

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

## Why iod-c?

Angles-only IOD is a well-studied problem and several resources exist — but
most are textbook companions (e.g. [CelesTrak's *Fundamentals of
Astrodynamics*](https://github.com/CelesTrak/fundamentals-of-astrodynamics)
code: multi-language, with acknowledged cross-language discrepancies in the
angles-only routines), full orbit-determination suites (e.g.
[orbdetpy](https://github.com/ut-astria/orbdetpy): Python, centred on
propagation + filtering/refinement), or single-method repos.

`iod-c` is — to our knowledge — the only **focused, dependency-free C99 library
that collects 17 angles-only IOD methods behind one consistent API**: from the
classical Gauss / Laplace / Gooding / Escobal-Double-R / Circular, through
N-observation methods (FG-Series, MultiLaplace, Admissible Regions, Systematic
Range, KI-Link-2), to the extended Baker-Jacoby / Der-Gauss / Gooding-N /
Mossotti. Every method is validated to converge to ≤ 20 m on ideal two-body
arcs (results table below), which makes the library useful as a **benchmarking
and method-selection harness** for Monte-Carlo orbit-determination studies —
not yet another OD framework.

* **No dependencies** — plain C99 + libm. Trivial to vendor into C/C++, to use
  in embedded/real-time contexts, or to call from Python / Rust / Julia via FFI.
* **Consistent API** — one signature for all 17 methods, uniform `iod_status_t`
  error codes, physical-plausibility validation on every result.
* **Correctness-first** — the universal-Kepler propagator and the robust Gauss
  `r2`-solver are documented and verified against exact Kepler propagation to
  ~1e-11 km (see *Convergence on ideal data* below).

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

## Code style

C sources follow a conventional C99 style — 4-space indents, 80-column
limit, K&R braces, braces for every control-flow body (even a single
statement), `snake_case` identifiers — and are formatted with
[`clang-format`](https://clang.llvm.org/docs/ClangFormat.html):

```bash
clang-format -i --style=file src/*.c include/*.h tests/*.c
# or, with GNU make:
make format          # reformat
make format-check    # verify (the same check runs in the `lint` CI workflow)
```

The configuration lives in [`.clang-format`](.clang-format); the
formatting is enforced by the `lint` GitHub Actions workflow.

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

The `obs`/`site` values above are illustrative. On arbitrary angles the
solvers may legitimately fail to converge or return a physically meaningless
orbit — always check the status code, and use the test arc from
[Test results](#test-results-ideal-noiseless-two-body-arc-tolerance-100-km)
as a reference geometry.

Compile and link:

```bash
gcc -O2 -Iinclude example.c build\libiod.dll -o example -lm
```

---

## Python package (pip)

The same library is available from Python as [`iod-c`](https://pypi.org/project/iod-c/)
(import name `iodc`) — a thin `ctypes` wrapper over the compiled C library.
No Python build dependencies; the C sources are compiled during `pip install`,
or you get a pre-built binary wheel.

```bash
pip install iod-c
```

```python
import iodc

# Observations: (timestamp_s, azimuth_rad, elevation_rad)
# Station ECI positions (km), one per observation.
obs  = [(0.0, 0.785, 0.436), (120.0, 0.829, 0.558), (240.0, 0.872, 0.523)]
site = [(4200.0, 2500.0, 4600.0),
        (4195.0, 2508.0, 4603.0),
        (4190.0, 2516.0, 4606.0)]

res = iodc.double_r(obs, site)          # or iodc.determine("double_r", obs, site)
if res.ok:
    print("r (km):", res.position)
    print("v (km/s):", res.velocity)
    kep = iodc.to_keplerian(res)        # classical elements (angles in rad)
else:
    print("failed:", iodc.status_string(res.status))
```

The numbers in the snippet are illustrative; on arbitrary angles a solver may
legitimately fail or return a meaningless orbit (see the note after the C
example).

Every C method is exposed as a same-named function (`iodc.gauss`,
`iodc.gooding`, `iodc.fg_series`, …; see `iodc.methods()`) plus a generic
`iodc.determine(name, obs, site)`. Inputs accept any sequence of 3-number rows
(lists, tuples, `numpy` arrays). Results are an `OrbitState(position, velocity,
epoch, status)`; `status_string()` maps codes, `to_keplerian()` converts to
classical elements.

### Build / publish the wheel locally

```bash
python -m build --wheel          # -> dist/iod_c-<ver>-cpXY-<abi>-<platform>.whl
pip install dist/*.whl
python tests/test_binding_smoke.py
```

The wheel is platform-specific (it bundles the compiled `_iodc` shared library).
Binary wheels for Windows/macOS/Linux are produced by the `wheels` GitHub
Actions workflow (cibuildwheel). To publish a release:

```bash
python -m build                  # sdist + wheel
twine upload dist/*              # first release; then configure a PyPI trusted
                                 # publisher so CI publishes on version tags
```

---

## Testing

Two test suites are provided:

* `tests/test_all.c` — build smoke test exercising Gauss, Gooding, Laplace
  and Escobal on synthetic observations (compiles and links against the
  library, proving the public API works).
* `tests/test_realistic_ctypes.py` — functional test called from Python via
  `ctypes`. It generates physically consistent two-body Kepler measurements
  (a ~500 km LEO pass, **15 observations over a 140 s arc** at 10 s spacing —
  a gentle side pass with elevation ~16–19° and LOS spread ~44°, so the arc is
  well-conditioned for every method). The station rotates with the Earth
  (ECEF → ECI). The 4-point methods receive the consecutive subset
  `[mid-1, mid, mid+1, mid+2]`. Each method must recover the satellite state
  at the middle epoch.

Run the functional test:

```bash
python tests/test_realistic_ctypes.py
```

### Test results (ideal noiseless two-body arc, tolerance 100 km)

All 17 methods converge on this arc. Position error at the middle epoch
(`tests/test_realistic_ctypes.py`):

| Method | Obs | Position error | Velocity error |
|--------|-----|----------------|----------------|
| `iod_gauss` | 3 | 0.00 km | 0.0000 km/s |
| `iod_gooding` | 3 | 0.00 km | 0.0002 km/s |
| `iod_laplace` | 3 | 0.00 km | 0.0114 km/s |
| `iod_escobal` | 3 | 0.00 km | 0.0000 km/s |
| `iod_escobal_true` | 3 | 0.00 km | 0.0000 km/s |
| `iod_doubleR` | 3 | 0.02 km | 0.0001 km/s |
| `iod_der_gauss` | 3 | 0.00 km | 0.0000 km/s |
| `iod_circular` | 3 | 0.01 km | 0.0001 km/s |
| `iod_fg_series` | N | 0.00 km | 0.0000 km/s |
| `iod_multilaplace` | N | 0.00 km | 0.0000 km/s |
| `iod_admissible` | N | 0.00 km | 0.0000 km/s |
| `iod_sysrange` | N | 0.00 km | 0.0000 km/s |
| `iod_ki_link2` | N | 0.00 km | 0.0000 km/s |
| `iod_gooding_n` | N | 0.00 km | 0.0000 km/s |
| `iod_baker_jacoby` | 4 | 0.01 km | 0.0001 km/s |
| `iod_der_gauss_4` | 4 | 0.00 km | 0.0000 km/s |
| `iod_mossotti` | 4 | 0.01 km | 0.0000 km/s |

**17 / 17 methods recover the orbit to within 0.02 km (≤ 20 m)** on this ideal
arc — every method converges to (near) machine precision on noiseless
two-body data. The residual 0.01–0.02 km for the 3-/4-observation methods is
the conditioning floor of a (nearly) exactly-determined angular system, not a
modelling error.

---

## Convergence on ideal data

On a **noiseless, well-conditioned two-body arc** all 17 methods converge to
≤ 20 m (see the results table above). Two ingredients make this possible and
are worth documenting because they are easy to get wrong:

* **A correct universal-variable Kepler propagator** (`kepler_universal` in
  `src/kepler.c`). The Lagrange coefficients and the universal Kepler equation
  must be internally consistent:

  ```
  F(chi) = (r0·vr0/√μ)·χ²·C(z) + (1−α·r0)·χ³·S(z) + r0·χ − √μ·Δt = 0,  z = α·χ²
  f = 1 − χ²·C(z)/r0,   g = Δt − χ³·S(z)/√μ
  ḟ = (√μ/(r·r0))·χ·(z·S−1),   ġ = 1 − χ²·C(z)/r,   r = F'(χ) > 0
  ```

  `F'(χ) = r(χ)` is the satellite radius and is strictly positive, so `F` is
  monotone and Newton converges from the signed start `χ₀ = √μ·Δt·α`. An
  earlier revision of this file had four coupled errors (an extra `μ` in `f`
  and `ġ`, `r·χ` instead of `r0·χ` in the time equation, and a `psi_prime`
  that was not the derivative of `psi`); Newton then diverged and callers
  silently fell back to a 2nd-order Taylor series, which caps every
  least-squares method at a ~0.5 km floor on a 140 s arc. The formulas above
  are verified against exact Kepler propagation (circle, Taylor series and
  the test ellipse) to ~1e-11 km.

* **A final least-squares polish** (`iodx_refine_ls` in `src/iodx.c`) applied
  to the methods whose *preliminary* orbit is limited by a polynomial
  approximation of the observations — `sysrange`, `ki_link2`, `multilaplace`,
  `mossotti`, `doubleR`, `circular`. The polish is a damped Gauss–Newton
  (Levenberg–Marquardt) fit of the 6-DOF state to the raw Az/El observations,
  accepting only residual-decreasing steps. It removes the approximation
  floor: on noiseless data the residual tends to machine zero. This does not
  change how a method forms its preliminary orbit — it is the standard final
  differential correction, and it preserves each method's identity.

The Gauss-class methods (`iod_gauss`, `iod_gooding`, `iod_laplace`,
`iod_escobal`) locate the middle range `r2` from the consistency condition
`F(r2) = |R2 + rho2(r2)·L2| − r2 = 0` with a robust sign-scanning + bisection
solver (`iodx_gauss_solve_r2`), and converge to ~0.00 km without any polish.

### Caveats for real (noisy / short / weakly-observable) data

The ideal arc above is deliberately well-conditioned. In production:

* Not every method converges on every arc. Methods that rely on a range
  observability that a short or near-zenith arc does not provide can still
  fail; check the returned `iod_status_t`.
* `iod_admissible` uses multi-start Levenberg–Marquardt over admissible-region
  samples (the undamped Gauss–Newton it replaces diverges on the weakly
  observable range).
* Geometry matters: the test arc is a gentle side pass (no sharp zenith
  peak, no azimuth reversal). Overhead close passes and frozen-station
  geometries are harder for the polynomial/N-method families.

Before using a method in production, verify convergence on a representative
arc for your orbit class and sensor geometry. All methods validate physical
plausibility (positive range, positive semi-major axis, eccentricity < 1).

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
