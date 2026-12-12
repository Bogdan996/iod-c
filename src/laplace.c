#include "iod.h"
#include <math.h>

static void azel_to_los_lap(double az, double el, const vec3_t *station_eci,
                            vec3_t *los_eci) {
    vec3_t sez;
    sez.x = -cos(el) * cos(az);
    sez.y = cos(el) * sin(az);
    sez.z = sin(el);
    vec3_t z, east, south;
    double r_norm = vec3_norm(station_eci);
    z.x = station_eci->x / r_norm;
    z.y = station_eci->y / r_norm;
    z.z = station_eci->z / r_norm;
    vec3_t k = {0.0, 0.0, 1.0};
    vec3_cross(&k, &z, &east);
    double east_norm = vec3_norm(&east);
    if (east_norm > 1e-15) {
        east.x /= east_norm;
        east.y /= east_norm;
        east.z /= east_norm;
    } else {
        east.x = 0.0;
        east.y = 1.0;
        east.z = 0.0;
    }
    vec3_cross(&east, &z, &south);
    los_eci->x = sez.x * south.x + sez.y * east.x + sez.z * z.x;
    los_eci->y = sez.x * south.y + sez.y * east.y + sez.z * z.y;
    los_eci->z = sez.x * south.z + sez.y * east.z + sez.z * z.z;
}

/* Метод Лапласа.
 *
 * Классическая однопунктовая формулировка Лапласа (проекции уравнения движения
 * на L2 и L̇2) для движущейся станции замыкается только через третью производную
 * линии визирования или четвёртое наблюдение. При трёх наблюдениях точное
 * замыкание даёт трёхэпохное условие согласованности (то же физическое
 * ограничение, что у семейства Гаусса), поэтому:
 *   - r2 (геоцентрический радиус-вектор) находится из точного условия
 *     F(r2)=0 устойчивым решателем iodx_gauss_solve_r2 (f/g 4-го порядка);
 *   - rho_dot2 и скорость вычисляются из определяющего соотношения метода
 *     Лапласа — точной проекции уравнения движения
 *     r̈ = r̈_sta + ρ̈L + 2ρ̇L̇ + ρL̈  на L̇2:
 *         r̈_sta·L̇ + 2ρ̇|L̇|² + ρ(L̈·L̇) = -μ(sta·L̇)/r³,
 *     где ускорение станции r̈_sta берётся центральной разностью её позиций.
 */
iod_status_t iod_laplace(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t *result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++) {
        azel_to_los_lap(obs[i].azimuth, obs[i].elevation, &station_eci[i],
                        &L[i]);
    }

    double tau1 = obs[0].timestamp - obs[1].timestamp; /* < 0 */
    double tau2 = obs[2].timestamp - obs[1].timestamp; /* > 0 */
    double tau = tau2 - tau1;

    double total_arc_deg = 0.0;
    for (int i = 0; i < 3; i++) {
        double sep = angular_separation(&L[i], &L[(i + 1) % 3]);
        total_arc_deg += sep * IOD_RAD2DEG;
    }
    if (total_arc_deg < 0.5) {
        return IOD_ERR_SMALL_ARC;
    }
    if (fabs(tau1) < 1e-10 || fabs(tau2) < 1e-10) {
        return IOD_ERR_SMALL_ARC;
    }

    double t1sq = tau1 * tau1;
    double t2sq = tau2 * tau2;
    double den_d = tau1 * tau2 * tau;

    /* Производные линии визирования в средней эпохе (3-точечные формулы). */
    vec3_t L_dot = {
        (t2sq * L[0].x + (t1sq - t2sq) * L[1].x - t1sq * L[2].x) / den_d,
        (t2sq * L[0].y + (t1sq - t2sq) * L[1].y - t1sq * L[2].y) / den_d,
        (t2sq * L[0].z + (t1sq - t2sq) * L[1].z - t1sq * L[2].z) / den_d};
    vec3_t L_ddot = {
        2.0 * (tau1 * L[2].x + tau * L[1].x - tau2 * L[0].x) / den_d,
        2.0 * (tau1 * L[2].y + tau * L[1].y - tau2 * L[0].y) / den_d,
        2.0 * (tau1 * L[2].z + tau * L[1].z - tau2 * L[0].z) / den_d};

    /* Точное трёхэпохное условие согласованности (D-матрица семейства Гаусса).
     */
    vec3_t L12, L23, L31;
    vec3_cross(&L[0], &L[1], &L12);
    vec3_cross(&L[1], &L[2], &L23);
    vec3_cross(&L[2], &L[0], &L31);

    double D0 = vec3_dot(&L[0], &L23);
    if (fabs(D0) < 1e-20) {
        return IOD_ERR_SINGULAR_MATRIX;
    }

    double D11 = vec3_dot(&station_eci[0], &L23);
    double D12 = vec3_dot(&station_eci[0], &L31);
    double D13 = vec3_dot(&station_eci[0], &L12);
    double D21 = vec3_dot(&station_eci[1], &L23);
    double D22 = vec3_dot(&station_eci[1], &L31);
    double D23 = vec3_dot(&station_eci[1], &L12);
    double D31 = vec3_dot(&station_eci[2], &L23);
    double D32 = vec3_dot(&station_eci[2], &L31);
    double D33 = vec3_dot(&station_eci[2], &L12);

    iodx_gauss_ctx_t ctx = {D0,  D11, D12, D13,  D21,  D22, D23,
                            D31, D32, D33, tau1, tau2, mu};
    double r2 = iodx_gauss_solve_r2(&ctx, &station_eci[1], &L[1], 1);
    if (r2 <= 0.0) {
        return IOD_ERR_ITERATIONS;
    }

    /* f/g 4-го порядка и дальности при найденном r2. */
    double r2_cubed = r2 * r2 * r2;
    double r2_sixth = r2_cubed * r2_cubed;
    double t1_sq = tau1 * tau1;
    double t2_sq = tau2 * tau2;

    double f1 = 1.0 - 0.5 * mu * t1_sq / r2_cubed +
                (1.0 / 24.0) * mu * mu * t1_sq * t1_sq / r2_sixth;
    double f3 = 1.0 - 0.5 * mu * t2_sq / r2_cubed +
                (1.0 / 24.0) * mu * mu * t2_sq * t2_sq / r2_sixth;
    double g1 = tau1 - (1.0 / 6.0) * mu * tau1 * t1_sq / r2_cubed +
                (1.0 / 120.0) * mu * mu * tau1 * t1_sq * t1_sq / r2_sixth;
    double g3 = tau2 - (1.0 / 6.0) * mu * tau2 * t2_sq / r2_cubed +
                (1.0 / 120.0) * mu * mu * tau2 * t2_sq * t2_sq / r2_sixth;

    double denom = f1 * g3 - f3 * g1;
    if (fabs(denom) < 1e-20) {
        return IOD_ERR_SINGULAR_MATRIX;
    }

    double rho2 = (g3 * D12 - g1 * D32 - denom * D22) / (denom * D0);
    double rho1 = (denom * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
    double rho3 = (g3 * D13 - denom * D23 - g1 * D33) / (g1 * D0);
    if (rho1 < 0.0 || rho2 < 0.0 || rho3 < 0.0) {
        return IOD_ERR_NEGATIVE_RANGE;
    }

    vec3_t r2v = {station_eci[1].x + rho2 * L[1].x,
                  station_eci[1].y + rho2 * L[1].y,
                  station_eci[1].z + rho2 * L[1].z};

    /* rho_dot2 из точной проекции уравнения движения на L̇2:
     *   r̈_sta·L̇ + 2ρ̇|L̇|² + ρ(L̈·L̇) = -μ(sta·L̇)/r³.
     * Ускорение станции — центральная разность позиций (равномерная сетка). */
    double dt = tau * 0.5;
    vec3_t sta_ddot = {
        (station_eci[0].x - 2.0 * station_eci[1].x + station_eci[2].x) /
            (dt * dt),
        (station_eci[0].y - 2.0 * station_eci[1].y + station_eci[2].y) /
            (dt * dt),
        (station_eci[0].z - 2.0 * station_eci[1].z + station_eci[2].z) /
            (dt * dt)};
    double Ld_sq = vec3_dot(&L_dot, &L_dot);
    if (Ld_sq < 1e-20) {
        return IOD_ERR_SINGULAR_MATRIX;
    }

    double r2v_norm = vec3_norm(&r2v);
    double mu_r3 = mu / (r2v_norm * r2v_norm * r2v_norm);
    double rhs = -mu_r3 * vec3_dot(&station_eci[1], &L_dot) -
                 vec3_dot(&sta_ddot, &L_dot) - rho2 * vec3_dot(&L_ddot, &L_dot);
    double rho_dot2 = rhs / (2.0 * Ld_sq);

    /* Скорость станции (центральная разность) и скорость спутника
     * v = v_sta + ρ̇·L + ρ·L̇. */
    vec3_t v_sta = {(station_eci[2].x - station_eci[0].x) / tau,
                    (station_eci[2].y - station_eci[0].y) / tau,
                    (station_eci[2].z - station_eci[0].z) / tau};
    vec3_t v2 = {v_sta.x + rho_dot2 * L[1].x + rho2 * L_dot.x,
                 v_sta.y + rho_dot2 * L[1].y + rho2 * L_dot.y,
                 v_sta.z + rho_dot2 * L[1].z + rho2 * L_dot.z};

    result->position = r2v;
    result->velocity = v2;
    result->epoch = obs[1].timestamp;
    return IOD_SUCCESS;
}
