#include "iod.h"
#include <math.h>

static void azel_to_los_lap(double az, double el, const vec3_t* station_eci, vec3_t* los_eci) {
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
        east.x /= east_norm; east.y /= east_norm; east.z /= east_norm;
    } else {
        east.x = 0.0; east.y = 1.0; east.z = 0.0;
    }
    vec3_cross(&east, &z, &south);
    los_eci->x = sez.x * south.x + sez.y * east.x + sez.z * z.x;
    los_eci->y = sez.x * south.y + sez.y * east.y + sez.z * z.y;
    los_eci->z = sez.x * south.z + sez.y * east.z + sez.z * z.z;
}

iod_status_t iod_laplace(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t* result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++)
        azel_to_los_lap(obs[i].azimuth, obs[i].elevation, &station_eci[i], &L[i]);

    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau2 = obs[2].timestamp - obs[1].timestamp;
    double tau = obs[2].timestamp - obs[0].timestamp;

    double total_arc_deg = 0.0;
    for (int i = 0; i < 3; i++) {
        double sep = angular_separation(&L[i], &L[(i+1)%3]);
        total_arc_deg += sep * IOD_RAD2DEG;
    }
    if (total_arc_deg < 0.5) return IOD_ERR_SMALL_ARC;
    if (fabs(tau1) < 1e-10 || fabs(tau2) < 1e-10) return IOD_ERR_SMALL_ARC;

    double t1sq = tau1 * tau1;
    double t2sq = tau2 * tau2;

    vec3_t L_dot;
    L_dot.x = (t2sq * L[0].x + (t1sq - t2sq) * L[1].x - t1sq * L[2].x) / (tau1 * tau2 * tau);
    L_dot.y = (t2sq * L[0].y + (t1sq - t2sq) * L[1].y - t1sq * L[2].y) / (tau1 * tau2 * tau);
    L_dot.z = (t2sq * L[0].z + (t1sq - t2sq) * L[1].z - t1sq * L[2].z) / (tau1 * tau2 * tau);

    vec3_t L_ddot;
    L_ddot.x = 2.0 * (tau1 * L[2].x - tau * L[1].x + tau2 * L[0].x) / (tau1 * tau2 * tau);
    L_ddot.y = 2.0 * (tau1 * L[2].y - tau * L[1].y + tau2 * L[0].y) / (tau1 * tau2 * tau);
    L_ddot.z = 2.0 * (tau1 * L[2].z - tau * L[1].z + tau2 * L[0].z) / (tau1 * tau2 * tau);

    vec3_t L_cross_Ldot;
    vec3_cross(&L[1], &L_dot, &L_cross_Ldot);
    double D = vec3_dot(&L[1], &L_cross_Ldot);

    if (fabs(D) < 1e-12) return IOD_ERR_SINGULAR_MATRIX;

    vec3_t cross_LL;
    vec3_cross(&L_dot, &L_ddot, &cross_LL);
    double D5 = vec3_dot(&L[1], &cross_LL);
    double D6 = vec3_dot(&station_eci[1], &cross_LL);

    vec3_t sta_Ldot;
    vec3_cross(&station_eci[1], &L_dot, &sta_Ldot);
    double D1 = vec3_dot(&L[1], &sta_Ldot);
    double D2 = vec3_dot(&L_dot, &sta_Ldot);

    vec3_t sta_Lddot;
    vec3_cross(&station_eci[1], &L_ddot, &sta_Lddot);
    double D3 = vec3_dot(&L[1], &sta_Lddot);
    double D4 = vec3_dot(&L_dot, &sta_Lddot);

    vec3_t L1_Lddot;
    vec3_cross(&L[1], &L_ddot, &L1_Lddot);
    double D8 = vec3_dot(&L_dot, &L1_Lddot);

    double r2_norm = sqrt(vec3_dot(&station_eci[1], &station_eci[1]));
    double rho = r2_norm + 400.0;
    double rho_dot = 0.0;

    for (int iter = 0; iter < 50; iter++) {
        vec3_t r_vec = {station_eci[1].x + rho * L[1].x,
                        station_eci[1].y + rho * L[1].y,
                        station_eci[1].z + rho * L[1].z};
        r2_norm = vec3_norm(&r_vec);
        if (r2_norm < IOD_EARTH_RADIUS * 0.5) return IOD_ERR_NEGATIVE_RANGE;

        double mu_r3 = mu / (r2_norm * r2_norm * r2_norm);

        double A = (D1 + rho * D5 + mu_r3 * D6) / D;
        double B = (D2 + rho * D8 + mu_r3 * D4 + D4) / D;
        double C = (D3 + mu_r3 * (0.5 * D)) / D + vec3_dot(&L_ddot, &L[1]) + mu_r3;

        if (fabs(C) < 1e-20) break;
        double F = rho - A + 2.0 * rho_dot * B / C;

        if (fabs(F) < 1e-6) break;
        double dF = 1.0 + 2.0 * rho_dot * B * 3.0 * mu_r3 / (r2_norm * C * C);
        if (fabs(dF) < 1e-15) break;

        double drho = -F / dF;
        drho = fmax(-0.3 * rho, fmin(0.3 * rho, drho));
        rho += drho;
        if (fabs(drho) < 1e-8) break;
    }

    if (rho < 0.0) return IOD_ERR_NEGATIVE_RANGE;

    vec3_t r_vec = {station_eci[1].x + rho * L[1].x,
                    station_eci[1].y + rho * L[1].y,
                    station_eci[1].z + rho * L[1].z};
    r2_norm = vec3_norm(&r_vec);
    double mu_r3 = mu / (r2_norm * r2_norm * r2_norm);

    double num = D1 + rho * D5 + mu_r3 * D6 - rho * D;
    double den = D2 + rho * D8 + mu_r3 * D4 + D4;
    if (fabs(den) > 1e-15)
        rho_dot = num / den;

    vec3_t v2 = {rho_dot * L[1].x + rho * L_dot.x,
                 rho_dot * L[1].y + rho * L_dot.y,
                 rho_dot * L[1].z + rho * L_dot.z};

    result->position = r_vec;
    result->velocity = v2;
    result->epoch = obs[1].timestamp;

    return IOD_SUCCESS;
}
