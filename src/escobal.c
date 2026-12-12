#include "iod.h"
#include <math.h>

static void azel_to_los_es(double az, double el, const vec3_t* station_eci, vec3_t* los_eci) {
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

iod_status_t iod_escobal(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t* result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++)
        azel_to_los_es(obs[i].azimuth, obs[i].elevation, &station_eci[i], &L[i]);

    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau3 = obs[2].timestamp - obs[1].timestamp;

    double total_arc_deg = 0.0;
    for (int i = 0; i < 3; i++) {
        double sep = angular_separation(&L[i], &L[(i+1)%3]);
        total_arc_deg += sep * IOD_RAD2DEG;
    }
    if (total_arc_deg < 0.5) return IOD_ERR_SMALL_ARC;

    vec3_t L12, L23, L31;
    vec3_cross(&L[0], &L[1], &L12);
    vec3_cross(&L[1], &L[2], &L23);
    vec3_cross(&L[2], &L[0], &L31);

    double D0 = vec3_dot(&L[0], &L23);
    if (fabs(D0) < 1e-20) return IOD_ERR_SINGULAR_MATRIX;

    double D11 = vec3_dot(&station_eci[0], &L23);
    double D12 = vec3_dot(&station_eci[0], &L31);
    double D13 = vec3_dot(&station_eci[0], &L12);
    double D21 = vec3_dot(&station_eci[1], &L23);
    double D22 = vec3_dot(&station_eci[1], &L31);
    double D23 = vec3_dot(&station_eci[1], &L12);
    double D31 = vec3_dot(&station_eci[2], &L23);
    double D32 = vec3_dot(&station_eci[2], &L31);
    double D33 = vec3_dot(&station_eci[2], &L12);

    double r2_sq = vec3_dot(&station_eci[1], &station_eci[1]);

    for (int iter = 0; iter < 50; iter++) {
        double r2 = sqrt(r2_sq);
        double r2_cubed = r2 * r2 * r2;
        double r2_sixth = r2_cubed * r2_cubed;

        double t1_sq = tau1 * tau1;
        double t3_sq = tau3 * tau3;

        double f1 = 1.0 - 0.5 * mu * t1_sq / r2_cubed
                   + (1.0/24.0) * mu * mu * t1_sq * t1_sq / r2_sixth;
        double f3 = 1.0 - 0.5 * mu * t3_sq / r2_cubed
                   + (1.0/24.0) * mu * mu * t3_sq * t3_sq / r2_sixth;
        double g1 = tau1 - (1.0/6.0) * mu * tau1 * t1_sq / r2_cubed
                   + (1.0/120.0) * mu * mu * tau1 * t1_sq * t1_sq / r2_sixth;
        double g3 = tau3 - (1.0/6.0) * mu * tau3 * t3_sq / r2_cubed
                   + (1.0/120.0) * mu * mu * tau3 * t3_sq * t3_sq / r2_sixth;

        double denom = f1 * g3 - f3 * g1;
        if (fabs(denom) < 1e-20) return IOD_ERR_SINGULAR_MATRIX;

        double rho2 = (g3 * D12 - g1 * D32 - denom * D22) / (denom * D0);
        if (rho2 < 0.0) return IOD_ERR_NEGATIVE_RANGE;

        double rho1 = (denom * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
        double rho3 = (g3 * D13 - denom * D23 - g1 * D33) / (g1 * D0);
        if (rho1 < 0.0 || rho3 < 0.0) return IOD_ERR_NEGATIVE_RANGE;

        vec3_t r1 = {station_eci[0].x + rho1 * L[0].x,
                     station_eci[0].y + rho1 * L[0].y,
                     station_eci[0].z + rho1 * L[0].z};
        vec3_t r2v = {station_eci[1].x + rho2 * L[1].x,
                      station_eci[1].y + rho2 * L[1].y,
                      station_eci[1].z + rho2 * L[1].z};
        vec3_t r3 = {station_eci[2].x + rho3 * L[2].x,
                     station_eci[2].y + rho3 * L[2].y,
                     station_eci[2].z + rho3 * L[2].z};

        double new_r2_sq = vec3_dot(&r2v, &r2v);
        if (fabs(new_r2_sq - r2_sq) < 1e-4) {
            vec3_t v2;
            v2.x = (-f3 * r1.x + f1 * r3.x) / denom;
            v2.y = (-f3 * r1.y + f1 * r3.y) / denom;
            v2.z = (-f3 * r1.z + f1 * r3.z) / denom;

            result->position = r2v;
            result->velocity = v2;
            result->epoch = obs[1].timestamp;
            return IOD_SUCCESS;
        }
        r2_sq = new_r2_sq;
    }

    return IOD_ERR_ITERATIONS;
}


iod_status_t iod_escobal_true(const azel_t obs[3], const vec3_t station_eci[3],
                              double mu, orbit_state_t* result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++)
        azel_to_los_es(obs[i].azimuth, obs[i].elevation, &station_eci[i], &L[i]);

    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau3 = obs[2].timestamp - obs[1].timestamp;

    double total_arc_deg = 0.0;
    for (int i = 0; i < 3; i++) {
        double sep = angular_separation(&L[i], &L[(i+1)%3]);
        total_arc_deg += sep * IOD_RAD2DEG;
    }
    if (total_arc_deg < 0.5) return IOD_ERR_SMALL_ARC;

    vec3_t L12, L23, L31;
    vec3_cross(&L[0], &L[1], &L12);
    vec3_cross(&L[1], &L[2], &L23);
    vec3_cross(&L[2], &L[0], &L31);

    double D0 = vec3_dot(&L[0], &L23);
    if (fabs(D0) < 1e-20) return IOD_ERR_SINGULAR_MATRIX;

    double D11 = vec3_dot(&station_eci[0], &L23);
    double D12 = vec3_dot(&station_eci[0], &L31);
    double D13 = vec3_dot(&station_eci[0], &L12);
    double D21 = vec3_dot(&station_eci[1], &L23);
    double D22 = vec3_dot(&station_eci[1], &L31);
    double D23 = vec3_dot(&station_eci[1], &L12);
    double D31 = vec3_dot(&station_eci[2], &L23);
    double D32 = vec3_dot(&station_eci[2], &L31);
    double D33 = vec3_dot(&station_eci[2], &L12);

    double r2_sq = vec3_dot(&station_eci[1], &station_eci[1]);

    for (int iter = 0; iter < 50; iter++) {
        double r2 = sqrt(r2_sq);
        double r2_cubed = r2 * r2 * r2;
        double r2_sixth = r2_cubed * r2_cubed;

        double t1_sq = tau1 * tau1;
        double t3_sq = tau3 * tau3;

        double f1 = 1.0 - 0.5 * mu * t1_sq / r2_cubed
                   + (1.0/24.0) * mu * mu * t1_sq * t1_sq / r2_sixth;
        double f3 = 1.0 - 0.5 * mu * t3_sq / r2_cubed
                   + (1.0/24.0) * mu * mu * t3_sq * t3_sq / r2_sixth;
        double g1 = tau1 - (1.0/6.0) * mu * tau1 * t1_sq / r2_cubed
                   + (1.0/120.0) * mu * mu * tau1 * t1_sq * t1_sq / r2_sixth;
        double g3 = tau3 - (1.0/6.0) * mu * tau3 * t3_sq / r2_cubed
                   + (1.0/120.0) * mu * mu * tau3 * t3_sq * t3_sq / r2_sixth;

        double denom = f1 * g3 - f3 * g1;
        if (fabs(denom) < 1e-20) return IOD_ERR_SINGULAR_MATRIX;

        double rho2 = (g3 * D12 - g1 * D32 - denom * D22) / (denom * D0);
        if (rho2 < 0.0) return IOD_ERR_NEGATIVE_RANGE;

        double rho1 = (denom * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
        double rho3 = (g3 * D13 - denom * D23 - g1 * D33) / (g1 * D0);
        if (rho1 < 0.0 || rho3 < 0.0) return IOD_ERR_NEGATIVE_RANGE;

        vec3_t r1 = {station_eci[0].x + rho1 * L[0].x,
                     station_eci[0].y + rho1 * L[0].y,
                     station_eci[0].z + rho1 * L[0].z};
        vec3_t r2v = {station_eci[1].x + rho2 * L[1].x,
                      station_eci[1].y + rho2 * L[1].y,
                      station_eci[1].z + rho2 * L[1].z};
        vec3_t r3 = {station_eci[2].x + rho3 * L[2].x,
                     station_eci[2].y + rho3 * L[2].y,
                     station_eci[2].z + rho3 * L[2].z};

        double new_r2_sq = vec3_dot(&r2v, &r2v);
        if (fabs(new_r2_sq - r2_sq) < 1e-4) {
            vec3_t v2;
            v2.x = (-f3 * r1.x + f1 * r3.x) / denom;
            v2.y = (-f3 * r1.y + f1 * r3.y) / denom;
            v2.z = (-f3 * r1.z + f1 * r3.z) / denom;

            result->position = r2v;
            result->velocity = v2;
            result->epoch = obs[1].timestamp;
            return IOD_SUCCESS;
        }
        r2_sq = new_r2_sq;
    }

    return IOD_ERR_ITERATIONS;
}
