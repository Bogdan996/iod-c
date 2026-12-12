#include "iod.h"
#include <stdio.h>
#include <math.h>

static const azel_t leo_obs[3] = {
    {0.0, 45.0 * IOD_DEG2RAD, 25.0 * IOD_DEG2RAD},
    {10.0, 47.5 * IOD_DEG2RAD, 32.0 * IOD_DEG2RAD},
    {20.0, 50.0 * IOD_DEG2RAD, 30.0 * IOD_DEG2RAD}};

static const vec3_t leo_sta[3] = {{4200.0, 2500.0, 4600.0},
                                  {4195.0, 2508.0, 4603.0},
                                  {4190.0, 2516.0, 4606.0}};

typedef iod_status_t (*iod_func_t)(const azel_t[3], const vec3_t[3], double,
                                   orbit_state_t *);

static const struct {
    const char *name;
    iod_func_t func;
} methods[] = {
    {"Gauss", iod_gauss},
    {"Gooding", iod_gooding},
    {"Laplace", iod_laplace},
    {"Escobal", iod_escobal},
};

#define NMETHODS (sizeof(methods) / sizeof(methods[0]))

int main(void) {
    printf("=== IOD Methods Test Suite ===\n\n");

    int total_passed = 0, total_failed = 0;

    for (size_t i = 0; i < NMETHODS; i++) {
        printf("--- %s ---\n", methods[i].name);

        orbit_state_t result;
        iod_status_t status =
            methods[i].func(leo_obs, leo_sta, IOD_MU_EARTH, &result);

        printf("  Status: %d (%s)\n", status, iod_status_string(status));

        if (status == IOD_SUCCESS) {
            double r_norm = vec3_norm(&result.position);
            double v_norm = vec3_norm(&result.velocity);

            keplerian_t kep;
            rv_to_keplerian(&result.position, &result.velocity, IOD_MU_EARTH,
                            &kep);

            printf("  |r| = %.1f km, |v| = %.4f km/s\n", r_norm, v_norm);
            printf("  a = %.1f km, e = %.4f, i = %.1f deg\n", kep.a, kep.e,
                   kep.i * IOD_RAD2DEG);

            int valid = validate_keplerian(&kep);
            if (valid == IOD_SUCCESS && kep.a > 6000.0 && kep.a < 8000.0) {
                printf("  PASSED\n\n");
                total_passed++;
            } else {
                printf("  FAILED (invalid orbit)\n\n");
                total_failed++;
            }
        } else {
            printf("  FAILED\n\n");
            total_failed++;
        }
    }

    printf("=== Results: %d passed, %d failed ===\n", total_passed,
           total_failed);
    return total_failed;
}
