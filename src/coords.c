#include "iod.h"
#include <math.h>

void azel_to_unit_vector(double az, double el, vec3_t *los) {
    double cos_el = cos(el);
    los->x = cos_el * sin(az);
    los->y = cos_el * cos(az);
    los->z = sin(el);
}

void topo_to_eci(const vec3_t *station_eci, const vec3_t *los, double range,
                 vec3_t *result) {
    result->x = station_eci->x + range * los->x;
    result->y = station_eci->y + range * los->y;
    result->z = station_eci->z + range * los->z;
}

double angular_separation(const vec3_t *a, const vec3_t *b) {
    double dot = vec3_dot(a, b);
    double na = vec3_norm(a);
    double nb = vec3_norm(b);
    double cos_theta = dot / (na * nb);
    cos_theta = fmax(-1.0, fmin(1.0, cos_theta));
    return acos(cos_theta);
}

const char *iod_status_string(iod_status_t status) {
    switch (status) {
        case IOD_SUCCESS:
            return "Success";
        case IOD_ERR_COMPLEX_ROOTS:
            return "Complex roots";
        case IOD_ERR_NO_REAL_SOLUTION:
            return "No real solution";
        case IOD_ERR_SINGULAR_MATRIX:
            return "Singular matrix";
        case IOD_ERR_NEGATIVE_RANGE:
            return "Negative range";
        case IOD_ERR_NEGATIVE_SMA:
            return "Negative semi-major axis";
        case IOD_ERR_ECCENTRICITY:
            return "Invalid eccentricity";
        case IOD_ERR_TOO_FEW_OBS:
            return "Too few observations";
        case IOD_ERR_SMALL_ARC:
            return "Arc too small";
        case IOD_ERR_ITERATIONS:
            return "Iteration limit exceeded";
        case IOD_ERR_TIMEOUT:
            return "Timeout";
        case IOD_ERR_UNKNOWN:
            return "Unknown error";
        default:
            return "Invalid status code";
    }
}
