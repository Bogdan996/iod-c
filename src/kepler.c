#include "iod.h"
#include <math.h>

double stumpff_c(double z) {
    if (z > 0.0) {
        return (1.0 - cos(sqrt(z))) / z;
    } else if (z < 0.0) {
        return (1.0 - cosh(sqrt(-z))) / z;
    } else {
        return 0.5;
    }
}

double stumpff_s(double z) {
    if (z > 0.0) {
        return (sqrt(z) - sin(sqrt(z))) / (z * sqrt(z));
    } else if (z < 0.0) {
        double sz = sqrt(-z);
        return (sinh(sz) - sz) / ((-z) * sz);
    } else {
        return 1.0 / 6.0;
    }
}

void fg_series(double dt, double r0, double mu, double alpha,
               double* f, double* g, double* f_dot, double* g_dot) {
    double x = sqrt(mu) * dt;
    double z = alpha * x * x;

    double c = stumpff_c(z);
    double s = stumpff_s(z);

    double r = r0;
    double y = r0 + (x * x * c - r0) / (1.0 + alpha * x * x * s);

    *f = 1.0 - (mu * dt * dt / (r0 * r)) * c;
    *g = dt - (1.0 / sqrt(mu)) * x * x * x * s;
    *f_dot = (sqrt(mu) / (r * r0)) * x * (z * s - 1.0);
    *g_dot = 1.0 - (mu * dt * dt / (r * r0)) * c;
}

int kepler_universal(double dt, double r0, double vr0, double alpha, double mu,
                     double* f, double* g, double* f_dot, double* g_dot) {
    if (dt == 0.0) {
        *f = 1.0; *g = 0.0;
        *f_dot = 0.0; *g_dot = 1.0;
        return 0;
    }

    /* Стартовое универсальное отклонение СО ЗНАКОМ dt (Bate/Mueller/White):
     * x ≈ sqrt(mu)*dt/a, a = 1/alpha. Беззнаковый старт 0.85*sqrt(1/alpha)
     * заводил Ньютон не на ту ветвь (расходимость/замершее распространение). */
    double x;
    if (alpha > 1e-10)
        x = sqrt(mu) * dt * alpha;
    else
        x = sqrt(mu) * dt / r0;

    double psi = 1e300;
    double tol = 1e-9 * (1.0 + fabs(sqrt(mu) * dt));
    int converged = 0;
    for (int iter = 0; iter < 50; iter++) {
        double z = alpha * x * x;
        double c = stumpff_c(z);
        double s = stumpff_s(z);

        double r = r0 + vr0 * sqrt(mu) * x * x * c + (mu / r0) * x * x * x * s;
        if (r < 0.0) return -1;

        psi = sqrt(mu) * dt - (r0 * vr0 / sqrt(mu)) * x * x * c
                   - (1.0 - alpha * r0) * x * x * x * s - r * x;
        if (fabs(psi) < tol) { converged = 1; break; }
        double psi_prime = r0 * vr0 / sqrt(mu) * x * (1.0 - alpha * x * x * s)
                         + (1.0 - alpha * r0) * x * x * c + r;

        if (fabs(psi_prime) < 1e-15) return -1;

        double dx = -psi / psi_prime;
        x += dx;
        if (fabs(dx) < 1e-12 * fabs(x) + 1e-12) {
            /* шаг замер — проверить саму невязку, а не верить шагу */
            continue;
        }
    }
    if (!converged) return -1;

    double z = alpha * x * x;
    double c = stumpff_c(z);
    double s = stumpff_s(z);

    double r = r0 + vr0 * sqrt(mu) * x * x * c + (mu / r0) * x * x * x * s;

    *f = 1.0 - (mu * x * x / r0) * c;
    *g = dt - (1.0 / sqrt(mu)) * x * x * x * s;
    *f_dot = (sqrt(mu) / (r * r0)) * x * (z * s - 1.0);
    *g_dot = 1.0 - (mu * x * x / r) * c;

    return 0;
}

void rv_to_keplerian(const vec3_t* r, const vec3_t* v, double mu, keplerian_t* kep) {
    vec3_t h;
    vec3_cross(r, v, &h);
    double h_norm = vec3_norm(&h);

    vec3_t n;
    n.x = -h.y; n.y = h.x; n.z = 0.0;
    double n_norm = vec3_norm(&n);

    double r_norm = vec3_norm(r);
    double v2 = vec3_dot(v, v);

    double e_vec_x = (v2 / mu - 1.0 / r_norm) * r->x - (vec3_dot(r, v) / mu) * v->x;
    double e_vec_y = (v2 / mu - 1.0 / r_norm) * r->y - (vec3_dot(r, v) / mu) * v->y;
    double e_vec_z = (v2 / mu - 1.0 / r_norm) * r->z - (vec3_dot(r, v) / mu) * v->z;
    kep->e = sqrt(e_vec_x * e_vec_x + e_vec_y * e_vec_y + e_vec_z * e_vec_z);

    double eps = v2 / 2.0 - mu / r_norm;
    if (fabs(eps) > 1e-15) {
        kep->a = -mu / (2.0 * eps);
    } else {
        kep->a = 1e10;
    }

    kep->i = acos(h.z / h_norm);

    if (n_norm > 1e-12) {
        kep->raan = acos(n.x / n_norm);
        if (n.y < 0.0) kep->raan = 2.0 * IOD_PI - kep->raan;
    } else {
        kep->raan = 0.0;
    }

    if (kep->e > 1e-12) {
        double edotn = (e_vec_x * n.x + e_vec_y * n.y) / (kep->e * n_norm);
        edotn = fmax(-1.0, fmin(1.0, edotn));
        kep->argp = acos(edotn);
        if (e_vec_z < 0.0) kep->argp = 2.0 * IOD_PI - kep->argp;
    } else {
        kep->argp = 0.0;
    }

    double edotr = (e_vec_x * r->x + e_vec_y * r->y + e_vec_z * r->z) / (kep->e * r_norm);
    edotr = fmax(-1.0, fmin(1.0, edotr));
    kep->nu = acos(edotr);
    if (vec3_dot(r, v) < 0.0) kep->nu = 2.0 * IOD_PI - kep->nu;

    kep->epoch = 0.0;
}

int validate_keplerian(const keplerian_t* kep) {
    if (kep->a < 0.0) return IOD_ERR_NEGATIVE_SMA;
    if (kep->e < 0.0 || kep->e >= 1.0) return IOD_ERR_ECCENTRICITY;
    if (kep->i < 0.0 || kep->i > IOD_PI) return -1;
    double rp = kep->a * (1.0 - kep->e);
    if (rp < IOD_EARTH_RADIUS) return -1;
    return IOD_SUCCESS;
}
