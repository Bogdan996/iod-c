#include "iod.h"
#include <math.h>
#include <string.h>

/* slant and get_a0 are in doubleR.c – we reimplement small versions here for
 * circular */
static void slant_circ(double r, const vec3_t *los, const vec3_t *R,
                       double *rho, vec3_t *rvec) {
    double Rnorm = vec3_norm(R);
    double C = 2 * vec3_dot(los, R);
    double q = C * C - 4 * (Rnorm * Rnorm - r * r);
    if (q < 0) {
        q = 0;
    }
    *rho = (-C + sqrt(q)) / 2;
    rvec->x = (*rho) * los->x + R->x;
    rvec->y = (*rho) * los->y + R->y;
    rvec->z = (*rho) * los->z + R->z;
}

static double get_a0_circ(double mu, const vec3_t los[3], const vec3_t site[3],
                          double tof) {
    double C[3];
    for (int i = 0; i < 3; i++) {
        C[i] = vec3_dot(&los[i], &site[i]);
    }
    double cmax = C[0];
    if (C[1] > cmax) {
        cmax = C[1];
    }
    if (C[2] > cmax) {
        cmax = C[2];
    }
    double rmin;
    if (cmax < 0) {
        double maxd = 0;
        for (int i = 0; i < 3; i++) {
            vec3_t proj = {site[i].x - los[i].x * C[i],
                           site[i].y - los[i].y * C[i],
                           site[i].z - los[i].z * C[i]};
            double d = vec3_norm(&proj);
            if (d > maxd) {
                maxd = d;
            }
        }
        rmin = maxd;
    } else {
        double maxr = 0;
        for (int i = 0; i < 3; i++) {
            double rn = vec3_norm(&site[i]);
            if (rn > maxr) {
                maxr = rn;
            }
        }
        rmin = maxr;
    }
    // golden section as in doubleR
    double lo = rmin, hi = rmin * 1.5;
    double phi = (sqrt(5) - 1) / 2;
    double c = hi - phi * (hi - lo), d = lo + phi * (hi - lo);
    for (int iter = 0; iter < 50; iter++) {
        double fc, fd;
        {
            vec3_t rc[3];
            for (int i = 0; i < 3; i++) {
                double rho;
                vec3_t rv;
                slant_circ(c, &los[i], &site[i], &rho, &rv);
                rc[i] = rv;
            }
            double n_c = sqrt(mu / (c * c * c));
            double dot =
                rc[0].x * rc[2].x + rc[0].y * rc[2].y + rc[0].z * rc[2].z;
            fc = fabs(dot - c * c * cos(n_c * tof));
        }
        {
            vec3_t rd[3];
            for (int i = 0; i < 3; i++) {
                double rho;
                vec3_t rv;
                slant_circ(d, &los[i], &site[i], &rho, &rv);
                rd[i] = rv;
            }
            double n_d = sqrt(mu / (d * d * d));
            double dot =
                rd[0].x * rd[2].x + rd[0].y * rd[2].y + rd[0].z * rd[2].z;
            fd = fabs(dot - d * d * cos(n_d * tof));
        }
        if (fc < fd) {
            hi = d;
        } else {
            lo = c;
        }
        c = hi - phi * (hi - lo);
        d = lo + phi * (hi - lo);
    }
    return (lo + hi) / 2;
}

/* helpers copied from doubleR.c for self-containment */
static void rv2coe_circ(const double rv[6], double mu, double ele[6]) {
    double r[3] = {rv[0], rv[1], rv[2]}, v[3] = {rv[3], rv[4], rv[5]};
    double rnorm = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    double vnorm2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    double h[3] = {r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2],
                   r[0] * v[1] - r[1] * v[0]};
    double hnorm = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
    if (hnorm < 1e-12) {
        for (int i = 0; i < 6; i++) {
            ele[i] = NAN;
        }
        return;
    }
    double n[3] = {-h[1], h[0], 0};
    double nnorm = sqrt(n[0] * n[0] + n[1] * n[1]);
    double rdotv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
    double ev[3] = {(vnorm2 / mu - 1 / rnorm) * r[0] - rdotv / mu * v[0],
                    (vnorm2 / mu - 1 / rnorm) * r[1] - rdotv / mu * v[1],
                    (vnorm2 / mu - 1 / rnorm) * r[2] - rdotv / mu * v[2]};
    double ecc = sqrt(ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]);
    double inc = acos(fmax(-1, fmin(1, h[2] / hnorm)));
    double a = 1 / (2 / rnorm - vnorm2 / mu);
    int circular = ecc < 1e-9;
    int equatorial = fabs(inc) < 1e-9;
    double raan = 0, argp = 0, nu = 0;
    if (equatorial && !circular) {
        raan = 0;
        argp = atan2(ev[1], ev[0]);
        if (argp < 0) {
            argp += 2 * IOD_PI;
        }
        double edotr =
            (ev[0] * r[0] + ev[1] * r[1] + ev[2] * r[2]) / (ecc * rnorm);
        edotr = fmax(-1, fmin(1, edotr));
        nu = acos(edotr);
        if (rdotv < 0) {
            nu = 2 * IOD_PI - nu;
        }
    } else if (!equatorial && circular) {
        raan = atan2(n[1], n[0]);
        if (raan < 0) {
            raan += 2 * IOD_PI;
        }
        argp = 0;
        double ndotr = n[0] * r[0] + n[1] * r[1];
        double cross = (r[1] * n[2] - r[2] * n[1]) * h[0] +
                       (r[2] * n[0] - r[0] * n[2]) * h[1] +
                       (r[0] * n[1] - r[1] * n[0]) * h[2];
        cross /= hnorm;
        double c = ndotr / (nnorm * rnorm);
        c = fmax(-1, fmin(1, c));
        nu = acos(c);
        if (cross < 0) {
            nu = 2 * IOD_PI - nu;
        }
    } else if (equatorial && circular) {
        raan = 0;
        argp = 0;
        nu = atan2(r[1], r[0]);
        if (nu < 0) {
            nu += 2 * IOD_PI;
        }
    } else {
        double edotr =
            (ev[0] * r[0] + ev[1] * r[1] + ev[2] * r[2]) / (ecc * rnorm);
        edotr = fmax(-1, fmin(1, edotr));
        nu = acos(edotr);
        if (rdotv < 0) {
            nu = 2 * IOD_PI - nu;
        }
        raan = acos(fmax(-1, fmin(1, n[0] / nnorm)));
        if (n[1] < 0) {
            raan = 2 * IOD_PI - raan;
        }
        double ndote = n[0] * ev[0] + n[1] * ev[1];
        double arg = acos(fmax(-1, fmin(1, ndote / (nnorm * ecc))));
        if (ev[2] < 0) {
            arg = 2 * IOD_PI - arg;
        }
        argp = arg;
    }
    ele[0] = a;
    ele[1] = ecc;
    ele[2] = inc;
    ele[3] = raan;
    ele[4] = argp;
    ele[5] = nu;
}

static void gibbs_circ(double mu, const vec3_t r123[3], double ele[6]) {
    vec3_t r1 = r123[0], r2 = r123[1], r3 = r123[2];
    double r1n = vec3_norm(&r1), r2n = vec3_norm(&r2), r3n = vec3_norm(&r3);
    vec3_t c12, c23, c31;
    vec3_cross(&r1, &r2, &c12);
    vec3_cross(&r2, &r3, &c23);
    vec3_cross(&r3, &r1, &c31);
    vec3_t N = {r1n * c23.x + r2n * c31.x + r3n * c12.x,
                r1n * c23.y + r2n * c31.y + r3n * c12.y,
                r1n * c23.z + r2n * c31.z + r3n * c12.z};
    double Nn = vec3_norm(&N);
    vec3_t D = {c12.x + c23.x + c31.x, c12.y + c23.y + c31.y,
                c12.z + c23.z + c31.z};
    double Dn = vec3_norm(&D);
    vec3_t S = {r1.x * (r2n - r3n) + r2.x * (r3n - r1n) + r3.x * (r1n - r2n),
                r1.y * (r2n - r3n) + r2.y * (r3n - r1n) + r3.y * (r1n - r2n),
                r1.z * (r2n - r3n) + r2.z * (r3n - r1n) + r3.z * (r1n - r2n)};
    vec3_t r2u = {r2.x / r2n, r2.y / r2n, r2.z / r2n};
    vec3_t Dcross;
    vec3_cross(&D, &r2u, &Dcross);
    double factor = sqrt(mu / (Nn * Dn));
    vec3_t v2 = {factor * Dcross.x + factor * S.x,
                 factor * Dcross.y + factor * S.y,
                 factor * Dcross.z + factor * S.z};
    double rv[6] = {r2.x, r2.y, r2.z, v2.x, v2.y, v2.z};
    rv2coe_circ(rv, mu, ele);
}

static void herrick_gibbs_circ(double mu, const vec3_t r123[3], double tof,
                               double tau1, double tau2, double ele[6]) {
    vec3_t r1 = r123[0], r2 = r123[1], r3 = r123[2];
    double r1n = vec3_norm(&r1), r2n = vec3_norm(&r2), r3n = vec3_norm(&r3);
    double term1 = -tau2 * (1 / (tau1 * tof) + mu / (12 * r1n * r1n * r1n));
    double term2 =
        (tau2 - tau1) * (1 / (tau1 * tau2) + mu / (12 * r2n * r2n * r2n));
    double term3 = tau1 * (1 / (tau2 * tof) + mu / (12 * r3n * r3n * r3n));
    vec3_t v2 = {term1 * r1.x + term2 * r2.x + term3 * r3.x,
                 term1 * r1.y + term2 * r2.y + term3 * r3.y,
                 term1 * r1.z + term2 * r2.z + term3 * r3.z};
    double rv[6] = {r2.x, r2.y, r2.z, v2.x, v2.y, v2.z};
    rv2coe_circ(rv, mu, ele);
}

static void gibbs_assist_circ(const vec3_t r123[3], char *method, double *nu21,
                              double *nu32, double *nu31) {
    vec3_t r1 = r123[0], r2 = r123[1], r3 = r123[2];
    double r1n = vec3_norm(&r1), r2n = vec3_norm(&r2), r3n = vec3_norm(&r3);
    vec3_t r1u = {r1.x / r1n, r1.y / r1n, r1.z / r1n},
           r2u = {r2.x / r2n, r2.y / r2n, r2.z / r2n},
           r3u = {r3.x / r3n, r3.y / r3n, r3.z / r3n};
    vec3_t c12, c23, c31;
    vec3_cross(&r1, &r2, &c12);
    vec3_cross(&r2, &r3, &c23);
    vec3_cross(&r3, &r1, &c31);
    double twopi = 2 * IOD_PI;
    double n21 = 0, n32 = 0, n31 = 0;
    if (vec3_dot(&c23, &c31) > 0) {
        n21 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r2u, &r1u))));
        n32 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r2u))));
        n31 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r1u))));
        if (c23.z > 0) {
            strcpy(method, "Gibbs");
        } else {
            strcpy(method, "Gibbs");
        }
        // actually method based on nmax, below
    } else if (vec3_dot(&c12, &c23) > 0) {
        n21 = acos(fmax(-1, fmin(1, vec3_dot(&r2u, &r1u))));
        n32 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r2u))));
        n31 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r1u))));
    } else {
        n21 = acos(fmax(-1, fmin(1, vec3_dot(&r2u, &r1u))));
        n32 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r2u))));
        n31 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r1u))));
    }
    double nmax = fmax(n21, n32);
    if (nmax * IOD_RAD2DEG < 5) {
        strcpy(method, "Herrick-Gibbs");
    } else {
        strcpy(method, "Gibbs");
    }
    *nu21 = n21;
    *nu32 = n32;
    *nu31 = n31;
}

iod_status_t iod_circular(const azel_t obs[3], const vec3_t site[3], double mu,
                          orbit_state_t *result) {
    vec3_t los[3];
    for (int i = 0; i < 3; i++) {
        double az = obs[i].azimuth, el = obs[i].elevation;
        double ce = cos(el);
        double sez_x = -ce * cos(az), sez_y = ce * sin(az), sez_z = sin(el);
        double sn = vec3_norm(&site[i]);
        vec3_t z = {site[i].x / sn, site[i].y / sn, site[i].z / sn};
        vec3_t k = {0, 0, 1}, east;
        vec3_cross(&k, &z, &east);
        double en = vec3_norm(&east);
        if (en > 1e-15) {
            east.x /= en;
            east.y /= en;
            east.z /= en;
        } else {
            east.x = 0;
            east.y = 1;
            east.z = 0;
        }
        vec3_t south;
        vec3_cross(&east, &z, &south);
        los[i].x = sez_x * south.x + sez_y * east.x + sez_z * z.x;
        los[i].y = sez_x * south.y + sez_y * east.y + sez_z * z.y;
        los[i].z = sez_x * south.z + sez_y * east.z + sez_z * z.z;
        double n = vec3_norm(&los[i]);
        los[i].x /= n;
        los[i].y /= n;
        los[i].z /= n;
    }
    double tof = obs[2].timestamp - obs[0].timestamp;
    double tau1 = obs[1].timestamp - obs[0].timestamp;
    double tau2 = obs[2].timestamp - obs[1].timestamp;
    double a = get_a0_circ(mu, los, site, tof);
    vec3_t rvec[3];
    for (int i = 0; i < 3; i++) {
        double rho;
        vec3_t rv;
        slant_circ(a, &los[i], &site[i], &rho, &rv);
        rvec[i] = rv;
    }
    char method[16];
    double nu21, nu32, nu31;
    gibbs_assist_circ(rvec, method, &nu21, &nu32, &nu31);
    double ele[6];
    if (strcmp(method, "Gibbs") == 0) {
        gibbs_circ(mu, rvec, ele);
    } else {
        herrick_gibbs_circ(mu, rvec, tof, tau1, tau2, ele);
    }
    // coe2rv
    double a_e = ele[0], ecc = ele[1], inc = ele[2], raan = ele[3],
           argp = ele[4], nu = ele[5];
    double p = a_e * (1 - ecc * ecc);
    double r = p / (1 + ecc * cos(nu));
    double arglat = argp + nu;
    double sarg = sin(arglat), carg = cos(arglat);
    double c4 = sqrt(mu / p);
    double c5 = ecc * cos(argp) + carg;
    double c6 = ecc * sin(argp) + sarg;
    double sinc = sin(inc), cinc = cos(inc);
    double sraan = sin(raan), craan = cos(raan);
    double rv[6];
    rv[0] = r * (craan * carg - sraan * cinc * sarg);
    rv[1] = r * (sraan * carg + cinc * sarg * craan);
    rv[2] = r * sinc * sarg;
    rv[3] = -c4 * (craan * c6 + sraan * cinc * c5);
    rv[4] = -c4 * (sraan * c6 - craan * cinc * c5);
    rv[5] = c4 * c5 * sinc;
    result->position.x = rv[0];
    result->position.y = rv[1];
    result->position.z = rv[2];
    result->velocity.x = rv[3];
    result->velocity.y = rv[4];
    result->velocity.z = rv[5];
    result->epoch = obs[1].timestamp;
    /* Финальная доводка по исходным 3 наблюдениям (аналогично doubleR):
     * Herrick-Gibbs на короткой дуге даёт ~0.1-0.2 км ошибки скорости;
     * LM по угловым наблюдениям доводит до машинного нуля на чистых данных. */
    iodx_refine_ls(&result->position, &result->velocity, result->epoch, obs,
                   site, 3, mu, 50);
    double rnorm = vec3_norm(&result->position);
    if (rnorm < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    if (ecc < 0 || ecc >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    if (a_e <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    return IOD_SUCCESS;
}
