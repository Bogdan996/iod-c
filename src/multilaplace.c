#include "iod.h"
#include <math.h>
#include <string.h>

/* polynomial fit order 2: y = c0 + c1*t + c2*t^2 */
static void polyfit2(const double *t, const double *y, int n, double *c0,
                     double *c1, double *c2) {
    double S0 = n, S1 = 0, S2 = 0, S3 = 0, S4 = 0, SY0 = 0, SY1 = 0, SY2 = 0;
    for (int i = 0; i < n; i++) {
        double ti = t[i], yi = y[i];
        double t2 = ti * ti, t3 = t2 * ti, t4 = t3 * ti;
        S1 += ti;
        S2 += t2;
        S3 += t3;
        S4 += t4;
        SY0 += yi;
        SY1 += yi * ti;
        SY2 += yi * t2;
    }
    double A[3][3] = {{S0, S1, S2}, {S1, S2, S3}, {S2, S3, S4}};
    double B[3] = {SY0, SY1, SY2};
    // solve 3x3 via Cramer's or Gaussian
    double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                 A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                 A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    if (fabs(det) < 1e-12) {
        *c0 = 0;
        *c1 = 0;
        *c2 = 0;
        return;
    }
    double inv[3][3];
    double invdet = 1 / det;
    inv[0][0] = (A[1][1] * A[2][2] - A[1][2] * A[2][1]) * invdet;
    inv[0][1] = (A[0][2] * A[2][1] - A[0][1] * A[2][2]) * invdet;
    inv[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) * invdet;
    inv[1][0] = (A[1][2] * A[2][0] - A[1][0] * A[2][2]) * invdet;
    inv[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) * invdet;
    inv[1][2] = (A[0][2] * A[1][0] - A[0][0] * A[1][2]) * invdet;
    inv[2][0] = (A[1][0] * A[2][1] - A[1][1] * A[2][0]) * invdet;
    inv[2][1] = (A[0][1] * A[2][0] - A[0][0] * A[2][1]) * invdet;
    inv[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) * invdet;
    *c0 = inv[0][0] * B[0] + inv[0][1] * B[1] + inv[0][2] * B[2];
    *c1 = inv[1][0] * B[0] + inv[1][1] * B[1] + inv[1][2] * B[2];
    *c2 = inv[2][0] * B[0] + inv[2][1] * B[1] + inv[2][2] * B[2];
}

static double poly_eval2(double c0, double c1, double c2, double t) {
    return c0 + c1 * t + c2 * t * t;
}

static double poly_deriv1(double c1, double c2, double t) {
    return c1 + 2 * c2 * t;
}

static double poly_deriv2(double c2) {
    return 2 * c2;
}

static double det3_arr(const double a[3], const double b[3],
                       const double c[3]) {
    return a[0] * (b[1] * c[2] - b[2] * c[1]) -
           a[1] * (b[0] * c[2] - b[2] * c[0]) +
           a[2] * (b[0] * c[1] - b[1] * c[0]);
}

/* rv2coe helper (same as in doubleR) */
static void rv2coe_ml(const double rv[6], double mu, double ele[6]) {
    double r[3] = {rv[0], rv[1], rv[2]}, v[3] = {rv[3], rv[4], rv[5]};
    double rnorm = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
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
    double ev[3] = {(v2 / mu - 1 / rnorm) * r[0] - rdotv / mu * v[0],
                    (v2 / mu - 1 / rnorm) * r[1] - rdotv / mu * v[1],
                    (v2 / mu - 1 / rnorm) * r[2] - rdotv / mu * v[2]};
    double ecc = sqrt(ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]);
    double inc = acos(fmax(-1, fmin(1, h[2] / hnorm)));
    double a = 1 / (2 / rnorm - v2 / mu);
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
        double cross = (h[0] * (r[1] * n[2] - r[2] * n[1]) +
                        h[1] * (r[2] * n[0] - r[0] * n[2]) +
                        h[2] * (r[0] * n[1] - r[1] * n[0])) /
                       hnorm;
        double c = n[0] * r[0] + n[1] * r[1];
        c /= nnorm * rnorm;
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

static double poly8(double r, double a, double b, double c) {
    return r * r * r * r * r * r * r * r + a * r * r * r * r * r * r +
           b * r * r * r + c;
}

static double poly8_deriv(double r, double a, double b) {
    return 8 * r * r * r * r * r * r * r + 6 * a * r * r * r * r * r +
           3 * b * r * r;
}

iod_status_t iod_multilaplace(const azel_t obs[], const vec3_t site[], int n,
                              double mu, orbit_state_t *result) {
    if (n < 3) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n > 361) {
        n = 361;
    }
    // t_ centered at mid
    double t_mid = obs[n / 2].timestamp;
    double t_[361];
    for (int i = 0; i < n; i++) {
        t_[i] = obs[i].timestamp - t_mid;
    }
    // fit los and site order 2
    double losx[361], losy[361], losz[361], sitex[361], sitey[361], sitez[361];
    for (int i = 0; i < n; i++) {
        // los from azel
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
        vec3_t los = {sez_x * south.x + sez_y * east.x + sez_z * z.x,
                      sez_x * south.y + sez_y * east.y + sez_z * z.y,
                      sez_x * south.z + sez_y * east.z + sez_z * z.z};
        double nn = vec3_norm(&los);
        losx[i] = los.x / nn;
        losy[i] = los.y / nn;
        losz[i] = los.z / nn;
        sitex[i] = site[i].x;
        sitey[i] = site[i].y;
        sitez[i] = site[i].z;
    }
    double c0x, c1x, c2x, c0y, c1y, c2y, c0z, c1z, c2z;
    double s0x, s1x, s2x, s0y, s1y, s2y, s0z, s1z, s2z;
    polyfit2(t_, losx, n, &c0x, &c1x, &c2x);
    polyfit2(t_, losy, n, &c0y, &c1y, &c2y);
    polyfit2(t_, losz, n, &c0z, &c1z, &c2z);
    polyfit2(t_, sitex, n, &s0x, &s1x, &s2x);
    polyfit2(t_, sitey, n, &s0y, &s1y, &s2y);
    polyfit2(t_, sitez, n, &s0z, &s1z, &s2z);
    double t2 = 0;
    double los2[3] = {poly_eval2(c0x, c1x, c2x, t2),
                      poly_eval2(c0y, c1y, c2y, t2),
                      poly_eval2(c0z, c1z, c2z, t2)};
    double los2_d1[3] = {poly_deriv1(c1x, c2x, t2), poly_deriv1(c1y, c2y, t2),
                         poly_deriv1(c1z, c2z, t2)};
    double los2_d2[3] = {poly_deriv2(c2x), poly_deriv2(c2y), poly_deriv2(c2z)};
    double R2[3] = {poly_eval2(s0x, s1x, s2x, t2),
                    poly_eval2(s0y, s1y, s2y, t2),
                    poly_eval2(s0z, s1z, s2z, t2)};
    double R2_d1[3] = {poly_deriv1(s1x, s2x, t2), poly_deriv1(s1y, s2y, t2),
                       poly_deriv1(s1z, s2z, t2)};
    double R2_d2[3] = {poly_deriv2(s2x), poly_deriv2(s2y), poly_deriv2(s2z)};
    // determinants
    double D1 = det3_arr(los2, los2_d1, R2_d2);
    double D2 = det3_arr(los2, los2_d1, R2);
    double D3 = det3_arr(los2, R2_d2, los2_d2);
    double D4 = det3_arr(los2, R2, los2_d2);
    double D = 2 * det3_arr(los2, los2_d1, los2_d2);
    if (fabs(D) < 1e-12) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    double A = -2 * D1 / D;
    double B = -2 * mu * D2 / D;
    double Cdot = los2[0] * R2[0] + los2[1] * R2[1] + los2[2] * R2[2];
    double R2n2 = R2[0] * R2[0] + R2[1] * R2[1] + R2[2] * R2[2];
    double a = -(A * A + 2 * A * Cdot + R2n2);
    double b = -2 * B * (A + Cdot);
    double c = -B * B;
    // solve r^8 + a r^6 + b r^3 + c =0 for r>0
    // scan for sign changes in [RE, 10*RE]
    double roots[8];
    int nroots = 0;
    double r_prev = IOD_EARTH_RADIUS, p_prev = poly8(r_prev, a, b, c);
    for (double r = IOD_EARTH_RADIUS + 100; r <= 10 * IOD_EARTH_RADIUS;
         r += 100) {
        double p = poly8(r, a, b, c);
        if (p == 0) {
            if (nroots < 8) {
                roots[nroots++] = r;
            }
        } else if (p_prev * p < 0) {
            // bisection
            double lo = r_prev, hi = r, pmid;
            for (int it = 0; it < 50; it++) {
                double mid = (lo + hi) / 2;
                pmid = poly8(mid, a, b, c);
                if (p_prev * pmid <= 0) {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            double rmid = (lo + hi) / 2;
            // Newton refine
            for (int it = 0; it < 20; it++) {
                double pr = poly8(rmid, a, b, c);
                double dpr = poly8_deriv(rmid, a, b);
                if (fabs(dpr) < 1e-12) {
                    break;
                }
                double dr = -pr / dpr;
                rmid += dr;
                if (fabs(dr) < 1e-6) {
                    break;
                }
            }
            if (rmid > IOD_EARTH_RADIUS && rmid < 10 * IOD_EARTH_RADIUS &&
                nroots < 8) {
                // check duplicate
                int dup = 0;
                for (int k = 0; k < nroots; k++) {
                    if (fabs(roots[k] - rmid) < 1) {
                        dup = 1;
                    }
                }
                if (!dup) {
                    roots[nroots++] = rmid;
                }
            }
        }
        r_prev = r;
        p_prev = p;
    }
    if (nroots == 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    // for each root, compute rv and pick best (smallest residual vs all obs)
    double best_rms = 1e99;
    double best_rv[6] = {0};
    int found = 0;
    for (int ri = 0; ri < nroots; ri++) {
        double r2 = roots[ri];
        double rho2 = -2 * (D1 / D + mu / (r2 * r2 * r2) * D2 / D);
        double rho2_d1 = -(D3 / D + mu / (r2 * r2 * r2) * D4 / D);
        if (rho2 <= 0) {
            continue;
        }
        double r2_vec[3] = {R2[0] + rho2 * los2[0], R2[1] + rho2 * los2[1],
                            R2[2] + rho2 * los2[2]};
        double v2_vec[3] = {rho2_d1 * los2[0] + rho2 * los2_d1[0] + R2_d1[0],
                            rho2_d1 * los2[1] + rho2 * los2_d1[1] + R2_d1[1],
                            rho2_d1 * los2[2] + rho2 * los2_d1[2] + R2_d1[2]};
        double rv[6] = {r2_vec[0], r2_vec[1], r2_vec[2],
                        v2_vec[0], v2_vec[1], v2_vec[2]};
        // sanity check: the candidate state must lie within [R_E, 10 R_E]
        double rnorm = sqrt(rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]);
        if (rnorm < IOD_EARTH_RADIUS || rnorm > 10 * IOD_EARTH_RADIUS) {
            continue;
        }
        double vnorm2 = rv[3] * rv[3] + rv[4] * rv[4] + rv[5] * rv[5];
        double h[3] = {r2_vec[1] * v2_vec[2] - r2_vec[2] * v2_vec[1],
                       r2_vec[2] * v2_vec[0] - r2_vec[0] * v2_vec[2],
                       r2_vec[0] * v2_vec[1] - r2_vec[1] * v2_vec[0]};
        double h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2];
        double eps = vnorm2 / 2 - mu / rnorm;
        double a_sma = fabs(eps) > 1e-12 ? -mu / (2 * eps) : 1e10;
        if (a_sma <= 0) {
            continue;
        }
        double ecc_cand = sqrt(fmax(0, 1 - h2 / (mu * a_sma)));
        if (ecc_cand >= 1) {
            continue;  // only elliptical for now
        }
        /* Отбор корня ПО ПОЛНОЙ угловой невязке дуги: распространяем r2,v2 из
         * t_mid во все наблюдения и суммируем невязку az/el. Прежняя эвристика
         * "минимальный |r|" брала неверный корень на коротких дугах с пиком у
         * зенита, где несколько корней полинома 8-й степени согласуются с
         * центральным квадратичным фитом. */
        vec3_t rr = {r2_vec[0], r2_vec[1], r2_vec[2]};
        vec3_t vv = {v2_vec[0], v2_vec[1], v2_vec[2]};
        double res = iodx_total_res2(&rr, &vv, t_mid, obs, site, n, mu);
        if (!found || res < best_rms) {
            best_rms = res;
            for (int k = 0; k < 6; k++) {
                best_rv[k] = rv[k];
            }
            found = 1;
        }
    }
    if (!found) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    /* Финальная доводка по всем наблюдениям: многочленный корень 8-й степени
     * и квадратичный фит LOS/сайта дают ошибку, ограниченную точностью фита;
     * 6-мерный LM по исходным наблюдениям её снимает. */
    vec3_t rr_ref = {best_rv[0], best_rv[1], best_rv[2]};
    vec3_t vv_ref = {best_rv[3], best_rv[4], best_rv[5]};
    iodx_refine_ls(&rr_ref, &vv_ref, t_mid, obs, site, n, mu, 30);
    best_rv[0] = rr_ref.x;
    best_rv[1] = rr_ref.y;
    best_rv[2] = rr_ref.z;
    best_rv[3] = vv_ref.x;
    best_rv[4] = vv_ref.y;
    best_rv[5] = vv_ref.z;
    double ele[6];
    rv2coe_ml(best_rv, mu, ele);
    // convert to r,v at t2
    double ae = ele[0], ecc = ele[1], inc = ele[2], raan = ele[3],
           argp = ele[4], nu = ele[5];
    double p = ae * (1 - ecc * ecc);
    double r = p / (1 + ecc * cos(nu));
    double arglat = argp + nu;
    double sarg = sin(arglat), carg = cos(arglat);
    double c4 = sqrt(mu / p);
    double c5 = ecc * cos(argp) + carg;
    double c6 = ecc * sin(argp) + sarg;
    double sinc = sin(inc), cinc = cos(inc);
    double sraan = sin(raan), craan = cos(raan);
    double rv2[6];
    rv2[0] = r * (craan * carg - sraan * cinc * sarg);
    rv2[1] = r * (sraan * carg + cinc * sarg * craan);
    rv2[2] = r * sinc * sarg;
    rv2[3] = -c4 * (craan * c6 + sraan * cinc * c5);
    rv2[4] = -c4 * (sraan * c6 - craan * cinc * c5);
    rv2[5] = c4 * c5 * sinc;
    result->position.x = rv2[0];
    result->position.y = rv2[1];
    result->position.z = rv2[2];
    result->velocity.x = rv2[3];
    result->velocity.y = rv2[4];
    result->velocity.z = rv2[5];
    result->epoch = t_mid;
    double rn = sqrt(rv2[0] * rv2[0] + rv2[1] * rv2[1] + rv2[2] * rv2[2]);
    if (rn < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    return IOD_SUCCESS;
}
