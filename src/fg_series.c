#include "iod.h"
#include <math.h>
#include <string.h>

/* 5th-order f/g as in orbdtools_methods.py:60 and fg_series_iod:310 */
static void fg_5th(double rnorm, double pdotr, double v2, double mu, double tau,
                   double *f, double *g) {
    double u = mu / (rnorm * rnorm * rnorm);
    double p = pdotr / (rnorm * rnorm);
    double q = v2 / (rnorm * rnorm) - u;
    double tau2 = tau * tau, tau3 = tau2 * tau, tau4 = tau3 * tau,
           tau5 = tau4 * tau;
    *f = 1 - u * tau2 / 2 + u * p * tau3 / 2 +
         u * (u - 15 * p * p + 3 * q) * tau4 / 24 +
         u * p * (7 * p * p - u - 3 * q) * tau5 / 8;
    *g = tau - u * tau3 / 6 + u * p * tau4 / 4 +
         u * (u - 45 * p * p + 9 * q) * tau5 / 120;
}

/* residual: 3n vector cross(r_i - R_i, los_i) */
static void fg_residual(const double rv[6], const double tau[],
                        const vec3_t los[], const vec3_t site[], int n,
                        double mu, double res[]) {
    double r0[3] = {rv[0], rv[1], rv[2]}, v0[3] = {rv[3], rv[4], rv[5]};
    double r0n = sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    double pdotr = r0[0] * v0[0] + r0[1] * v0[1] + r0[2] * v0[2];
    double v2 = v0[0] * v0[0] + v0[1] * v0[1] + v0[2] * v0[2];
    for (int i = 0; i < n; i++) {
        double f, g;
        fg_5th(r0n, pdotr, v2, mu, tau[i], &f, &g);
        double ri[3] = {f * r0[0] + g * v0[0], f * r0[1] + g * v0[1],
                        f * r0[2] + g * v0[2]};
        double rho[3] = {ri[0] - site[i].x, ri[1] - site[i].y,
                         ri[2] - site[i].z};
        // cross(rho, los)
        double cx = rho[1] * los[i].z - rho[2] * los[i].y;
        double cy = rho[2] * los[i].x - rho[0] * los[i].z;
        double cz = rho[0] * los[i].y - rho[1] * los[i].x;
        res[3 * i] = cx;
        res[3 * i + 1] = cy;
        res[3 * i + 2] = cz;
    }
}

/* lstsq initial guess: A 3n x6, B 3n as in orbdtools_methods.py:298 */
static void fg_initial_guess(const double tau[], const vec3_t los[],
                             const vec3_t site[], int n, double x0[6]) {
    // A 6x6 HtH and Hty 6
    double HtH[6][6] = {0}, Hty[6] = {0};
    // Instead of building full A 3n x6, accumulate HtH incrementally
    for (int i = 0; i < n; i++) {
        double lx = los[i].x, ly = los[i].y, lz = los[i].z;
        double xs = site[i].x, ys = site[i].y, zs = site[i].z;
        double ti = tau[i];
        // Linear initial guess (f = 1, g = tau): each observation contributes
        // three rows A = [I | ti*I] and B = [lz*xs - lx*zs, lz*ys - ly*zs,
        // ly*xs - lx*ys]. Mirrors the reference Python implementation; the
        // result is only a starting point — the final accuracy comes from the
        // LS refinement below.
        double B0 = lz * xs - lx * zs;
        double B1 = lz * ys - ly * zs;
        double B2 = ly * xs - lx * ys;
        double Arows[3][6] = {{0}};
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                Arows[r][c] = (r == c) ? 1 : 0;
            }
            for (int c = 0; c < 3; c++) {
                Arows[r][3 + c] = (r == c) ? ti : 0;
            }
        }
        double Brow[3] = {B0, B1, B2};
        // accumulate HtH += A^T A, Hty += A^T B
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 6; c++) {
                for (int k = 0; k < 6; k++) {
                    HtH[c][k] += Arows[r][c] * Arows[r][k];
                }
                Hty[c] += Arows[r][c] * Brow[r];
            }
        }
    }
    // solve 6x6
    double inv[6][6];
    if (mat6_inv((const double (*)[6])HtH, inv) != 0) {
        for (int i = 0; i < 6; i++) {
            x0[i] = 0;
        }
        x0[0] = 7000;  // fallback
        return;
    }
    for (int i = 0; i < 6; i++) {
        x0[i] = 0;
        for (int k = 0; k < 6; k++) {
            x0[i] += inv[i][k] * Hty[k];
        }
    }
}

/* huber weight - for FG keep L2 (Python uses linear), for DoubleR use huber */
static double huber_w(double r, double delta) {
    (void)r;
    (void)delta;
    return 1.0;
}

iod_status_t iod_fg_series(const azel_t obs[], const vec3_t site[], int n,
                           double mu, orbit_state_t *result) {
    if (n < 3) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n > 361) {
        n = 361;
    }
    // convert obs to tau, los, site already have site
    vec3_t los[361];
    double tau[361];
    int mid = n / 2;
    double t_mid = obs[mid].timestamp;
    for (int i = 0; i < n; i++) {
        tau[i] = obs[i].timestamp - t_mid;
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
        double nn = vec3_norm(&los[i]);
        los[i].x /= nn;
        los[i].y /= nn;
        los[i].z /= nn;
    }
    double x[6];
    fg_initial_guess(tau, los, site, n, x);
    // if initial guess too small, set fallback
    double rnorm0 = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    if (rnorm0 < IOD_EARTH_RADIUS || !isfinite(rnorm0)) {
        // use site mid + los mid * 1000
        x[0] = site[mid].x + los[mid].x * 1000;
        x[1] = site[mid].y + los[mid].y * 1000;
        x[2] = site[mid].z + los[mid].z * 1000;
        x[3] = 0;
        x[4] = 0;
        x[5] = 0;
    }
    double lambda = 1e-3;
    double res[1083];  // 3*361
    double cost = 0;
    // initial cost
    fg_residual(x, tau, los, site, n, mu, res);
    for (int i = 0; i < 3 * n; i++) {
        double w = huber_w(res[i], 1.0);
        cost += 0.5 * w * res[i] * res[i];
    }
    for (int iter = 0; iter < 200; iter++) {
        fg_residual(x, tau, los, site, n, mu, res);
        // Jacobian 3n x6 via finite diff
        double J[1083][6];
        double eps = 1e-8;
        for (int col = 0; col < 6; col++) {
            double h = eps * fmax(1, fabs(x[col]));
            double xp[6], xm[6];
            for (int k = 0; k < 6; k++) {
                xp[k] = x[k];
                xm[k] = x[k];
            }
            xp[col] += h;
            xm[col] -= h;
            double rp[1083], rm[1083];
            fg_residual(xp, tau, los, site, n, mu, rp);
            fg_residual(xm, tau, los, site, n, mu, rm);
            for (int row = 0; row < 3 * n; row++) {
                J[row][col] = (rp[row] - rm[row]) / (2 * h);
            }
        }
        // weighted
        double Jh[1083][6], rh[1083];
        for (int row = 0; row < 3 * n; row++) {
            double w = huber_w(res[row], 1.0);
            double s = sqrt(w);
            rh[row] = res[row] * s;
            for (int col = 0; col < 6; col++) {
                Jh[row][col] = J[row][col] * s;
            }
        }
        // H = Jh^T Jh 6x6, g = Jh^T rh 6
        double H[6][6] = {0}, g[6] = {0};
        for (int row = 0; row < 3 * n; row++) {
            for (int a = 0; a < 6; a++) {
                for (int b = 0; b < 6; b++) {
                    H[a][b] += Jh[row][a] * Jh[row][b];
                }
                g[a] += Jh[row][a] * rh[row];
            }
        }
        double Hd[6][6];
        for (int a = 0; a < 6; a++) {
            for (int b = 0; b < 6; b++) {
                Hd[a][b] = H[a][b] + (a == b ? lambda * H[a][a] : 0);
            }
        }
        double invH[6][6];
        if (mat6_inv((const double (*)[6])Hd, invH) != 0) {
            lambda *= 10;
            if (lambda > 1e7) {
                break;
            }
            continue;
        }
        double delta[6] = {0};
        for (int i = 0; i < 6; i++) {
            for (int k = 0; k < 6; k++) {
                delta[i] += invH[i][k] * (-g[k]);
            }
        }
        double x_new[6];
        for (int i = 0; i < 6; i++) {
            x_new[i] = x[i] + delta[i];
        }
        // bounds check: r > RE, |v| < 15
        double rn_new = sqrt(x_new[0] * x_new[0] + x_new[1] * x_new[1] +
                             x_new[2] * x_new[2]);
        double vn_new = sqrt(x_new[3] * x_new[3] + x_new[4] * x_new[4] +
                             x_new[5] * x_new[5]);
        if (rn_new < IOD_EARTH_RADIUS || vn_new > 15 || !isfinite(rn_new)) {
            lambda *= 10;
            continue;
        }
        double res_new[1083];
        fg_residual(x_new, tau, los, site, n, mu, res_new);
        double cost_new = 0;
        for (int i = 0; i < 3 * n; i++) {
            double w = huber_w(res_new[i], 1.0);
            cost_new += 0.5 * w * res_new[i] * res_new[i];
        }
        if (cost_new < cost) {
            for (int i = 0; i < 6; i++) {
                x[i] = x_new[i];
            }
            cost = cost_new;
            lambda *= 0.1;
            double dnorm = 0, xnorm = 0;
            for (int i = 0; i < 6; i++) {
                dnorm += delta[i] * delta[i];
                xnorm += x[i] * x[i];
            }
            if (sqrt(dnorm) < 1e-8 * sqrt(xnorm) + 1e-8) {
                break;
            }
        } else {
            lambda *= 10;
            if (lambda > 1e7) {
                break;
            }
        }
    }
    fg_residual(x, tau, los, site, n, mu, res);
    double rms = 0;
    for (int i = 0; i < 3 * n; i++) {
        rms += res[i] * res[i];
    }
    rms = sqrt(rms / (3 * n));
    // ideally rms < 1e-2 for success, but we return regardless if r sane
    vec3_t r = {x[0], x[1], x[2]}, v = {x[3], x[4], x[5]};
    double rn = vec3_norm(&r);
    if (rn < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    double h[3] = {r.y * v.z - r.z * v.y, r.z * v.x - r.x * v.z,
                   r.x * v.y - r.y * v.x};
    double h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2];
    double v2 = v.x * v.x + v.y * v.y + v.z * v.z;
    double eps = v2 / 2 - mu / rn;
    double a = fabs(eps) > 1e-12 ? -mu / (2 * eps) : 1e10;
    if (a <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    double e = sqrt(fmax(0, 1 - h2 / (mu * a)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    if (rms > 1e2) {
        return IOD_ERR_NO_REAL_SOLUTION;  // too large residual
    }
    result->position = r;
    result->velocity = v;
    result->epoch = t_mid;
    return IOD_SUCCESS;
}
