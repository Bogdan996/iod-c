#include "iod.h"
#include <math.h>
#include <string.h>

/* ---------- helpers ---------- */
static double getangle(double s, double c) {
    return atan2(s, c);
}

static void ehnu(double nu, double ecc, double *c, double *s) {
    double d = 1 + ecc * cos(nu);
    if (ecc < 1) {
        *c = (ecc + cos(nu)) / d;
        *s = sqrt(1 - ecc * ecc) * sin(nu) / d;
    } else {
        *c = (ecc + cos(nu)) / d;
        *s = sqrt(ecc * ecc - 1) * sin(nu) / d;
    }
}

/* slant: r in RE, los unit, R in RE, returns rho and r_vec */
static void slant_single(double r, const vec3_t *los, const vec3_t *R,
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

/* coe2rv: ele [a,ecc,inc,raan,argp,nu] in RE and rad, mu in RE^3/s^2 */
static void coe2rv_d(const double ele[6], double mu, double rv[6]) {
    double a = ele[0], ecc = ele[1], inc = ele[2], raan = ele[3], argp = ele[4],
           nu = ele[5];
    double p = a * (1 - ecc * ecc);
    double r = p / (1 + ecc * cos(nu));
    double arglat = argp + nu;
    double sarg = sin(arglat), carg = cos(arglat);
    double c4 = sqrt(mu / p);
    double c5 = ecc * cos(argp) + carg;
    double c6 = ecc * sin(argp) + sarg;
    double sinc = sin(inc), cinc = cos(inc);
    double sraan = sin(raan), craan = cos(raan);
    rv[0] = r * (craan * carg - sraan * cinc * sarg);
    rv[1] = r * (sraan * carg + cinc * sarg * craan);
    rv[2] = r * sinc * sarg;
    rv[3] = -c4 * (craan * c6 + sraan * cinc * c5);
    rv[4] = -c4 * (sraan * c6 - craan * cinc * c5);
    rv[5] = c4 * c5 * sinc;
}

/* rv2coe: rv[6] -> ele[6] in RE, rad */
static void rv2coe_d(const double rv[6], double mu, double ele[6]) {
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
        // use h for nu
        double cross = (h[0] * (r[1] * n[2] - r[2] * n[1]) +
                        h[1] * (r[2] * n[0] - r[0] * n[2]) +
                        h[2] * (r[0] * n[1] - r[1] * n[0])) /
                       hnorm;
        // circular + inclined: nu via the h-basis approximation
        nu = atan2(cross, ndotr);
        if (nu < 0) {
            nu += 2 * IOD_PI;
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

/* gibbs */
static void gibbs_d(double mu, const vec3_t r123[3], double ele[6]) {
    vec3_t r1 = r123[0], r2 = r123[1], r3 = r123[2];
    double r1n = vec3_norm(&r1), r2n = vec3_norm(&r2), r3n = vec3_norm(&r3);
    vec3_t r2u = {r2.x / r2n, r2.y / r2n, r2.z / r2n};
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
    vec3_t Dcross;
    vec3_cross(&D, &r2u, &Dcross);
    double factor = sqrt(mu / (Nn * Dn));
    vec3_t v2 = {factor * Dcross.x + factor * S.x,
                 factor * Dcross.y + factor * S.y,
                 factor * Dcross.z + factor * S.z};
    // v2 = sqrt(mu/(N*D)) * (D x r2u + S), per the classical Gibbs method
    double rv[6] = {r2.x, r2.y, r2.z, v2.x, v2.y, v2.z};
    rv2coe_d(rv, mu, ele);
}

static void herrick_gibbs_d(double mu, const vec3_t r123[3], double tof,
                            double tau1, double tau2, double ele[6]) {
    vec3_t r1 = r123[0], r2 = r123[1], r3 = r123[2];
    double r1n = vec3_norm(&r1), r2n = vec3_norm(&r2), r3n = vec3_norm(&r3);
    // tau1 = t2-t1 (>0), tau2 = t3-t2; tof = t3-t1.
    // Herrick-Gibbs: v2 = -tau2*(1/(tau1*tof)+mu/(12*r1^3))*r1
    //              + (tau2-tau1)*(1/(tau1*tau2)+mu/(12*r2^3))*r2
    //              + tau1*(1/(tau2*tof)+mu/(12*r3^3))*r3
    double tau_1 = tau2;
    double term1 = -tau_1 * (1 / (tau1 * tof) + mu / (12 * r1n * r1n * r1n));
    double term2 =
        (tau_1 - tau1) * (1 / (tau1 * tau_1) + mu / (12 * r2n * r2n * r2n));
    double term3 = tau1 * (1 / (tau_1 * tof) + mu / (12 * r3n * r3n * r3n));
    vec3_t v2 = {term1 * r1.x + term2 * r2.x + term3 * r3.x,
                 term1 * r1.y + term2 * r2.y + term3 * r3.y,
                 term1 * r1.z + term2 * r2.z + term3 * r3.z};
    double rv[6] = {r2.x, r2.y, r2.z, v2.x, v2.y, v2.z};
    rv2coe_d(rv, mu, ele);
}

static void gibbs_assist_d(const vec3_t r123[3], char *method, double *nu21,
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
    char mode[16];
    if (vec3_dot(&c23, &c31) > 0) {
        if (c23.z > 0) {
            strcpy(mode, "r1-r2r3p");
        } else {
            strcpy(mode, "r1-r2r3r");
        }
        n21 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r2u, &r1u))));
        n32 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r2u))));
        n31 = twopi - acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r1u))));
    } else if (vec3_dot(&c12, &c23) > 0) {
        if (c12.z > 0) {
            strcpy(mode, "r1r2r3p");
        } else {
            strcpy(mode, "r1r2r3r");
        }
        n21 = acos(fmax(-1, fmin(1, vec3_dot(&r2u, &r1u))));
        n32 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r2u))));
        n31 = acos(fmax(-1, fmin(1, vec3_dot(&r3u, &r1u))));
    } else {
        if (c31.z > 0) {
            strcpy(mode, "r1r2-r3p");
        } else {
            strcpy(mode, "r1r2-r3r");
        }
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

/* doubleR_assist: r12 in RE, mu in RE^3/s^2, site/los in RE, tof,tau in s,
 * returns F1,F2 and ele */
static void doubleR_assist_d(const double r12[2], double mu,
                             const vec3_t site[3], const vec3_t los[3],
                             double tof, double tau1, double tau2, double *F1,
                             double *F2, double ele[6]) {
    vec3_t r12vec[2];
    // slant for first two
    for (int i = 0; i < 2; i++) {
        double rho;
        vec3_t rv;
        slant_single(r12[i], &los[i], &site[i], &rho, &rv);
        r12vec[i] = rv;
    }
    vec3_t r1 = r12vec[0], r2 = r12vec[1];
    vec3_t W;
    vec3_cross(&r1, &r2, &W);
    double denom = vec3_dot(&los[2], &W);
    double rho3 = 0;
    if (fabs(denom) > 1e-12) {
        rho3 = -vec3_dot(&site[2], &W) / denom;
    }
    vec3_t r3 = {site[2].x + los[2].x * rho3, site[2].y + los[2].y * rho3,
                 site[2].z + los[2].z * rho3};
    vec3_t r123[3] = {r1, r2, r3};
    char method[16];
    double nu21, nu32, nu31;
    gibbs_assist_d(r123, method, &nu21, &nu32, &nu31);
    if (strcmp(method, "Gibbs") == 0) {
        gibbs_d(mu, r123, ele);
    } else {
        herrick_gibbs_d(mu, r123, tof, tau1, tau2, ele);
    }
    double a = ele[0], ecc = ele[1], nu2 = ele[5];
    double nu1 = nu2 - nu21;
    double nu3 = nu2 + nu32;
    // normalize angles to [0,2pi)
    while (nu1 < 0) {
        nu1 += 2 * IOD_PI;
    }
    while (nu1 >= 2 * IOD_PI) {
        nu1 -= 2 * IOD_PI;
    }
    while (nu3 < 0) {
        nu3 += 2 * IOD_PI;
    }
    while (nu3 >= 2 * IOD_PI) {
        nu3 -= 2 * IOD_PI;
    }
    double n;
    if (ecc < 1) {
        double cE1, sE1, cE2, sE2, cE3, sE3;
        ehnu(nu1, ecc, &cE1, &sE1);
        ehnu(nu2, ecc, &cE2, &sE2);
        ehnu(nu3, ecc, &cE3, &sE3);
        double sinE32 = sE3 * cE2 - cE3 * sE2;
        double cosE32 = cE3 * cE2 + sE3 * sE2;
        double sinE21 = sE2 * cE1 - cE2 * sE1;
        double cosE21 = cE2 * cE1 + sE2 * sE1;
        double E32 = getangle(sinE32, cosE32);
        double E21 = getangle(sinE21, cosE21);
        double M32 = E32 - ecc * (sE3 - sE2);
        double M12 = -E21 - ecc * (sE1 - sE2);
        n = sqrt(mu / (a * a * a));
        // tau1 = t2-t1 (>0), tau2 = t3-t2
        *F1 = -tau1 - M12 / n;
        *F2 = tau2 - M32 / n;
    } else {
        double cH1, sH1, cH2, sH2, cH3, sH3;
        ehnu(nu1, ecc, &cH1, &sH1);
        ehnu(nu2, ecc, &cH2, &sH2);
        ehnu(nu3, ecc, &cH3, &sH3);
        double sinhH32 = sH3 * cH2 - cH3 * sH2;
        double sinhH21 = sH2 * cH1 - cH2 * sH1;
        double H32 = asinh(sinhH32);
        double H21 = asinh(sinhH21);
        double M32 = -H32 + ecc * (sH3 - sH2);
        double M12 = H21 + ecc * (sH1 - sH2);
        n = sqrt(-mu / (a * a * a));
        *F1 = -tau1 - M12 / n;
        *F2 = tau2 - M32 / n;
    }
}

/* get_a0 via golden section on [r_min, r_min*1.5] */
static double get_a0_d(double mu, const vec3_t los[3], const vec3_t site[3],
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
    double lo = rmin, hi = rmin * 1.5;
    // golden section 50 iter
    double phi = (sqrt(5) - 1) / 2;
    double c = hi - phi * (hi - lo), d = lo + phi * (hi - lo);
    double fc, fd;
    // compute func at c,d
    // func = |r01·r12 - a^2 cos(n tof)|
    for (int iter = 0; iter < 50; iter++) {
        // fc
        {
            vec3_t rc[3];
            for (int i = 0; i < 3; i++) {
                double rho;
                vec3_t rv;
                slant_single(c, &los[i], &site[i], &rho, &rv);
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
                slant_single(d, &los[i], &site[i], &rho, &rv);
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

/* huber weight */
static double huber_weight(double r, double delta) {
    double ar = fabs(r);
    if (ar <= delta) {
        return 1.0;
    }
    return delta / ar;
}

/* LM solver for r12 2D */
static int doubleR_LM(double mu, const vec3_t site[3], const vec3_t los[3],
                      double tof, double tau1, double tau2, double r12_out[2],
                      double ele_out[6]) {
    double r12[2];
    double a0 = get_a0_d(mu, los, site, tof);
    r12[0] = a0;
    r12[1] = a0;
    double lambda = 1e-3;
    double cost = 0;
    // initial cost
    {
        double F1, F2, ele[6];
        doubleR_assist_d(r12, mu, site, los, tof, tau1, tau2, &F1, &F2, ele);
        double r[2] = {F1, F2};
        // huber
        double w1 = huber_weight(r[0], 1.35), w2 = huber_weight(r[1], 1.35);
        cost = 0.5 * (w1 * r[0] * r[0] + w2 * r[1] * r[1]);
    }
    for (int iter = 0; iter < 200; iter++) {
        double F1, F2, ele[6];
        doubleR_assist_d(r12, mu, site, los, tof, tau1, tau2, &F1, &F2, ele);
        double r[2] = {F1, F2};
        double rn = sqrt(r[0] * r[0] + r[1] * r[1]);
        if (rn < 1e-8) {  // converged
            for (int i = 0; i < 6; i++) {
                ele_out[i] = ele[i];
            }
            r12_out[0] = r12[0];
            r12_out[1] = r12[1];
            return 0;
        }
        // Jacobian via finite diff
        double eps = 1e-8;
        double J[2][2];
        for (int j = 0; j < 2; j++) {
            double r12p[2] = {r12[0], r12[1]}, r12m[2] = {r12[0], r12[1]};
            double h = eps * fmax(1, fabs(r12[j]));
            r12p[j] += h;
            r12m[j] -= h;
            double F1p, F2p, elep[6], F1m, F2m, elem[6];
            doubleR_assist_d(r12p, mu, site, los, tof, tau1, tau2, &F1p, &F2p,
                             elep);
            doubleR_assist_d(r12m, mu, site, los, tof, tau1, tau2, &F1m, &F2m,
                             elem);
            J[0][j] = (F1p - F1m) / (2 * h);
            J[1][j] = (F2p - F2m) / (2 * h);
        }
        // huber weights
        double w1 = huber_weight(r[0], 1.35), w2 = huber_weight(r[1], 1.35);
        double s1 = sqrt(w1), s2 = sqrt(w2);
        double rh[2] = {r[0] * s1, r[1] * s2};
        double Jh[2][2] = {{J[0][0] * s1, J[0][1] * s1},
                           {J[1][0] * s2, J[1][1] * s2}};
        // H = Jh^T Jh, g = Jh^T rh
        double H[2][2] = {{0, 0}, {0, 0}};
        for (int a = 0; a < 2; a++) {
            for (int b = 0; b < 2; b++) {
                for (int k = 0; k < 2; k++) {
                    H[a][b] += Jh[k][a] * Jh[k][b];
                }
            }
        }
        double g[2] = {0, 0};
        for (int a = 0; a < 2; a++) {
            for (int k = 0; k < 2; k++) {
                g[a] += Jh[k][a] * rh[k];
            }
        }
        // LM: (H + lambda*diag(H)) delta = -g
        double Hd[2][2] = {{H[0][0] * (1 + lambda), H[0][1]},
                           {H[1][0], H[1][1] * (1 + lambda)}};
        double det = Hd[0][0] * Hd[1][1] - Hd[0][1] * Hd[1][0];
        if (fabs(det) < 1e-18) {
            lambda *= 10;
            continue;
        }
        double inv[2][2] = {{Hd[1][1] / det, -Hd[0][1] / det},
                            {-Hd[1][0] / det, Hd[0][0] / det}};
        double delta[2] = {-(inv[0][0] * g[0] + inv[0][1] * g[1]),
                           -(inv[1][0] * g[0] + inv[1][1] * g[1])};
        double r12_new[2] = {r12[0] + delta[0], r12[1] + delta[1]};
        // bounds [1,8]
        if (r12_new[0] < 1) {
            r12_new[0] = 1;
        }
        if (r12_new[0] > 8) {
            r12_new[0] = 8;
        }
        if (r12_new[1] < 1) {
            r12_new[1] = 1;
        }
        if (r12_new[1] > 8) {
            r12_new[1] = 8;
        }
        // new cost
        double F1n, F2n, elen[6];
        doubleR_assist_d(r12_new, mu, site, los, tof, tau1, tau2, &F1n, &F2n,
                         elen);
        double rn_new[2] = {F1n, F2n};
        double w1n = huber_weight(rn_new[0], 1.35),
               w2n = huber_weight(rn_new[1], 1.35);
        double cost_new =
            0.5 * (w1n * rn_new[0] * rn_new[0] + w2n * rn_new[1] * rn_new[1]);
        if (cost_new < cost) {
            r12[0] = r12_new[0];
            r12[1] = r12_new[1];
            cost = cost_new;
            lambda *= 0.1;
            if (fabs(delta[0]) < 1e-8 && fabs(delta[1]) < 1e-8) {
                break;
            }
        } else {
            lambda *= 10;
            if (lambda > 1e7) {
                break;
            }
        }
    }
    // final
    double F1, F2, ele[6];
    doubleR_assist_d(r12, mu, site, los, tof, tau1, tau2, &F1, &F2, ele);
    for (int i = 0; i < 6; i++) {
        ele_out[i] = ele[i];
    }
    r12_out[0] = r12[0];
    r12_out[1] = r12[1];
    double rn = sqrt(F1 * F1 + F2 * F2);
    if (rn > 1e-2) {
        return -1;  // not converged well
    }
    return 0;
}

/* doubleR estimate wrapper: mu in RE^3/s^2, tof,tau in s, los/site in RE */
static int doubleR_estimate_d(double mu, double tof, double tau1, double tau2,
                              const vec3_t los[3], const vec3_t site[3],
                              double ele[6]) {
    double r12[2], ele_tmp[6];
    int ok = doubleR_LM(mu, site, los, tof, tau1, tau2, r12, ele_tmp);
    if (ok != 0) {
        return -1;
    }
    for (int i = 0; i < 6; i++) {
        ele[i] = ele_tmp[i];
    }
    return 0;
}

/* public iod_doubleR: obs[3] in rad, site[3] in km, mu km^3/s^2 */
iod_status_t iod_doubleR(const azel_t obs[3], const vec3_t site[3], double mu,
                         orbit_state_t *result) {
    vec3_t los[3], site_re[3];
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
        site_re[i].x = site[i].x / IOD_EARTH_RADIUS;
        site_re[i].y = site[i].y / IOD_EARTH_RADIUS;
        site_re[i].z = site[i].z / IOD_EARTH_RADIUS;
    }
    double mu_re =
        mu / (IOD_EARTH_RADIUS * IOD_EARTH_RADIUS * IOD_EARTH_RADIUS);
    double tof = obs[2].timestamp - obs[0].timestamp;
    double tau1 = obs[1].timestamp - obs[0].timestamp;
    double tau2 = obs[2].timestamp - obs[1].timestamp;
    double ele[6];
    if (doubleR_estimate_d(mu_re, tof, tau1, tau2, los, site_re, ele) != 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }

    // ele[0] in RE -> km
    ele[0] *= IOD_EARTH_RADIUS;
    double rv[6];
    coe2rv_d(ele, mu, rv);
    result->position.x = rv[0];
    result->position.y = rv[1];
    result->position.z = rv[2];
    result->velocity.x = rv[3];
    result->velocity.y = rv[4];
    result->velocity.z = rv[5];
    result->epoch = obs[1].timestamp;
    /* Финальная доводка по исходным 3 наблюдениям: предварительная орбита
     * (Gibbs/Herrick-Gibbs по slant-дальностям r12) ограничена точностью
     * полиномиальной аппроксимации скорости на коротких дугах (~0.2 км);
     * LM по исходным угловым наблюдениям снимает это ограничение. */
    iodx_refine_ls(&result->position, &result->velocity, result->epoch, obs,
                   site, 3, mu, 50);
    // validate
    double rnorm = vec3_norm(&result->position);
    if (rnorm < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    if (ele[1] < 0 || ele[1] >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    if (ele[0] <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    return IOD_SUCCESS;
}
