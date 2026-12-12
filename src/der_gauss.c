/* der_gauss.c — полиномиальный Гаусс 8-й степени + отбор корня по Der.
 *
 * ПРОВЕНАНС:
 * 1) Полином r2^8 + a*r2^6 + b*r2^3 + c = 0 — классический Гаусс
 *    (Vallado D., Fundamentals of Astrodynamics, §7.2; Curtis H.,
 *    Orbital Mechanics for Engineering Students, Algorithm 5.5).
 *    Коэффициенты выведены из копланарности c1*r1 - r2 + c3*r3 = 0 с
 *    c1 = a1 + a1u*mu/r2^3, c3 = a3 + a3u*mu/r2^3 и D-тройных произведений:
 *      A = (a1*D12 - D22 + a3*D32)/D0,  B = (a1u*D12 + a3u*D32)/D0,
 *      a = -(A^2 + 2*A*E + R2^2), b = -2*mu*B*(A+E), c = -mu^2*B^2,
 *    где E = R2.L2. Проверка размерностей: [A]=км, [B]=км*с^2.
 *    Самопроверка: истинный r2 обязан обращать полином в ~0 — это первый
 *    assert верификации (см. scripts/verify_extended.py).
 * 2) Отбор корня — Der G., "New Angles-only Algorithms for Initial Orbit
 *    Determination" (AMOS 2012, amostech.com): перебор ВСЕХ положительных
 *    вещественных корней (правило Декарта ограничивает кандидаты),
 *    геометрическая проверка каждого (полные rho>0) и выбор по минимальной
 *    угловой невязке — "без угадывания" (without guesswork). Устраняет
 *    главный дефект итеративного Гаусса: сход к неверному корню / отказ
 *    при наличии верного (failure type 1, Mathematical Divergence).
 * Корни: метод Дюрана–Кернера (комплексный, 200 итераций, tol 1e-12).
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

typedef struct {
    double re, im;
} cplx_t;

static cplx_t cadd(cplx_t a, cplx_t b) {
    cplx_t r = {a.re + b.re, a.im + b.im};
    return r;
}

static cplx_t csub(cplx_t a, cplx_t b) {
    cplx_t r = {a.re - b.re, a.im - b.im};
    return r;
}

static cplx_t cmul(cplx_t a, cplx_t b) {
    cplx_t r = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return r;
}

static cplx_t cdiv(cplx_t a, cplx_t b) {
    double d = b.re * b.re + b.im * b.im;
    cplx_t r = {(a.re * b.re + a.im * b.im) / d,
                (a.im * b.re - a.re * b.im) / d};
    return r;
}

static double cxabs(cplx_t a) {
    return sqrt(a.re * a.re + a.im * a.im);
}

/* Коэффициенты полинома 8-й степени: poly[0] + poly[1]*x + ... + poly[8]*x^8.
 */
static void gauss_poly(const vec3_t L[3], const vec3_t R[3], double tau1,
                       double tau3, double mu, double poly[9]) {
    double d = tau3 - tau1;
    double a1 = tau3 / d, a3 = -tau1 / d;
    double a1u = tau3 * (d * d - tau3 * tau3) / (6.0 * d);
    double a3u = -tau1 * (d * d - tau1 * tau1) / (6.0 * d);
    vec3_t L12, L23, L31;
    vec3_cross(&L[0], &L[1], &L12);
    vec3_cross(&L[1], &L[2], &L23);
    vec3_cross(&L[2], &L[0], &L31);
    double D0 = vec3_dot(&L[0], &L23);
    double D12 = vec3_dot(&R[0], &L31);
    double D22 = vec3_dot(&R[1], &L31);
    double D32 = vec3_dot(&R[2], &L31);
    double A = (a1 * D12 - D22 + a3 * D32) / D0;
    double B = (a1u * D12 + a3u * D32) / D0;
    double R2sq = vec3_dot(&R[1], &R[1]);
    double E = vec3_dot(&R[1], &L[1]);
    double a = -(A * A + 2 * A * E + R2sq);
    double b = -2.0 * mu * B * (A + E);
    double c = -mu * mu * B * B;
    poly[0] = c;
    poly[1] = 0;
    poly[2] = 0;
    poly[3] = b;
    poly[4] = 0;
    poly[5] = 0;
    poly[6] = a;
    poly[7] = 0;
    poly[8] = 1.0;
}

static cplx_t peval(const double p[9], cplx_t x) {
    cplx_t r = {p[8], 0};
    for (int i = 7; i >= 0; i--) {
        r = cadd(cmul(r, x), (cplx_t){p[i], 0});
    }
    return r;
}

/* Дюран–Кернер: все 8 корней. Возвращает число сошедших. */
static int durand_kerner(const double p[9], cplx_t roots[8]) {
    double scale = 0.0;
    for (int i = 0; i < 8; i++) {
        scale += fabs(p[i]);
    }
    scale = (scale > 0) ? pow(scale, 1.0 / 8.0) : 1.0;
    for (int i = 0; i < 8; i++) {
        double ang = 2.0 * 3.14159265358979 * i / 8.0 + 0.3;
        roots[i].re = scale * cos(ang) * 0.5;
        roots[i].im = scale * sin(ang) * 0.5;
    }
    for (int it = 0; it < 300; it++) {
        double mx = 0.0;
        for (int i = 0; i < 8; i++) {
            cplx_t num = peval(p, roots[i]);
            cplx_t den = {1, 0};
            for (int j = 0; j < 8; j++) {
                if (j != i) {
                    den = cmul(den, csub(roots[i], roots[j]));
                }
            }
            double dd = den.re * den.re + den.im * den.im;
            if (dd < 1e-300) {
                continue;
            }
            cplx_t delta = cdiv(num, den);
            roots[i] = csub(roots[i], delta);
            double m = cxabs(delta);
            if (m > mx) {
                mx = m;
            }
        }
        if (mx < 1e-11) {
            break;
        }
    }
    int n = 0;
    for (int i = 0; i < 8; i++) {
        if (cxabs(peval(p, roots[i])) < 1e-4) {
            n++;
        }
    }
    return n;
}

/* Общий решатель: полином по триплету (L,S,tau), отбор кандидатов по
 * невязке на res_n наблюдениях (robs/rsite). Возвращает 0 при успехе. */
static int dg_solve(const vec3_t L[3], const vec3_t S[3], double tau1,
                    double tau3, double mu, const azel_t *robs,
                    const vec3_t *rsite, int res_n, double epoch, vec3_t *br,
                    vec3_t *bv) {
    vec3_t L23;
    vec3_cross(&L[1], &L[2], &L23);
    double D0 = vec3_dot(&L[0], &L23);
    if (fabs(D0) < 1e-22) {
        return -3;
    }
    double poly[9];
    gauss_poly(L, S, tau1, tau3, mu, poly);
    cplx_t roots[8];
    durand_kerner(poly, roots);
    /* D-матрица для геометрической проверки */
    vec3_t L12, L31;
    vec3_cross(&L[0], &L[1], &L12);
    vec3_cross(&L[2], &L[0], &L31);
    double D11 = vec3_dot(&S[0], &L23);
    double D12 = vec3_dot(&S[0], &L31);
    double D13 = vec3_dot(&S[0], &L12);
    double D21 = vec3_dot(&S[1], &L23);
    double D22 = vec3_dot(&S[1], &L31);
    double D23 = vec3_dot(&S[1], &L12);
    double D31 = vec3_dot(&S[2], &L23);
    double D32 = vec3_dot(&S[2], &L31);
    double D33 = vec3_dot(&S[2], &L12);
    double best_res = 1e300;
    vec3_t best_r = {0, 0, 0}, best_v = {0, 0, 0};
    int found = 0;
#ifdef XDBG
    fprintf(stderr, "[dg] roots:");
    for (int k = 0; k < 8; k++) {
        fprintf(stderr, " (%.1f,%+.1e)", roots[k].re, roots[k].im);
    }
    fprintf(stderr, "\n");
#endif
    for (int k = 0; k < 8; k++) {
        if (fabs(roots[k].im) > 1e-5 * fabs(roots[k].re) + 1e-7) {
            continue;
        }
        double r2 = roots[k].re;
        if (r2 < IOD_EARTH_RADIUS || r2 > 1e7) {
            continue;
        }
        /* Уточнение отображения: 3 прохода f/g 4-го порядка (по Эскобалу) —
         * важно для вытянутых орбит (HEO), где 2-й порядок груб. */
        double rho1 = -1, rho2 = -1, rho3 = -1;
        for (int ps = 0; ps < 3; ps++) {
            double r23 = r2 * r2 * r2, r26 = r23 * r23;
            double t1s = tau1 * tau1, t3s = tau3 * tau3;
            double f1 =
                1.0 - 0.5 * mu * t1s / r23 + mu * mu * t1s * t1s / (24.0 * r26);
            double f3 =
                1.0 - 0.5 * mu * t3s / r23 + mu * mu * t3s * t3s / (24.0 * r26);
            double g1 = tau1 - mu * tau1 * t1s / (6.0 * r23) +
                        mu * mu * tau1 * t1s * t1s / (120.0 * r26);
            double g3 = tau3 - mu * tau3 * t3s / (6.0 * r23) +
                        mu * mu * tau3 * t3s * t3s / (120.0 * r26);
            double den = f1 * g3 - f3 * g1;
            if (fabs(den) < 1e-20) {
                break;
            }
            rho2 = (g3 * D12 - g1 * D32 - den * D22) / (den * D0);
            rho1 = (den * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
            rho3 = (g3 * D13 - den * D23 - g1 * D33) / (g1 * D0);
            if (rho1 <= 0 || rho2 <= 0 || rho3 <= 0) {
                break;
            }
            vec3_t r2t = {S[1].x + rho2 * L[1].x, S[1].y + rho2 * L[1].y,
                          S[1].z + rho2 * L[1].z};
            r2 = vec3_norm(&r2t);
        }
        if (rho1 <= 0 || rho2 <= 0 || rho3 <= 0) {
            continue;
        }
        vec3_t r1 = {S[0].x + rho1 * L[0].x, S[0].y + rho1 * L[0].y,
                     S[0].z + rho1 * L[0].z};
        vec3_t r2v = {S[1].x + rho2 * L[1].x, S[1].y + rho2 * L[1].y,
                      S[1].z + rho2 * L[1].z};
        vec3_t r3 = {S[2].x + rho3 * L[2].x, S[2].y + rho3 * L[2].y,
                     S[2].z + rho3 * L[2].z};
        vec3_t v2;
        iodx_vel_fg(&r1, &r2v, &r3, tau1, tau3, mu, &v2);
        double res = iodx_total_res2(&r2v, &v2, epoch, robs, rsite, res_n, mu);
#ifdef XDBG
        fprintf(stderr, "[dg] cand r2=%.1f rho=(%.1f,%.1f,%.1f) res=%.3e\n", r2,
                rho1, rho2, rho3, res);
#endif
        if (res < best_res) {
            best_res = res;
            best_r = r2v;
            best_v = v2;
            found = 1;
        }
    }
    if (!found) {
        return -2;
    }
    *br = best_r;
    *bv = best_v;
    return 0;
}

iod_status_t iod_der_gauss(const azel_t obs[3], const vec3_t site[3], double mu,
                           orbit_state_t *result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++) {
        iodx_los(obs[i].azimuth, obs[i].elevation, &site[i], &L[i]);
    }
    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau3 = obs[2].timestamp - obs[1].timestamp;
    vec3_t br, bv;
    int rc = dg_solve(L, site, tau1, tau3, mu, obs, site, 3, obs[1].timestamp,
                      &br, &bv);
    if (rc == -3) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    if (rc != 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    double rn = vec3_norm(&br), vn2 = vec3_dot(&bv, &bv);
    double eps = vn2 / 2 - mu / rn;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t h;
    vec3_cross(&br, &bv, &h);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&h, &h) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = br;
    result->velocity = bv;
    result->epoch = obs[1].timestamp;
    return IOD_SUCCESS;
}

/* 4-наблюдательный вариант: полином по триплету (0,1,2), отбор кандидатов
 * по невязке на ВСЕХ 4 наблюдениях — разрешение кратной неоднозначности
 * (Gronchi 2009) четвёртым наблюдением. Эпоха выхода — obs[1]. */
iod_status_t iod_der_gauss_4(const azel_t obs[4], const vec3_t site[4],
                             double mu, orbit_state_t *result) {
    vec3_t L[3];
    for (int i = 0; i < 3; i++) {
        iodx_los(obs[i].azimuth, obs[i].elevation, &site[i], &L[i]);
    }
    vec3_t S[3] = {site[0], site[1], site[2]};
    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau3 = obs[2].timestamp - obs[1].timestamp;
    vec3_t br, bv;
    int rc = dg_solve(L, S, tau1, tau3, mu, obs, site, 4, obs[1].timestamp, &br,
                      &bv);
    if (rc == -3) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    if (rc != 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    double rn = vec3_norm(&br), vn2 = vec3_dot(&bv, &bv);
    double eps = vn2 / 2 - mu / rn;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t h;
    vec3_cross(&br, &bv, &h);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&h, &h) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = br;
    result->velocity = bv;
    result->epoch = obs[1].timestamp;
    return IOD_SUCCESS;
}
