/* sysrange.c — systematic ranging по растру (rho, rhodot).
 *
 * ПРОВЕНАНС:
 * Chesley S., "Very short arc orbit determination: the case of asteroid
 * 2004 FU162" (IAU Coll. 197, 2005); Farnocchia et al. 2015;
 * Spoto F. et al., "Short arc orbit determination and imminent impactors
 * in the Gaia era", A&A 616, 2018 (open access: aanda.org aa32104-17).
 * Алгоритм: атрибутабл A=(az,el,azd,eld) в середине дуги + систематический
 * растр по (rho, rhodot) внутри допустимой области; каждая точка -> полное
 * состояние r = q+rho*L, v = qd + rhodot*L + rho*Ld; оценка — RMS угловой
 * невязки по всей дуге при кеплеровском распространении; минимум -> полировка
 * 2-параметрическим Ньютоном. Масштаб шума — из данных (невязка фита
 * атрибутабла), без ручных порогов. Естественное развитие имеющегося
 * admissible_regions.py: та же область, но с картой правдоподобия.
 * Вход: N>=3 (чем длиннее дуга, тем лучше атрибутабл).
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

#define WX 0.0
#define WY 0.0
#define WZ 7.2921159e-5

/* Кубический фит y(t) (n>=4): точнее на быстрых пролётах. Возвращает y0,y1 в
 * t_ref. */
static int cubic_fit(const double *t, const double *y, int n, double t_ref,
                     double *y0, double *y1, double *rms) {
    double S[4][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}},
           B[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; i++) {
        double d = t[i] - t_ref, d2 = d * d, d3 = d2 * d;
        double v[4] = {1.0, d, d2, d3};
        for (int a = 0; a < 4; a++) {
            B[a] += v[a] * y[i];
            for (int b = 0; b < 4; b++) {
                S[a][b] += v[a] * v[b];
            }
        }
    }
    double M[4][5];
    for (int a = 0; a < 4; a++) {
        for (int b = 0; b < 4; b++) {
            M[a][b] = S[a][b];
        }
        M[a][4] = B[a];
    }
    for (int c = 0; c < 4; c++) {
        int p = c;
        for (int a = c + 1; a < 4; a++) {
            if (fabs(M[a][c]) > fabs(M[p][c])) {
                p = a;
            }
        }
        if (fabs(M[p][c]) < 1e-24) {
            return -1;
        }
        if (p != c) {
            for (int b = c; b < 5; b++) {
                double tmp = M[c][b];
                M[c][b] = M[p][b];
                M[p][b] = tmp;
            }
        }
        for (int a = 0; a < 4; a++) {
            if (a != c) {
                double f = M[a][c] / M[c][c];
                for (int b = c; b < 5; b++) {
                    M[a][b] -= f * M[c][b];
                }
            }
        }
    }
    double c0 = M[0][4] / M[0][0], c1 = M[1][4] / M[1][1],
           c2 = M[2][4] / M[2][2], c3 = M[3][4] / M[3][3];
    *y0 = c0;
    *y1 = c1;
    double s = 0;
    for (int i = 0; i < n; i++) {
        double d = t[i] - t_ref,
               r = y[i] - (c0 + c1 * d + c2 * d * d + c3 * d * d * d);
        s += r * r;
    }
    *rms = sqrt(s / n);
    return 0;
}

/* Квадратичный фит y(t): возвращает (y0, y1, y2) в t_ref и RMS невязки. */
static void quad_fit(const double *t, const double *y, int n, double t_ref,
                     double *y0, double *y1, double *rms) {
    double S[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3] = {0, 0, 0};
    for (int i = 0; i < n; i++) {
        double d = t[i] - t_ref, d2 = d * d;
        double v[3] = {1.0, d, d2};
        for (int a = 0; a < 3; a++) {
            B[a] += v[a] * y[i];
            for (int b = 0; b < 3; b++) {
                S[a][b] += v[a] * v[b];
            }
        }
    }
    /* Гаусс 3x3 */
    double M[3][4];
    for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
            M[a][b] = S[a][b];
        }
        M[a][3] = B[a];
    }
    for (int c = 0; c < 3; c++) {
        int p = c;
        for (int a = c + 1; a < 3; a++) {
            if (fabs(M[a][c]) > fabs(M[p][c])) {
                p = a;
            }
        }
        if (fabs(M[p][c]) < 1e-24) {
            *y0 = y[n / 2];
            *y1 = 0;
            *rms = 1e-3;
            return;
        }
        if (p != c) {
            for (int b = c; b < 4; b++) {
                double tmp = M[c][b];
                M[c][b] = M[p][b];
                M[p][b] = tmp;
            }
        }
        for (int a = 0; a < 3; a++) {
            if (a != c) {
                double f = M[a][c] / M[c][c];
                for (int b = c; b < 4; b++) {
                    M[a][b] -= f * M[c][b];
                }
            }
        }
    }
    double c0 = M[0][3] / M[0][0], c1 = M[1][3] / M[1][1],
           c2 = M[2][3] / M[2][2];
    *y0 = c0;
    *y1 = c1;
    double s = 0;
    for (int i = 0; i < n; i++) {
        double d = t[i] - t_ref, r = y[i] - (c0 + c1 * d + c2 * d * d);
        s += r * r;
    }
    *rms = sqrt(s / n);
}

/* Состояние из (rho, rhodot) при атрибутабле. */
static void state_from_rr(const vec3_t *q, const vec3_t *qd, const vec3_t *L,
                          const vec3_t *Ld, double rho, double rhod, vec3_t *r,
                          vec3_t *v) {
    r->x = q->x + rho * L->x;
    r->y = q->y + rho * L->y;
    r->z = q->z + rho * L->z;
    v->x = qd->x + rhod * L->x + rho * Ld->x;
    v->y = qd->y + rhod * L->y + rho * Ld->y;
    v->z = qd->z + rhod * L->z + rho * Ld->z;
}

iod_status_t iod_sysrange(const azel_t obs[], const vec3_t site[], int n,
                          double mu, orbit_state_t *result) {
    if (n < 3) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n > 361) {
        n = 361;
    }
    int mid = n / 2;
    double t_ref = obs[mid].timestamp;
    /* Развёртка азимута + фит */
    double t[361], azu[361], el[361];
    for (int i = 0; i < n; i++) {
        t[i] = obs[i].timestamp;
        el[i] = obs[i].elevation;
    }
    azu[0] = obs[0].azimuth;
    for (int i = 1; i < n; i++) {
        double a = obs[i].azimuth, p = azu[i - 1];
        while (a - p > IOD_PI) {
            a -= 2 * IOD_PI;
        }
        while (a - p < -IOD_PI) {
            a += 2 * IOD_PI;
        }
        azu[i] = a;
    }
    double az0, azd, rms_az, el0, eld, rms_el;
    if (n >= 4) {
        if (cubic_fit(t, azu, n, t_ref, &az0, &azd, &rms_az) != 0) {
            return IOD_ERR_SINGULAR_MATRIX;
        }
        if (cubic_fit(t, el, n, t_ref, &el0, &eld, &rms_el) != 0) {
            return IOD_ERR_SINGULAR_MATRIX;
        }
    } else {
        quad_fit(t, azu, n, t_ref, &az0, &azd, &rms_az);
        quad_fit(t, el, n, t_ref, &el0, &eld, &rms_el);
    }
    /* Позиция атрибутабла — ФАКТИЧНОЕ наблюдение в t_ref, а не кубический фит:
     * у пролётов с пиком у зенита кривая возвышения острая, кубик её затирает
     * (ошибка в несколько градусов), что портит LOS и весь растр (rho, rhodot).
     * Скорости azd/eld остаются из фита (локальная производная). */
    az0 = azu[mid];
    el0 = el[mid];
    /* LOS и частные производные численно */
    vec3_t L, Lp_az, Lm_az, Lp_el, Lm_el;
    iodx_los(az0, el0, &site[mid], &L);
    double h = 1e-6;
    iodx_los(az0 + h, el0, &site[mid], &Lp_az);
    iodx_los(az0 - h, el0, &site[mid], &Lm_az);
    iodx_los(az0, el0 + h, &site[mid], &Lp_el);
    iodx_los(az0, el0 - h, &site[mid], &Lm_el);
    vec3_t dLaz = {(Lp_az.x - Lm_az.x) / (2 * h), (Lp_az.y - Lm_az.y) / (2 * h),
                   (Lp_az.z - Lm_az.z) / (2 * h)};
    vec3_t dLel = {(Lp_el.x - Lm_el.x) / (2 * h), (Lp_el.y - Lm_el.y) / (2 * h),
                   (Lp_el.z - Lm_el.z) / (2 * h)};
    vec3_t Ld = {dLaz.x * azd + dLel.x * eld, dLaz.y * azd + dLel.y * eld,
                 dLaz.z * azd + dLel.z * eld};
    vec3_t q = site[mid];
    vec3_t wv = {WX, WY, WZ}, qd;
    vec3_cross(&wv, &q, &qd);
    /* Растр: log rho x rhodot */
    double best_rms = 1e300, best_rho = 0, best_rhod = 0;
    const int NR = 25, NV = 17;
    for (int ir = 0; ir < NR; ir++) {
        double rho = 150.0 * pow(100000.0 / 150.0, (double)ir / (NR - 1));
        double vesc = sqrt(2.0 * mu / (vec3_norm(&q) + rho));
        for (int iv = 0; iv < NV; iv++) {
            double rhod = -vesc + 2.0 * vesc * iv / (NV - 1);
            vec3_t r, v;
            state_from_rr(&q, &qd, &L, &Ld, rho, rhod, &r, &v);
            if (vec3_norm(&r) < IOD_EARTH_RADIUS) {
                continue;
            }
            double s = iodx_total_res2(&r, &v, t_ref, obs, site, n, mu);
            s = sqrt(s / (2 * n));
            if (s < best_rms) {
                best_rms = s;
                best_rho = rho;
                best_rhod = rhod;
            }
        }
    }
    if (best_rho <= 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
#ifdef XDBG
    /* Зонд: скор в окрестности истины (rho~632, rhod~0.13 для LEO-стенда) */
    {
        vec3_t rp2, vp2;
        state_from_rr(&q, &qd, &L, &Ld, 631.8, 0.127, &rp2, &vp2);
        double sp = sqrt(iodx_total_res2(&rp2, &vp2, t_ref, obs, site, n, mu) /
                         (2 * n));
        fprintf(stderr,
                "[sr] probe rho=631.8 rhod=0.127 score=%.3e r=(%.1f,%.1f,%.1f) "
                "v=(%.4f,%.4f,%.4f) Ld=(%.4e,%.4e,%.4e) qd=(%.4f,%.4f,%.4f)\n",
                sp, rp2.x, rp2.y, rp2.z, vp2.x, vp2.y, vp2.z, Ld.x, Ld.y, Ld.z,
                qd.x, qd.y, qd.z);
        for (int k = 0; k < n; k++) {
            vec3_t rpp, vpp;
            iodx_propagate(&rp2, &vp2, obs[k].timestamp - t_ref, mu, &rpp,
                           &vpp);
            double azc, elc;
            iodx_azel(&rpp, &site[k], &azc, &elc);
            fprintf(stderr,
                    "[sr]   k=%d dt=%+.1f daz=%+.3e del=%+.3e obs_az=%+.4f "
                    "calc_az=%+.4f\n",
                    k, obs[k].timestamp - t_ref, iodx_daz(obs[k].azimuth, azc),
                    obs[k].elevation - elc, obs[k].azimuth, azc);
        }
    }
    fprintf(stderr,
            "[sr] attr azd=%.3e eld=%.3e rms=(%.2e,%.2e) best rho=%.1f "
            "rhod=%.4f rms=%.3e\n",
            azd, eld, rms_az, rms_el, best_rho, best_rhod, best_rms);
#endif
    /* Полировка: 2-параметрический Ньютон (FD) */
    double rho = best_rho, rhod = best_rhod;
    for (int it = 0; it < 12; it++) {
        vec3_t r, v;
        state_from_rr(&q, &qd, &L, &Ld, rho, rhod, &r, &v);
        double f0 = iodx_total_res2(&r, &v, t_ref, obs, site, n, mu);
        double hr = 1e-4 * (1 + fabs(rho)), hv = 1e-6 * (1 + fabs(rhod));
        vec3_t r2, v2;
        state_from_rr(&q, &qd, &L, &Ld, rho + hr, rhod, &r2, &v2);
        double fx = iodx_total_res2(&r2, &v2, t_ref, obs, site, n, mu);
        state_from_rr(&q, &qd, &L, &Ld, rho, rhod + hv, &r2, &v2);
        double fy = iodx_total_res2(&r2, &v2, t_ref, obs, site, n, mu);
        double gx = (fx - f0) / hr, gy = (fy - f0) / hv;
        /* градиентный шаг с подбором */
        double step = 1.0;
        double gnorm = sqrt(gx * gx + gy * gy);
        if (gnorm < 1e-14) {
            break;
        }
        /* нормировка шагов */
        double dx = -gx / gnorm * rho * 0.02,
               dy = -gy / gnorm * (fabs(rhod) * 0.02 + 1e-4);
        int improved = 0;
        for (int ls = 0; ls < 10; ls++) {
            double rt = rho + step * dx, vt = rhod + step * dy;
            if (rt < 100.0) {
                step *= 0.5;
                continue;
            }
            state_from_rr(&q, &qd, &L, &Ld, rt, vt, &r2, &v2);
            if (vec3_norm(&r2) < IOD_EARTH_RADIUS) {
                step *= 0.5;
                continue;
            }
            double ft = iodx_total_res2(&r2, &v2, t_ref, obs, site, n, mu);
            if (ft < f0) {
                rho = rt;
                rhod = vt;
                improved = 1;
                break;
            }
            step *= 0.5;
        }
        if (!improved) {
            break;
        }
        if (fabs(step * dx) < 1e-9 * (1 + fabs(rho)) &&
            fabs(step * dy) < 1e-9) {
            break;
        }
    }
    vec3_t r, v;
    state_from_rr(&q, &qd, &L, &Ld, rho, rhod, &r, &v);
    /* Финальная доводка по всем наблюдениям: 2-параметрическая полировка
     * фиксирована на атрибутабле, ошибки Ld (из фита azd/eld) ею не
     * исправимы; 6-мерный LM снимает и их. */
    iodx_refine_ls(&r, &v, t_ref, obs, site, n, mu, 30);
    if (vec3_norm(&r) < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    double rn = vec3_norm(&r), vn2 = vec3_dot(&v, &v);
    double eps = vn2 / 2 - mu / rn;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t hh;
    vec3_cross(&r, &v, &hh);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&hh, &hh) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = r;
    result->velocity = v;
    result->epoch = t_ref;
    return IOD_SUCCESS;
}
