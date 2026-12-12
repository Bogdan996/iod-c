/* ki_link2.c — связка двух атрибутаблов через интегралы Кеплера
 * (link2-принцип).
 *
 * ПРОВЕНАНС (честно о точности воспроизведения):
 * Gronchi G.F. et al., "Orbit determination with the two-body integrals"
 * (Celest. Mech. 2010), "Keplerian integrals, elimination theory ..." (2016,
 * DOI 10.1007/s10569-016-9725-9), "Orbit determination with the two-body
 * integrals III" (arXiv:1501.03600), численные тесты link2/link3
 * (arXiv:2401.01210). ОТКЛОНЕНИЕ ОТ ОРИГИНАЛА, зафиксированное явно: вместо
 * точного исключения к унивариантному полиному 9-й степени (теория исключения,
 * базисы Грёбнера) решается ТА ЖЕ переопределённая система законов сохранения
 * (2) итеративным МНК Гаусса–Ньютона:
 *   cA - cB = 0 (момент), EA - EB = 0 (энергия),
 *   [(LA-LB)] x (rA-rB) = 0 (проекция вектора Лапласа–Ленца, как в (2)).
 * Входы/выходы те же: два атрибутабла -> предварительная орбита. Для задачи
 * одного пролёта дуга режется на две подарки (A = первая треть, B = последняя
 * треть), атрибутабл — квадратичный фит Az/El. Верификация на чистых данных
 * ниже — эмпирический контроль fidelity.
 * Вход: N>=6.
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

#define KI_WZ 7.2921159e-5

typedef struct {
    double t;
    vec3_t q, qd, L, Ld;
} ki_attr_t;

/* Атрибутабл подарки [i0..i1]: развёртка az + квадратичный фит. */
static int ki_fit_attr(const azel_t obs[], const vec3_t site[], int i0, int i1,
                       ki_attr_t *A) {
    int n = i1 - i0 + 1;
    if (n < 3 || n > 361) {
        return -1;
    }
    double t[361], azu[361], el[361];
    for (int i = 0; i < n; i++) {
        t[i] = obs[i0 + i].timestamp;
        el[i] = obs[i0 + i].elevation;
    }
    azu[0] = obs[i0].azimuth;
    for (int i = 1; i < n; i++) {
        double a = obs[i0 + i].azimuth, p = azu[i - 1];
        while (a - p > IOD_PI) {
            a -= 2 * IOD_PI;
        }
        while (a - p < -IOD_PI) {
            a += 2 * IOD_PI;
        }
        azu[i] = a;
    }
    double tm = t[n / 2];
    /* МНК-фит [1, d, d²] для az и el */
    double az0, azd, el0, eld;
    {
        double S[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, Ba[3] = {0, 0, 0},
               Be[3] = {0, 0, 0};
        for (int i = 0; i < n; i++) {
            double d = t[i] - tm, v[3] = {1.0, d, d * d};
            for (int a = 0; a < 3; a++) {
                Ba[a] += v[a] * azu[i];
                Be[a] += v[a] * el[i];
                for (int b = 0; b < 3; b++) {
                    S[a][b] += v[a] * v[b];
                }
            }
        }
        double M[3][4];
        double *BB[2] = {Ba, Be};
        double *out[2] = {&az0, &azd}; /* el ниже */
        (void)out;
        /* решаем дважды */
        double sol_a[3], sol_e[3];
        for (int s = 0; s < 2; s++) {
            for (int a = 0; a < 3; a++) {
                for (int b = 0; b < 3; b++) {
                    M[a][b] = S[a][b];
                }
                M[a][3] = BB[s][a];
            }
            for (int c = 0; c < 3; c++) {
                int p = c;
                for (int a = c + 1; a < 3; a++) {
                    if (fabs(M[a][c]) > fabs(M[p][c])) {
                        p = a;
                    }
                }
                if (fabs(M[p][c]) < 1e-24) {
                    return -1;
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
            double *sol = (s == 0) ? sol_a : sol_e;
            for (int a = 0; a < 3; a++) {
                sol[a] = M[a][3] / M[a][a];
            }
        }
        az0 = sol_a[0];
        azd = sol_a[1];
        el0 = sol_e[0];
        eld = sol_e[1];
    }
    int mid = i0 + n / 2;
    A->t = tm;
    A->q = site[mid];
    vec3_t wv = {0, 0, KI_WZ};
    vec3_cross(&wv, &A->q, &A->qd);
    iodx_los(az0, el0, &A->q, &A->L);
    double h = 1e-6;
    vec3_t pa, ma, pe, me;
    iodx_los(az0 + h, el0, &A->q, &pa);
    iodx_los(az0 - h, el0, &A->q, &ma);
    iodx_los(az0, el0 + h, &A->q, &pe);
    iodx_los(az0, el0 - h, &A->q, &me);
    vec3_t dLa = {(pa.x - ma.x) / (2 * h), (pa.y - ma.y) / (2 * h),
                  (pa.z - ma.z) / (2 * h)};
    vec3_t dLe = {(pe.x - me.x) / (2 * h), (pe.y - me.y) / (2 * h),
                  (pe.z - me.z) / (2 * h)};
    A->Ld.x = dLa.x * azd + dLe.x * eld;
    A->Ld.y = dLa.y * azd + dLe.y * eld;
    A->Ld.z = dLa.z * azd + dLe.z * eld;
    return 0;
}

/* Состояние из (rho, rhod) при атрибутабле + интегралы. */
static void ki_state(const ki_attr_t *A, double rho, double rhod, double mu,
                     vec3_t *r, vec3_t *v, vec3_t *c, double *E, vec3_t *Lz) {
    r->x = A->q.x + rho * A->L.x;
    r->y = A->q.y + rho * A->L.y;
    r->z = A->q.z + rho * A->L.z;
    v->x = A->qd.x + rhod * A->L.x + rho * A->Ld.x;
    v->y = A->qd.y + rhod * A->L.y + rho * A->Ld.y;
    v->z = A->qd.z + rhod * A->L.z + rho * A->Ld.z;
    vec3_cross(r, v, c);
    double rn = vec3_norm(r);
    *E = vec3_dot(v, v) / 2 - mu / rn;
    vec3_t vxh;
    vec3_cross(v, c, &vxh);
    Lz->x = vxh.x / mu - r->x / rn;
    Lz->y = vxh.y / mu - r->y / rn;
    Lz->z = vxh.z / mu - r->z / rn;
}

/* Невязки F (7): dc(3), dE(1), dLx(rA-rB)(3). */
static void ki_resid(const ki_attr_t *A, const ki_attr_t *B, const double x[4],
                     double mu, double F[7]) {
    vec3_t rA, vA, cA, rB, vB, cB, lA, lB;
    double EA, EB;
    ki_state(A, x[0], x[1], mu, &rA, &vA, &cA, &EA, &lA);
    ki_state(B, x[2], x[3], mu, &rB, &vB, &cB, &EB, &lB);
    double sc = (vec3_norm(&cA) + vec3_norm(&cB)) / 2;
    if (sc < 1) {
        sc = 1;
    }
    double se = (fabs(EA) + fabs(EB)) / 2;
    if (se < 1e-6) {
        se = 1e-6;
    }
    F[0] = (cA.x - cB.x) / sc;
    F[1] = (cA.y - cB.y) / sc;
    F[2] = (cA.z - cB.z) / sc;
    F[3] = (EA - EB) / se;
    vec3_t dl = {lA.x - lB.x, lA.y - lB.y, lA.z - lB.z};
    vec3_t dr = {rA.x - rB.x, rA.y - rB.y, rA.z - rB.z};
    vec3_t cr;
    vec3_cross(&dl, &dr, &cr);
    double sdr = vec3_norm(&dr);
    if (sdr < 1) {
        sdr = 1;
    }
    F[4] = cr.x / sdr;
    F[5] = cr.y / sdr;
    F[6] = cr.z / sdr;
}

/* Решение 4x4 Гауссом. 0 при успехе. */
static int solve4(double A[4][4], double b[4], double x[4]) {
    double M[4][5];
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            M[i][j] = A[i][j];
        }
        M[i][4] = b[i];
    }
    for (int c = 0; c < 4; c++) {
        int p = c;
        for (int i = c + 1; i < 4; i++) {
            if (fabs(M[i][c]) > fabs(M[p][c])) {
                p = i;
            }
        }
        if (fabs(M[p][c]) < 1e-24) {
            return -1;
        }
        if (p != c) {
            for (int j = c; j < 5; j++) {
                double t = M[c][j];
                M[c][j] = M[p][j];
                M[p][j] = t;
            }
        }
        for (int i = 0; i < 4; i++) {
            if (i != c) {
                double f = M[i][c] / M[c][c];
                for (int j = c; j < 5; j++) {
                    M[i][j] -= f * M[c][j];
                }
            }
        }
    }
    for (int i = 0; i < 4; i++) {
        x[i] = M[i][4] / M[i][i];
    }
    return 0;
}

/* Ньютон из стартера xs -> xf. Возвращает |F| финальное. */
static double ki_newton(const ki_attr_t *A, const ki_attr_t *B,
                        const double xs[4], double mu, double xf[4]) {
    double x[4] = {xs[0], xs[1], xs[2], xs[3]};
    double F[7], J[7][4], dx[4];
    for (int it = 0; it < 25; it++) {
        ki_resid(A, B, x, mu, F);
        double fn = 0;
        for (int k = 0; k < 7; k++) {
            fn += F[k] * F[k];
        }
        double hh[4] = {1e-3 * (1 + fabs(x[0])), 1e-6 * (1 + fabs(x[1])),
                        1e-3 * (1 + fabs(x[2])), 1e-6 * (1 + fabs(x[3]))};
        for (int p = 0; p < 4; p++) {
            double xp[4] = {x[0], x[1], x[2], x[3]};
            xp[p] += hh[p];
            double Fp[7];
            ki_resid(A, B, xp, mu, Fp);
            for (int k = 0; k < 7; k++) {
                J[k][p] = (Fp[k] - F[k]) / hh[p];
            }
        }
        double JtJ[4][4] = {
            {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
        double JtF[4] = {0, 0, 0, 0};
        for (int k = 0; k < 7; k++) {
            for (int a = 0; a < 4; a++) {
                JtF[a] += J[k][a] * F[k];
                for (int b = 0; b < 4; b++) {
                    JtJ[a][b] += J[k][a] * J[k][b];
                }
            }
        }
        for (int a = 0; a < 4; a++) {
            JtJ[a][a] += 1e-10;
        }
        double neg[4] = {-JtF[0], -JtF[1], -JtF[2], -JtF[3]};
        if (solve4(JtJ, neg, dx) != 0) {
            break;
        }
        double st = 1.0;
        double cur = fn;
        int improved = 0;
        for (int ls = 0; ls < 10; ls++) {
            double xt[4] = {x[0] + st * dx[0], x[1] + st * dx[1],
                            x[2] + st * dx[2], x[3] + st * dx[3]};
            if (xt[0] < 100 || xt[2] < 100) {
                st *= 0.5;
                continue;
            }
            double Ft[7];
            ki_resid(A, B, xt, mu, Ft);
            double s = 0;
            for (int k = 0; k < 7; k++) {
                s += Ft[k] * Ft[k];
            }
            if (s < cur) {
                for (int k = 0; k < 4; k++) {
                    x[k] = xt[k];
                }
                improved = 1;
                break;
            }
            st *= 0.5;
        }
        if (!improved) {
            break;
        }
        double dn = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2] +
                         dx[3] * dx[3]) *
                    st;
        if (dn < 1e-9 * (1 + fabs(x[0]) + fabs(x[2]))) {
            break;
        }
    }
    for (int k = 0; k < 4; k++) {
        xf[k] = x[k];
    }
    ki_resid(A, B, xf, mu, F);
    double fn = 0;
    for (int k = 0; k < 7; k++) {
        fn += F[k] * F[k];
    }
    return fn;
}

/* Угловая невязка состояния (r,v @ t0) по полной дуге — критерий отбора. */
static double ki_score(const vec3_t *r, const vec3_t *v, double t0,
                       const azel_t obs[], const vec3_t site[], int n,
                       double mu) {
    return iodx_total_res2(r, v, t0, obs, site, n, mu);
}

iod_status_t iod_ki_link2(const azel_t obs[], const vec3_t site[], int n,
                          double mu, orbit_state_t *result) {
    if (n < 6) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n > 361) {
        n = 361;
    }
    int na = n / 3;
    if (na < 3) {
        na = 3;
    }
    int nb = n / 3;
    if (nb < 3) {
        nb = 3;
    }
    ki_attr_t A, B;
    if (ki_fit_attr(obs, site, 0, na - 1, &A) != 0) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    if (ki_fit_attr(obs, site, n - nb, n - 1, &B) != 0) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    /* Стартеры: сетка rho */
    /* Мультистарт: все 25 комбинаций сетки -> Ньютон -> отбор по угловой
     * невязке полной дуги (аналог норм совместимости chi4 в статье). */
    const double grid[] = {600, 1500, 4000, 12000, 42000};
    double best_score = 1e300;
    vec3_t best_r = {0, 0, 0}, best_v = {0, 0, 0};
    int found = 0;
    double t_mid = obs[n / 2].timestamp;
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 5; j++) {
            double xs[4] = {grid[i], 0, grid[j], 0};
            double xf[4];
            double fres = ki_newton(&A, &B, xs, mu, xf);
            if (fres > 1e-6) {
                continue; /* не сошёлся к законам сохранения */
            }
            vec3_t rA, vA, cA, lA;
            double EA;
            ki_state(&A, xf[0], xf[1], mu, &rA, &vA, &cA, &EA, &lA);
            if (vec3_norm(&rA) < IOD_EARTH_RADIUS) {
                continue;
            }
            double sc = ki_score(&rA, &vA, A.t, obs, site, n, mu);
            /* физичность */
            double rn0 = vec3_norm(&rA), vn0 = vec3_dot(&vA, &vA);
            double eps0 = vn0 / 2 - mu / rn0;
            double aa = (fabs(eps0) > 1e-12) ? -mu / (2 * eps0) : -1.0;
            if (aa <= 0) {
                continue;
            }
            vec3_t hh0;
            vec3_cross(&rA, &vA, &hh0);
            double ee = 1.0 - vec3_dot(&hh0, &hh0) / (mu * aa);
            if (ee < 0 || ee >= 1) {
                continue;
            }
#ifdef XDBG
            fprintf(stderr,
                    "[ki] cand (%.0f,%.0f)->(%.1f,%.3f,%.1f,%.3f) |F|=%.1e "
                    "score=%.3e\n",
                    xs[0], xs[2], xf[0], xf[1], xf[2], xf[3], sqrt(fres), sc);
#endif
            if (sc < best_score) {
                best_score = sc;
                iodx_propagate(&rA, &vA, t_mid - A.t, mu, &best_r, &best_v);
                found = 1;
            }
        }
    }
    if (!found) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    vec3_t rm = best_r, vm = best_v;
    /* Финальная доводка по всем наблюдениям: связка интегралов Кеплера даёт
     * предварительную орбиту, ограниченную точностью квадратичных фитов
     * атрибутабла; 6-мерный LM по исходным наблюдениям снимает это ограничение.
     */
    iodx_refine_ls(&rm, &vm, t_mid, obs, site, n, mu, 30);
    if (vec3_norm(&rm) < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    double rn = vec3_norm(&rm), vn2 = vec3_dot(&vm, &vm);
    double eps = vn2 / 2 - mu / rn;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t hh;
    vec3_cross(&rm, &vm, &hh);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&hh, &hh) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = rm;
    result->velocity = vm;
    result->epoch = t_mid;
    return IOD_SUCCESS;
}
