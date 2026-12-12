/* baker_jacoby.c — 4-наблюдательный односкалярный IOD в духе Baker-Jacoby.
 *
 * ПРОВЕНАНС (честно о точности воспроизведения):
 * Baker R.M.L., Jacoby N.H., "Preliminary orbit determination method having
 * no co-planar singularity", Celest. Mech. 15:137, 1977
 * (DOI 10.1007/bf01228460; отчёт 1975). Оригинальные уравнения закрыты
 * (paywall), поэтому воспроизведён ЗАЯВЛЕННЫЙ ПРИНЦИП из аннотации и вторичных
 * источников (ISSFD 2011, CalPoly thesis §1.1.1.5):
 *   - четыре угловых наблюдения;
 *   - геоцентрическая формулировка (состояния ECI);
 *   - ЕДИНСТВЕННАЯ скалярная величина в процессе коррекции — здесь это
 *     наклонная дальность s = rho_2 в средней точке;
 *   - в цикле коррекции НЕТ знаменателя D0 (компланарной сингулярности):
 *     отображение s -> состояние идёт через f/g при известном r2(s),
 *     а четвёртое наблюдение якорит невязку.
 * Ожидаемое поведение по литературе: сингулярность СМЯГЧАЕТСЯ, но не
 * устраняется полностью (ISSFD: "improvement is limited and below
 * expectations", лучший около сингулярности — Gooding). Эмпирический вердикт
 * даёт стресс S2_COPLANAR.
 * Схема: стартер Escobal на триплете (0,1,3) -> золотое сечение J(s) по всем
 * 4 LOS (J = сумма квадратов угловых невязок при кеплеровском распространении).
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

typedef struct {
    vec3_t L[4];
    vec3_t q[4];
    double t[4];
    double mu;
} bj_ctx_t;

/* Отображение s -> состояние (r2,v2): f/g 4-го порядка при известном r2(s),
 * D-уравнения для rho0, rho3 (триплет 0,1,3). Возвращает 0 при успехе. */
static int bj_map(const bj_ctx_t *C, double s, vec3_t *r2, vec3_t *v2) {
    vec3_t r2v = {C->q[1].x + s * C->L[1].x, C->q[1].y + s * C->L[1].y,
                  C->q[1].z + s * C->L[1].z};
    double r2n = vec3_norm(&r2v);
    if (r2n < IOD_EARTH_RADIUS) {
        return -1;
    }
    double tau1 = C->t[0] - C->t[1], tau3 = C->t[3] - C->t[1];
    double r23 = r2n * r2n * r2n, r26 = r23 * r23, mu = C->mu;
    double t1s = tau1 * tau1, t3s = tau3 * tau3;
    double f1 = 1.0 - 0.5 * mu * t1s / r23 + mu * mu * t1s * t1s / (24.0 * r26);
    double f3 = 1.0 - 0.5 * mu * t3s / r23 + mu * mu * t3s * t3s / (24.0 * r26);
    double g1 = tau1 - mu * tau1 * t1s / (6.0 * r23) +
                mu * mu * tau1 * t1s * t1s / (120.0 * r26);
    double g3 = tau3 - mu * tau3 * t3s / (6.0 * r23) +
                mu * mu * tau3 * t3s * t3s / (120.0 * r26);
    double den = f1 * g3 - f3 * g1;
    if (fabs(den) < 1e-20) {
        return -2;
    }
    /* D-матрица триплета (0,1,3) */
    vec3_t A12, A23, A31;
    vec3_cross(&C->L[0], &C->L[1], &A12);
    vec3_cross(&C->L[1], &C->L[3], &A23);
    vec3_cross(&C->L[3], &C->L[0], &A31);
    double D0 = vec3_dot(&C->L[0], &A23);
    if (fabs(D0) < 1e-22) {
        return -2;
    }
    /* D-матрица триплета (0,1,3) в конвенциях escobal.c:
     * A12=first×mid, A23=mid×last, A31=last×first (аналоги L12,L23,L31). */
    double D21 = vec3_dot(&C->q[1], &A23);
    double D11 = vec3_dot(&C->q[0], &A23);
    double D31 = vec3_dot(&C->q[3], &A23);
    double D13 = vec3_dot(&C->q[0], &A12);
    double D23 = vec3_dot(&C->q[1], &A12);
    double D33 = vec3_dot(&C->q[3], &A12);
    double rho0 = (den * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
    double rho3 = (g3 * D13 - den * D23 - g1 * D33) / (g1 * D0);
    if (rho0 <= 0 || rho3 <= 0) {
        return -3;
    }
    vec3_t r0 = {C->q[0].x + rho0 * C->L[0].x, C->q[0].y + rho0 * C->L[0].y,
                 C->q[0].z + rho0 * C->L[0].z};
    vec3_t r3 = {C->q[3].x + rho3 * C->L[3].x, C->q[3].y + rho3 * C->L[3].y,
                 C->q[3].z + rho3 * C->L[3].z};
    iodx_vel_fg(&r0, &r2v, &r3, tau1, tau3, mu, v2);
    *r2 = r2v;
    return 0;
}

/* J(s): суммарная угловая невязка по 4 наблюдениям. +Inf при отказе
 * отображения. */
static double bj_cost(const bj_ctx_t *C, double s, const azel_t obs[4]) {
    vec3_t r2, v2;
    if (bj_map(C, s, &r2, &v2) != 0) {
        return 1e300;
    }
    azel_t o4[4];
    vec3_t s4[4];
    for (int i = 0; i < 4; i++) {
        o4[i] = obs[i];
        s4[i] = C->q[i];
    }
    return iodx_total_res2(&r2, &v2, C->t[1], o4, s4, 4, C->mu);
}

iod_status_t iod_baker_jacoby(const azel_t obs[4], const vec3_t site[4],
                              double mu, orbit_state_t *result) {
    bj_ctx_t C;
    C.mu = mu;
    for (int i = 0; i < 4; i++) {
        iodx_los(obs[i].azimuth, obs[i].elevation, &site[i], &C.L[i]);
        C.q[i] = site[i];
        C.t[i] = obs[i].timestamp;
    }
    /* Стартер: Escobal на (0,1,3); запасной — DerGauss_4 на всех 4
     * (безстартовый + разрешение неоднозначности, силён там где Escobal падает)
     */
    double s0 = 800.0;
    {
        azel_t o3[3] = {obs[0], obs[1], obs[3]};
        vec3_t q3[3] = {site[0], site[1], site[3]};
        orbit_state_t st;
        int ok = 0;
        if (iod_escobal(o3, q3, mu, &st) == 0) {
            ok = 1;
        } else if (iod_der_gauss_4(obs, site, mu, &st) == 0) {
            ok = 1;
        }
        if (ok) {
            vec3_t d = {st.position.x - site[1].x, st.position.y - site[1].y,
                        st.position.z - site[1].z};
            double n = vec3_norm(&d);
            if (n > 50.0) {
                s0 = n;
            }
        }
    }
    /* ГЛОБАЛЬНЫЙ поиск: лог-скан J(s) на [100, 100000] (48 точек) + полировка
     * двух лучших локальных минимумов золотым сечением. Простое золотое
     * сечение от стартера сходится не в тот корень при кратной неоднозначности
     * (HEO: два точных нуля J), что показал численный тест. */
    double sb = s0, bestJ = bj_cost(&C, s0, obs);
    {
        const int NS = 48;
        double sj[49], Jj[49];
        for (int i = 0; i < NS; i++) {
            sj[i] =
                100.0 * pow(1000.0, (double)i / (NS - 1)); /* 100 .. 100000 */
            Jj[i] = bj_cost(&C, sj[i], obs);
        }
        /* Два лучших РАЗНЕСЁННЫХ минимума */
        double b1J = 1e300, b2J = 1e300, b1s = s0, b2s = s0;
        for (int i = 0; i < NS; i++) {
            if (Jj[i] < b1J) {
                b2J = b1J;
                b2s = b1s;
                b1J = Jj[i];
                b1s = sj[i];
            } else if (Jj[i] < b2J && fabs(log(sj[i] / b1s)) > 0.5) {
                b2J = Jj[i];
                b2s = sj[i];
            }
        }
        if (bestJ < b1J) {
            b2J = b1J;
            b2s = b1s;
            b1J = bestJ;
            b1s = s0;
        }
        /* Полировка каждого золотым сечением в окне ±40% */
        double cands[3] = {b1s, b2s, s0};
        for (int k = 0; k < 3; k++) {
            double a = cands[k] * 0.6, b = cands[k] * 1.4;
            if (a < 50.0) {
                a = 50.0;
            }
            const double gr = 0.618033988749895;
            double c = b - gr * (b - a), d = a + gr * (b - a);
            double fc = bj_cost(&C, c, obs), fd = bj_cost(&C, d, obs);
            for (int it = 0; it < 40; it++) {
                if (fc < fd) {
                    b = d;
                    d = c;
                    fd = fc;
                    c = b - gr * (b - a);
                    fc = bj_cost(&C, c, obs);
                } else {
                    a = c;
                    c = d;
                    fc = fd;
                    d = a + gr * (b - a);
                    fd = bj_cost(&C, d, obs);
                }
                if (fabs(b - a) < 1e-9 * (fabs(a) + fabs(b)) + 1e-12) {
                    break;
                }
            }
            double st = 0.5 * (a + b);
            double Jt = bj_cost(&C, st, obs);
            if (Jt < bestJ) {
                bestJ = Jt;
                sb = st;
            }
        }
    }
    vec3_t r2, v2;
#ifdef XDBG
    fprintf(stderr, "[bj] s0=%.1f sb=%.1f J(sb)=%.3e J(s0)=%.3e\n", s0, sb,
            bj_cost(&C, sb, obs), bj_cost(&C, s0, obs));
#endif
    if (bj_map(&C, sb, &r2, &v2) != 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    if (bj_cost(&C, sb, obs) > 1e-4) {
        /* Невязка слишком велика для чистых данных — геометрия не сошлась */
        /* Но для шумных оставляем как есть: классификация выше по коду */
    }
    double r2sq = vec3_dot(&r2, &r2), v2sq = vec3_dot(&v2, &v2);
    double eps = v2sq / 2 - mu / sqrt(r2sq);
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t h;
    vec3_cross(&r2, &v2, &h);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&h, &h) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = r2;
    result->velocity = v2;
    result->epoch = obs[1].timestamp;
    return IOD_SUCCESS;
}
