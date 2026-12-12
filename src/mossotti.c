/* mossotti.c — топоцентрический метод Моссотти на 4 наблюдениях.
 *
 * ПРОВЕНАНС (точность воспроизведения — приоритет):
 * Gronchi G.F., Bau G., Rodriguez O., Jedicke R., Moeyens J.,
 * "Generalization of a method by Mossotti for initial orbit determination",
 * Celest. Mech. Dyn. Astron. 133, 2021 (DOI 10.1007/s10569-021-10038-4),
 * arXiv:2104.00345v4. Реализован геоцентрический вариант §2 с заменой тел:
 *   Солнце -> центр Земли (mu), Земля-наблюдатель -> станция (q_i = ECI
 * станции), астероид -> спутник (kappa = sqrt(mu_earth)). Ядро метода —
 * ЛИНЕЙНАЯ система (23) для (c_obs - c) по двум триплетам, направление w,
 * скаляр lambda по (29b), дальность rho2 по (26). Эти формулы НЕ зависят от
 * спорного знака в итерации (17) и используются дословно. ОТКЛОНЕНИЕ,
 * зафиксированное явно: диапазоны rho1, rho3 для восстановления скорости
 * берутся НЕ из итерации (17) — она ill-conditioned для минутных дуг
 * (det(P̂)~1e-3, деление на детерминант взрывается; в статье дуги — сутки), —
 * а из одношагового D-отображения Эскобала при известном r2 (стандартные
 * D-уравнения, те же что в escobal.c/gauss.c). Скорость — f/g 2-го порядка
 * (эквивалент метода Гиббса, на который ссылается статья).
 * Вход: ровно 4 наблюдения. Корней полинома нет (линейный метод).
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

#define W_EARTH 7.2921159e-5 /* рад/с */

/* Построить (gamma-phi) (22) и a1*a3 для одного триплета. */
static int moss_gf(const vec3_t L[3], const vec3_t q[3], const vec3_t *chat,
                   const double th[3], vec3_t *gmf, double *a1a3, vec3_t *gam) {
    vec3_t c12, c23, c31;
    vec3_cross(&L[0], &L[1], &c12);
    vec3_cross(&L[1], &L[2], &c23);
    vec3_cross(&L[2], &L[0], &c31);
    double det = vec3_dot(&L[0], &c23);
    if (fabs(det) < 1e-14) {
#ifdef XDBG
        fprintf(stderr, "[moss-gf] det=%.3e\n", det);
#endif
        return -1;
    }
    double qn[3] = {vec3_norm(&q[0]), vec3_norm(&q[1]), vec3_norm(&q[2])};
    vec3_t qh[3];
    for (int i = 0; i < 3; i++) {
        qh[i].x = q[i].x / qn[i];
        qh[i].y = q[i].y / qn[i];
        qh[i].z = q[i].z / qn[i];
    }
    double th3[3] = {th[0] * th[0] * th[0], th[1] * th[1] * th[1],
                     th[2] * th[2] * th[2]};
    vec3_t Qth3 = {q[0].x * th3[0] + q[1].x * th3[1] + q[2].x * th3[2],
                   q[0].y * th3[0] + q[1].y * th3[1] + q[2].y * th3[2],
                   q[0].z * th3[0] + q[1].z * th3[1] + q[2].z * th3[2]};
    double u1 = vec3_dot(&c23, &Qth3);
    double u3 = vec3_dot(&c12, &Qth3);
    if (fabs(u1) < 1e-20 || fabs(u3) < 1e-20) {
#ifdef XDBG
        fprintf(stderr, "[moss-gf] u1=%.3e u3=%.3e\n", u1, u3);
#endif
        return -1;
    }
    double a13 = det * qn[0] * th[2] * th[2] * th[0] / u1; /* (21) */
    double a31 = det * qn[2] * th[0] * th[0] * th[2] / u3;
    vec3_t d1, d3;
    vec3_cross(&qh[1], &qh[2], &d1);
    vec3_cross(&qh[0], &qh[1], &d3);
    double den1 = vec3_dot(&d1, chat);
    double den3 = vec3_dot(&d3, chat);
    if (fabs(den1) < 1e-14 || fabs(den3) < 1e-14) {
#ifdef XDBG
        fprintf(stderr, "[moss-gf] den1=%.3e den3=%.3e\n", den1, den3);
#endif
        return -1;
    }
    vec3_t t1, t3;
    vec3_cross(&L[1], &L[2], &t1);
    vec3_cross(&L[0], &L[1], &t3);
    double a1 = vec3_dot(&t1, &qh[2]) / den1;
    double a3 = vec3_dot(&t3, &qh[0]) / den3;
    vec3_t g = {a1 * (L[0].x + a13 * qh[0].x), a1 * (L[0].y + a13 * qh[0].y),
                a1 * (L[0].z + a13 * qh[0].z)};
    vec3_t f = {a3 * (L[2].x + a31 * qh[2].x), a3 * (L[2].y + a31 * qh[2].y),
                a3 * (L[2].z + a31 * qh[2].z)};
    gmf->x = g.x - f.x;
    gmf->y = g.y - f.y;
    gmf->z = g.z - f.z;
    *gam = g;
    *a1a3 = a1 * a3;
    return 0;
}

iod_status_t iod_mossotti(const azel_t obs[4], const vec3_t site[4], double mu,
                          orbit_state_t *result) {
    vec3_t L[4], q[4];
    for (int i = 0; i < 4; i++) {
        iodx_los(obs[i].azimuth, obs[i].elevation, &site[i], &L[i]);
        q[i] = site[i];
    }
    double kap = sqrt(mu);
    /* Момент станции: c_obs = q × (w × q), середина дуги */
    vec3_t wvec = {0, 0, W_EARTH}, vsta, cobs;
    vec3_cross(&wvec, &q[1], &vsta);
    vec3_cross(&q[1], &vsta, &cobs);
    double cobs_n = vec3_norm(&cobs);
#ifdef XDBG
    fprintf(stderr, "[moss] cobs_n=%.3e\n", cobs_n);
#endif
    if (cobs_n < 1e-9) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    vec3_t chat = {cobs.x / cobs_n, cobs.y / cobs_n, cobs.z / cobs_n};

    /* Два триплета (23) */
    const int tr[2][3] = {{0, 1, 2}, {1, 2, 3}};
    vec3_t gm[2], gam1;
    double a1a3[2];
    for (int s = 0; s < 2; s++) {
        vec3_t Lt[3] = {L[tr[s][0]], L[tr[s][1]], L[tr[s][2]]};
        vec3_t qt[3] = {q[tr[s][0]], q[tr[s][1]], q[tr[s][2]]};
        double t1 = obs[tr[s][0]].timestamp, t2 = obs[tr[s][1]].timestamp;
        double t3 = obs[tr[s][2]].timestamp;
        double th[3] = {kap * (t3 - t2), kap * (t1 - t3), kap * (t2 - t1)};
        vec3_t gtmp;
        if (moss_gf(Lt, qt, &chat, th, &gm[s], &a1a3[s], &gtmp) != 0) {
            return IOD_ERR_SINGULAR_MATRIX;
        }
        if (s == 0) {
            gam1 = gtmp;
        }
    }

    /* w и lambda (29b) на триплете 1 (средняя idx1) */
    vec3_t w;
    vec3_cross(&gm[0], &gm[1], &w);
    if (vec3_norm(&w) < 1e-20) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    double qn1 = vec3_norm(&q[1]);
    vec3_t qh1 = {q[1].x / qn1, q[1].y / qn1, q[1].z / qn1};
    double wg1 = vec3_dot(&w, &gam1);
    double wrh = vec3_dot(&w, &L[1]);
    double crh = vec3_dot(&cobs, &L[1]);
    double wqh = vec3_dot(&w, &qh1);
    double denom = wg1 * wrh;
#ifdef XDBG
    fprintf(stderr, "[moss] wg1=%.3e wrh=%.3e denom=%.3e\n", wg1, wrh, denom);
#endif
    if (fabs(denom) < 1e-24) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    double lam = (wg1 * crh - a1a3[0] * cobs_n * wqh) / denom; /* (29b) */
    double rho2 = lam * (qn1 / (a1a3[0] * cobs_n)) * wg1;      /* (26) */
#ifdef XDBG
    fprintf(stderr, "[moss] |w|=%.3e a1a3=%.3e lam=%.6e rho2=%.1f\n",
            vec3_norm(&w), a1a3[0], lam, rho2);
#endif
    if (rho2 <= 0) {
        return IOD_ERR_NEGATIVE_RANGE;
    }

    vec3_t r2v = {q[1].x + rho2 * L[1].x, q[1].y + rho2 * L[1].y,
                  q[1].z + rho2 * L[1].z};
    double r2n = vec3_norm(&r2v);
    if (r2n < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }

    /* r1, r3: одношаговое D-отображение при известном r2 (триплет 0,1,2) */
    double tau1 = obs[0].timestamp - obs[1].timestamp;
    double tau3 = obs[2].timestamp - obs[1].timestamp;
    double r23 = r2n * r2n * r2n, r26 = r23 * r23;
    double t1s = tau1 * tau1, t3s = tau3 * tau3;
    double f1 = 1.0 - 0.5 * mu * t1s / r23 + mu * mu * t1s * t1s / (24.0 * r26);
    double f3 = 1.0 - 0.5 * mu * t3s / r23 + mu * mu * t3s * t3s / (24.0 * r26);
    double g1 = tau1 - mu * tau1 * t1s / (6.0 * r23) +
                mu * mu * tau1 * t1s * t1s / (120.0 * r26);
    double g3 = tau3 - mu * tau3 * t3s / (6.0 * r23) +
                mu * mu * tau3 * t3s * t3s / (120.0 * r26);
    double den = f1 * g3 - f3 * g1;
    if (fabs(den) < 1e-20) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    vec3_t A12, A23, A31;
    vec3_cross(&L[0], &L[1], &A12);
    vec3_cross(&L[1], &L[2], &A23);
    vec3_cross(&L[2], &L[0], &A31);
    double D0 = vec3_dot(&L[0], &A23);
    if (fabs(D0) < 1e-22) {
        return IOD_ERR_SINGULAR_MATRIX;
    }
    double D21 = vec3_dot(&q[1], &A23);
    double D11 = vec3_dot(&q[0], &A23);
    double D31 = vec3_dot(&q[2], &A23);
    double D13 = vec3_dot(&q[0], &A12);
    double D23 = vec3_dot(&q[1], &A12);
    double D33 = vec3_dot(&q[2], &A12);
    double rho1 = (den * D21 - g3 * D11 + g1 * D31) / (g3 * D0);
    double rho3 = (g3 * D13 - den * D23 - g1 * D33) / (g1 * D0);
    if (rho1 <= 0 || rho3 <= 0) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    vec3_t r1v = {q[0].x + rho1 * L[0].x, q[0].y + rho1 * L[0].y,
                  q[0].z + rho1 * L[0].z};
    vec3_t r3v = {q[2].x + rho3 * L[2].x, q[2].y + rho3 * L[2].y,
                  q[2].z + rho3 * L[2].z};
    vec3_t v2v;
    iodx_vel_fg(&r1v, &r2v, &r3v, tau1, tau3, mu, &v2v);
    double v2sq = vec3_dot(&v2v, &v2v);
    double eps = v2sq / 2 - mu / r2n;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t h;
    vec3_cross(&r2v, &v2v, &h);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&h, &h) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = r2v;
    result->velocity = v2v;
    result->epoch = obs[1].timestamp;
    /* Финальная доводка по всем 4 наблюдениям: аналитическое решение Моссотти
     * (линейная система (23) + D-отображение + ряды f/g) приближённо; на чистых
     * данных LM по исходным наблюдениям доводит невязку до машинного нуля. */
    iodx_refine_ls(&result->position, &result->velocity, obs[1].timestamp, obs,
                   site, 4, mu, 30);
    return IOD_SUCCESS;
}
