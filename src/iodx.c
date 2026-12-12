/* iodx.c — общие хелперы для расширенных angles-only IOD методов.
 * Используются: baker_jacoby.c, gooding_n.c, der_gauss.c, sysrange.c,
 * mossotti.c, ki_link2.c. Существующие файлы не трогает. */
#include "iod.h"
#include <math.h>

/* Топoцентрический Az/El -> ECI единичный LOS (та же конвенция, что в gauss.c).
 */
void iodx_los(double az, double el, const vec3_t *station_eci,
              vec3_t *los_eci) {
    vec3_t sez;
    sez.x = -cos(el) * cos(az);
    sez.y = cos(el) * sin(az);
    sez.z = sin(el);
    double r_norm = vec3_norm(station_eci);
    vec3_t z = {station_eci->x / r_norm, station_eci->y / r_norm,
                station_eci->z / r_norm};
    vec3_t k = {0.0, 0.0, 1.0};
    vec3_t east, south;
    vec3_cross(&k, &z, &east);
    double en = vec3_norm(&east);
    if (en > 1e-15) {
        east.x /= en;
        east.y /= en;
        east.z /= en;
    } else {
        east.x = 0.0;
        east.y = 1.0;
        east.z = 0.0;
    }
    vec3_cross(&east, &z, &south);
    los_eci->x = sez.x * south.x + sez.y * east.x + sez.z * z.x;
    los_eci->y = sez.x * south.y + sez.y * east.y + sez.z * z.y;
    los_eci->z = sez.x * south.z + sez.y * east.z + sez.z * z.z;
    vec3_normalize(los_eci);
}

/* Кеплеровское распространение состояния (универсальные переменные). */
void iodx_propagate(const vec3_t *r0, const vec3_t *v0, double dt, double mu,
                    vec3_t *r_out, vec3_t *v_out) {
    double r0_norm = vec3_norm(r0);
    double v0_sq = vec3_dot(v0, v0);
    double vr0 = vec3_dot(r0, v0) / r0_norm;
    double alpha = 2.0 / r0_norm - v0_sq / mu;
    double f, g, f_dot, g_dot;
    if (kepler_universal(dt, r0_norm, vr0, alpha, mu, &f, &g, &f_dot, &g_dot) !=
        0) {
        double r03 = r0_norm * r0_norm * r0_norm;
        f = 1.0 - 0.5 * mu * dt * dt / r03;
        g = dt - mu * dt * dt * dt / (6.0 * r03);
        f_dot = -mu * dt / r03;
        g_dot = f;
    }
    r_out->x = f * r0->x + g * v0->x;
    r_out->y = f * r0->y + g * v0->y;
    r_out->z = f * r0->z + g * v0->z;
    v_out->x = f_dot * r0->x + g_dot * v0->x;
    v_out->y = f_dot * r0->y + g_dot * v0->y;
    v_out->z = f_dot * r0->z + g_dot * v0->z;
}

/* ECI положение спутника -> топоцентрические Az/El. */
void iodx_azel(const vec3_t *r_sat, const vec3_t *sta_eci, double *az,
               double *el) {
    vec3_t dr = {r_sat->x - sta_eci->x, r_sat->y - sta_eci->y,
                 r_sat->z - sta_eci->z};
    double n = vec3_norm(&dr);
    vec3_t los = {dr.x / n, dr.y / n, dr.z / n};
    double sn = vec3_norm(sta_eci);
    vec3_t z = {sta_eci->x / sn, sta_eci->y / sn, sta_eci->z / sn};
    vec3_t k = {0, 0, 1}, east, south;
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
    vec3_cross(&east, &z, &south);
    *az = atan2(vec3_dot(&los, &east), -vec3_dot(&los, &south));
    *el = asin(vec3_dot(&los, &z));
}

/* Завёрнутая угловая невязка Az. */
double iodx_daz(double az_obs, double az_calc) {
    double d = az_obs - az_calc;
    while (d > IOD_PI) {
        d -= 2 * IOD_PI;
    }
    while (d < -IOD_PI) {
        d += 2 * IOD_PI;
    }
    return d;
}

/* Скорость в средней точке по трём положениям через f/g 4-го порядка
 * (эквивалент Гиббса для коротких дуг; не требует компланарности;
 * 4-й порядок важен для вытянутых орбит). */
void iodx_vel_fg(const vec3_t *r1, const vec3_t *r2, const vec3_t *r3,
                 double tau1, double tau3, double mu, vec3_t *v2) {
    double r2n = vec3_norm(r2);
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
        v2->x = v2->y = v2->z = 0.0;
        return;
    }
    v2->x = (-f3 * r1->x + f1 * r3->x) / den;
    v2->y = (-f3 * r1->y + f1 * r3->y) / den;
    v2->z = (-f3 * r1->z + f1 * r3->z) / den;
}

/* Суммарная угловая невязка состояния (r,v @ t_ref) по дуге. */
double iodx_total_res2(const vec3_t *r, const vec3_t *v, double t_ref,
                       const azel_t obs[], const vec3_t sta[], int n,
                       double mu) {
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        vec3_t rp, vp;
        iodx_propagate(r, v, obs[i].timestamp - t_ref, mu, &rp, &vp);
        double az_c, el_c;
        iodx_azel(&rp, &sta[i], &az_c, &el_c);
        double da = iodx_daz(obs[i].azimuth, az_c);
        double de = obs[i].elevation - el_c;
        s += da * da + de * de;
    }
    return s;
}

/* Центральный разностный якобиан наблюдения (2x6): d(az,el)/d(state).
 * Является частью поддерживающего слоя (используется admissible.c), а не
 * самостоятельным IOD-методом. */
void observation_jacobian_c(const vec3_t *r, const vec3_t *v, double dt,
                            const vec3_t *sta_eci, double mu, double H[2][6]) {
    double eps_base = sqrt(2.220446049250313e-16);
    double x0[6] = {r->x, r->y, r->z, v->x, v->y, v->z};
    vec3_t r_prop0, v_prop0;
    iodx_propagate(r, v, dt, mu, &r_prop0, &v_prop0);
    (void)r_prop0;
    (void)v_prop0;
    for (int i = 0; i < 6; i++) {
        double dx = eps_base * fmax(1.0, fabs(x0[i]));
        double x_plus[6], x_minus[6];
        for (int k = 0; k < 6; k++) {
            x_plus[k] = x0[k];
            x_minus[k] = x0[k];
        }
        x_plus[i] += dx;
        x_minus[i] -= dx;
        vec3_t rp = {x_plus[0], x_plus[1], x_plus[2]};
        vec3_t vp = {x_plus[3], x_plus[4], x_plus[5]};
        vec3_t rm = {x_minus[0], x_minus[1], x_minus[2]};
        vec3_t vm = {x_minus[3], x_minus[4], x_minus[5]};
        vec3_t rpp, vpp, rpm, vpm;
        iodx_propagate(&rp, &vp, dt, mu, &rpp, &vpp);
        iodx_propagate(&rm, &vm, dt, mu, &rpm, &vpm);
        double az_p, el_p, az_m, el_m;
        iodx_azel(&rpp, sta_eci, &az_p, &el_p);
        iodx_azel(&rpm, sta_eci, &az_m, &el_m);
        double daz = az_p - az_m;
        while (daz > IOD_PI) {
            daz -= 2 * IOD_PI;
        }
        while (daz < -IOD_PI) {
            daz += 2 * IOD_PI;
        }
        H[0][i] = daz / (2 * dx);
        H[1][i] = (el_p - el_m) / (2 * dx);
    }
}

/* Финальная доводка предварительной орбиты: демпфированный Гаусс–Ньютон
 * (метод Левенберга–Марквардта) по ВСЕМ наблюдениям дуги, минимизирующий
 * сумму квадратных невязок az/el. Предварительные решения методов (растр,
 * полиномиальные атрибутаблы, связка интегралов Кеплера) ограничены точностью
 * полиномиальной аппроксимации наблюдений; доводка по исходным наблюдениям
 * снимает это ограничение: на чистых данных невязка стремится к машинному
 * нулю.
 * Принимается только шаг, уменьшающий невязку (защита от расходимости).
 * Обновляет *r, *v на месте; возвращает финальную невязку (сумму кв.). */
double iodx_refine_ls(vec3_t *r, vec3_t *v, double t_ref, const azel_t obs[],
                      const vec3_t sta[], int n, double mu, int max_iter) {
    if (n < 3 || n > 361) {
        return 1e99;
    }
    double x[6] = {r->x, r->y, r->z, v->x, v->y, v->z};
    double res_cur = iodx_total_res2(r, v, t_ref, obs, sta, n, mu);
    double lambda = 1e-3;
    double y[722], H[722][6];
    int rows = 2 * n;
    for (int it = 0; it < max_iter; it++) {
        for (int i = 0; i < n; i++) {
            double dt = obs[i].timestamp - t_ref;
            vec3_t r0 = {x[0], x[1], x[2]}, v0 = {x[3], x[4], x[5]};
            vec3_t rp, vp;
            iodx_propagate(&r0, &v0, dt, mu, &rp, &vp);
            double azc, elc;
            iodx_azel(&rp, &sta[i], &azc, &elc);
            y[2 * i] = iodx_daz(obs[i].azimuth, azc);
            y[2 * i + 1] = obs[i].elevation - elc;
            double Hi[2][6];
            observation_jacobian_c(&r0, &v0, dt, &sta[i], mu, Hi);
            for (int k = 0; k < 6; k++) {
                H[2 * i][k] = Hi[0][k];
                H[2 * i + 1][k] = Hi[1][k];
            }
        }
        double HtH[6][6] = {{0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0},
                            {0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0},
                            {0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}};
        double Hty[6] = {0, 0, 0, 0, 0, 0};
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < 6; j++) {
                Hty[j] += H[i][j] * y[i];
                for (int k = 0; k < 6; k++) {
                    HtH[j][k] += H[i][j] * H[i][k];
                }
            }
        }
        int accepted = 0;
        for (int attempt = 0; attempt < 8 && !accepted; attempt++) {
            double A[6][6];
            for (int j = 0; j < 6; j++) {
                for (int k = 0; k < 6; k++) {
                    A[j][k] = HtH[j][k];
                }
            }
            for (int j = 0; j < 6; j++) {
                A[j][j] = HtH[j][j] * (1.0 + lambda) + 1e-12;
            }
            double inv[6][6];
            if (mat6_inv(A, inv) == 0) {
                double dx[6] = {0, 0, 0, 0, 0, 0};
                for (int i = 0; i < 6; i++) {
                    for (int k = 0; k < 6; k++) {
                        dx[i] += inv[i][k] * Hty[k];
                    }
                }
                double xnew[6];
                for (int i = 0; i < 6; i++) {
                    xnew[i] = x[i] + dx[i];
                }
                vec3_t rn = {xnew[0], xnew[1], xnew[2]};
                vec3_t vn = {xnew[3], xnew[4], xnew[5]};
                double res_new =
                    iodx_total_res2(&rn, &vn, t_ref, obs, sta, n, mu);
                if (res_new < res_cur) {
                    double dn = 0;
                    for (int i = 0; i < 6; i++) {
                        double d = xnew[i] - x[i];
                        dn += d * d;
                        x[i] = xnew[i];
                    }
                    res_cur = res_new;
                    lambda = fmax(lambda * 0.1, 1e-12);
                    accepted = 1;
                    if (sqrt(dn) < 1e-10 * (1.0 + fabs(res_cur))) {
                        break; /* сошлось */
                    }
                } else {
                    lambda *= 10.0;
                }
            } else {
                lambda *= 100.0;
            }
        }
        if (!accepted) {
            break;
        }
        if (lambda > 1e12) {
            break;
        }
    }
    r->x = x[0];
    r->y = x[1];
    r->z = x[2];
    v->x = x[3];
    v->y = x[4];
    v->z = x[5];
    return res_cur;
}

/* ======================================================================
 * Устойчивое ядро семейства Гаусса.
 *
 * Классическая итерация с фиксированной точкой
 *     r2 <- |R2 + rho2(r2)*L2|
 * расходится (отображение расширяющее). Вместо неё r2 ищется как корень
 * скалярной функции несогласованности
 *     F(r2) = |R2 + rho2(r2)*L2| - r2 = 0,
 * где rho2(r2) вычисляется из D-матрицы и коэф. Лагранжа f/g. Поиск:
 * скан по r2 в поисках смены знака + бисекция. Это гарантированно находит
 * физический корень на корректных дугах.
 * ====================================================================== */

/* f/g коэффициенты для заданного r2. order4: 1 — 4-й порядок, 0 — 2-й.
 * Возвращает 0 при успехе, -1 при ошибке. */
static int iodx_fg(double r2, double tau1, double tau3, double mu, int order4,
                   double *f1, double *f3, double *g1, double *g3) {
    double r2_cubed = r2 * r2 * r2;
    if (r2_cubed < 1e-30) {
        return -1;
    }
    if (order4) {
        double r2_sixth = r2_cubed * r2_cubed;
        double t1s = tau1 * tau1, t3s = tau3 * tau3;
        *f1 = 1.0 - 0.5 * mu * t1s / r2_cubed +
              (1.0 / 24.0) * mu * mu * t1s * t1s / r2_sixth;
        *f3 = 1.0 - 0.5 * mu * t3s / r2_cubed +
              (1.0 / 24.0) * mu * mu * t3s * t3s / r2_sixth;
        *g1 = tau1 - (1.0 / 6.0) * mu * tau1 * t1s / r2_cubed +
              (1.0 / 120.0) * mu * mu * tau1 * t1s * t1s / r2_sixth;
        *g3 = tau3 - (1.0 / 6.0) * mu * tau3 * t3s / r2_cubed +
              (1.0 / 120.0) * mu * mu * tau3 * t3s * t3s / r2_sixth;
    } else {
        *f1 = 1.0 - 0.5 * mu * tau1 * tau1 / r2_cubed;
        *f3 = 1.0 - 0.5 * mu * tau3 * tau3 / r2_cubed;
        *g1 = tau1 - (1.0 / 6.0) * mu * tau1 * tau1 * tau1 / r2_cubed;
        *g3 = tau3 - (1.0 / 6.0) * mu * tau3 * tau3 * tau3 / r2_cubed;
    }
    return 0;
}

/* rho2(r2) из D-матрицы. Возвращает rho2 или NAN при ошибке. */
static double iodx_rho2_of_r2(const iodx_gauss_ctx_t *ctx, double r2,
                              int order4) {
    double f1, f3, g1, g3;
    if (iodx_fg(r2, ctx->tau1, ctx->tau3, ctx->mu, order4, &f1, &f3, &g1,
                &g3) != 0) {
        return NAN;
    }
    double denom = f1 * g3 - f3 * g1;
    if (fabs(denom) < 1e-20) {
        return NAN;
    }
    double rho2 =
        (g3 * ctx->D12 - g1 * ctx->D32 - denom * ctx->D22) / (denom * ctx->D0);
    if (rho2 < 0.0 || !isfinite(rho2)) {
        return NAN;
    }
    return rho2;
}

/* F(r2) = |R2 + rho2(r2)*L2| - r2. NAN если r2 некорректен. */
static double iodx_gauss_F(const iodx_gauss_ctx_t *ctx, const vec3_t *R2,
                           const vec3_t *L2, double r2, int order4) {
    double rho2 = iodx_rho2_of_r2(ctx, r2, order4);
    if (!isfinite(rho2)) {
        return NAN;
    }
    vec3_t r2v = {R2->x + rho2 * L2->x, R2->y + rho2 * L2->y,
                  R2->z + rho2 * L2->z};
    return vec3_norm(&r2v) - r2;
}

double iodx_gauss_solve_r2(const iodx_gauss_ctx_t *ctx, const vec3_t *R2,
                           const vec3_t *L2, int order4) {
    /* Диапазон скана: от ниже типичной LEO-высоты до за GEO, с запасом. */
    double r_lo = 1000.0;
    double r_hi = 200000.0;
    const int N = 600;

    /* 1) Скан в поисках смены знака F. */
    double prev_r = r_lo;
    double prev_F = iodx_gauss_F(ctx, R2, L2, prev_r, order4);
    double lo = NAN, hi = NAN;
    for (int i = 1; i <= N; i++) {
        double r = r_lo + (r_hi - r_lo) * (double)i / (double)N;
        double F = iodx_gauss_F(ctx, R2, L2, r, order4);
        if (isfinite(F) && isfinite(prev_F) && prev_F * F <= 0.0 &&
            !(prev_F == 0.0 && F == 0.0)) {
            lo = prev_r;
            hi = r;
            break;
        }
        prev_r = r;
        prev_F = F;
    }
    if (!isfinite(lo)) {
        /* Не удалось найти смену знака — вернём отрицательный код. */
        return -1.0;
    }

    /* 2) Бисекция. */
    double F_lo = iodx_gauss_F(ctx, R2, L2, lo, order4);
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        double F_mid = iodx_gauss_F(ctx, R2, L2, mid, order4);
        if (!isfinite(F_mid)) {
            hi = mid;
            continue;
        }
        if (F_lo * F_mid <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
            F_lo = F_mid;
        }
        if (hi - lo < 1e-7) {
            break;
        }
    }
    double r2 = 0.5 * (lo + hi);
    /* Финальная проверка: корень должен быть физическим. */
    double F_root = iodx_gauss_F(ctx, R2, L2, r2, order4);
    if (!isfinite(F_root) || fabs(F_root) > 1e-3) {
        return -2.0;
    }
    if (r2 <= 0.0) {
        return -3.0;
    }
    return r2;
}
