#include "iod.h"
#include <math.h>
#include <string.h>
#include <stdint.h>
#ifdef XDBG
#include <stdio.h>
#endif

static void kepler_propagate_adm(const vec3_t *r0, const vec3_t *v0, double dt,
                                 double mu, vec3_t *r_out, vec3_t *v_out) {
    double r0_norm = vec3_norm(r0);
    double v0_sq = vec3_dot(v0, v0);
    double vr0 = vec3_dot(r0, v0) / r0_norm;
    double alpha = 2 / r0_norm - v0_sq / mu;
    double f, g, fd, gd;
    if (kepler_universal(dt, r0_norm, vr0, alpha, mu, &f, &g, &fd, &gd) != 0) {
        double rc = r0_norm * r0_norm * r0_norm;
        f = 1 - 0.5 * mu * dt * dt / rc;
        g = dt - mu * dt * dt * dt / (6 * rc);
        fd = -mu * dt / rc;
        gd = f;
    }
    r_out->x = f * r0->x + g * v0->x;
    r_out->y = f * r0->y + g * v0->y;
    r_out->z = f * r0->z + g * v0->z;
    v_out->x = fd * r0->x + gd * v0->x;
    v_out->y = fd * r0->y + gd * v0->y;
    v_out->z = fd * r0->z + gd * v0->z;
}

static void compute_azel_adm(const vec3_t *r_sat, const vec3_t *sta, double *az,
                             double *el) {
    vec3_t dr = {r_sat->x - sta->x, r_sat->y - sta->y, r_sat->z - sta->z};
    double n = vec3_norm(&dr);
    vec3_t los = {dr.x / n, dr.y / n, dr.z / n};
    double sn = vec3_norm(sta);
    vec3_t z = {sta->x / sn, sta->y / sn, sta->z / sn};
    vec3_t k = {0, 0, 1};
    vec3_t east;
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
    *az = atan2(vec3_dot(&los, &east), -vec3_dot(&los, &south));
    *el = asin(vec3_dot(&los, &z));
}

static void azel_to_los_adm(double az, double el, const vec3_t *sta,
                            vec3_t *los_eci) {
    double ce = cos(el);
    double sez_x = -ce * cos(az), sez_y = ce * sin(az), sez_z = sin(el);
    double sn = vec3_norm(sta);
    vec3_t z = {sta->x / sn, sta->y / sn, sta->z / sn};
    vec3_t k = {0, 0, 1};
    vec3_t east;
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
    los_eci->x = sez_x * south.x + sez_y * east.x + sez_z * z.x;
    los_eci->y = sez_x * south.y + sez_y * east.y + sez_z * z.y;
    los_eci->z = sez_x * south.z + sez_y * east.z + sez_z * z.z;
    double n = vec3_norm(los_eci);
    los_eci->x /= n;
    los_eci->y /= n;
    los_eci->z /= n;
}

static uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

static double rand_uni(uint64_t *seed, double a, double b) {
    return a + (b - a) * (double)(xorshift64(seed) & 0xFFFFFF) / 16777216.0;
}

// analytic rho bounds
static int rho_bounds_analytic(const vec3_t *los, const vec3_t *sta,
                               double *rho_min, double *rho_max) {
    double sn = vec3_norm(sta);
    double LdotE = vec3_dot(los, sta);
    double a = 1.0, b = 2 * LdotE,
           c = sn * sn -
               4 * IOD_EARTH_RADIUS *
                   IOD_EARTH_RADIUS;  // 2*RE as in Python (was 2*RE)^2
    double disc = b * b - 4 * a * c;
    if (disc < 0) {
        return -1;
    }
    double s = sqrt(disc);
    double r1 = (-b - s) / (2 * a), r2 = (-b + s) / (2 * a);
    if (r2 < 0) {
        return -1;
    }
    *rho_min = fmax(0, r1);
    *rho_max = r2;
    if (*rho_max - *rho_min < 1.0) {
        return -1;
    }
    return 0;
}

/* Сумма квадратных угловых невязок состояния x=(r,v) по всем наблюдениям. */
static double adm_residual(const double x[6], const azel_t obs[],
                           const vec3_t sta_eci[], int n_obs, double ts_mid,
                           double mu) {
    double res = 0;
    for (int i = 0; i < n_obs; i++) {
        double dt = obs[i].timestamp - ts_mid;
        vec3_t r0 = {x[0], x[1], x[2]}, v0 = {x[3], x[4], x[5]}, rp, vp;
        kepler_propagate_adm(&r0, &v0, dt, mu, &rp, &vp);
        double azc, elc;
        compute_azel_adm(&rp, &sta_eci[i], &azc, &elc);
        double daz = obs[i].azimuth - azc;
        while (daz > IOD_PI) {
            daz -= 2 * IOD_PI;
        }
        while (daz < -IOD_PI) {
            daz += 2 * IOD_PI;
        }
        double del = obs[i].elevation - elc;
        res += daz * daz + del * del;
    }
    return res;
}

/* Демпфированный Гаусс–Ньютон (метод Левенберга–Марквардта): принимается только
 * шаг, уменьшающий невязку. На коротких дугах и при слабой наблюдаемости
 * дальномерной компоненты классический ГН делает первый шаг |dx|~1e4..1e5 км и
 * расходится (прежнее поведение — ERR_ITERATIONS). Демпфирование lambda
 * адаптируется: успех -> lambda/=10 (квадратичная сходимость вблизи решения),
 * неудача -> lambda*=10 (шаг укорачивается). */
static void adm_refine_lm(double x[6], const azel_t obs[],
                          const vec3_t sta_eci[], int n_obs, double mu,
                          double *res_out) {
    double t_mid = obs[n_obs / 2].timestamp;
    double res_cur = adm_residual(x, obs, sta_eci, n_obs, t_mid, mu);
#ifdef XDBG
    printf("[adm] LM start res=%.8f\n", res_cur);
#endif
    double lambda = 1e-3;
    double y[722];
    double H[722][6];
    int rows = 2 * n_obs;
    for (int it = 0; it < 40; it++) {
        for (int i = 0; i < n_obs; i++) {
            double dt = obs[i].timestamp - t_mid;
            vec3_t r0 = {x[0], x[1], x[2]}, v0 = {x[3], x[4], x[5]}, rp, vp;
            kepler_propagate_adm(&r0, &v0, dt, mu, &rp, &vp);
            double azc, elc;
            compute_azel_adm(&rp, &sta_eci[i], &azc, &elc);
            double daz = obs[i].azimuth - azc;
            while (daz > IOD_PI) {
                daz -= 2 * IOD_PI;
            }
            while (daz < -IOD_PI) {
                daz += 2 * IOD_PI;
            }
            y[2 * i] = daz;
            y[2 * i + 1] = obs[i].elevation - elc;
            double Hi[2][6];
            observation_jacobian_c(&r0, &v0, dt, &sta_eci[i], mu, Hi);
            for (int k = 0; k < 6; k++) {
                H[2 * i][k] = Hi[0][k];
                H[2 * i + 1][k] = Hi[1][k];
            }
        }
        double HtH[6][6] = {0}, Hty[6] = {0};
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < 6; j++) {
                for (int k = 0; k < 6; k++) {
                    HtH[j][k] += H[i][j] * H[i][k];
                }
            }
        }
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < 6; j++) {
                Hty[j] += H[i][j] * y[i];
            }
        }
#ifdef XDBG
        {
            printf("[adm] HtH diag:");
            for (int j = 0; j < 6; j++) {
                printf(" %.3e", HtH[j][j]);
            }
            printf("\n");
            printf("[adm] Hty:");
            for (int j = 0; j < 6; j++) {
                printf(" %.3e", Hty[j]);
            }
            printf("\n");
            printf("[adm] H row0:");
            for (int j = 0; j < 6; j++) {
                printf(" %.3e", H[0][j]);
            }
            printf("\n");
        }
#endif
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
#ifdef XDBG
            {
                printf("[adm] A diag:");
                for (int j = 0; j < 6; j++) {
                    printf(" %.3e", A[j][j]);
                }
                printf(" | colmax:");
                for (int j = 0; j < 6; j++) {
                    double mx = 0;
                    for (int r = 0; r < 6; r++) {
                        double v = fabs(A[r][j]);
                        if (v > mx) {
                            mx = v;
                        }
                    }
                    printf(" %.3e", mx);
                }
                printf("\n");
            }
#endif
            double inv[6][6];
            int rc_m = mat6_inv(A, inv);
#ifdef XDBG
            printf("[adm] mat6_inv rc=%d inv00=%.3e\n", rc_m, inv[0][0]);
#endif
            if (rc_m == 0) {
                double dx[6] = {0};
                for (int i = 0; i < 6; i++) {
                    for (int k = 0; k < 6; k++) {
                        dx[i] += inv[i][k] * Hty[k];
                    }
                }
                double xnew[6];
                for (int i = 0; i < 6; i++) {
                    xnew[i] = x[i] + dx[i];
                }
                double res_new =
                    adm_residual(xnew, obs, sta_eci, n_obs, t_mid, mu);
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
#ifdef XDBG
                    printf("[adm] LM it=%d lambda=%.1e res=%.8f |dx|=%.3e\n",
                           it, lambda, res_cur, sqrt(dn));
#endif
                    if (sqrt(dn) < 1e-9 * (1.0 + fabs(res_cur))) {
                        break;  // сошлось
                    }
                } else {
                    lambda *= 10.0;
#ifdef XDBG
                    printf(
                        "[adm] LM it=%d attempt=%d REJECT lambda->%.1e "
                        "res_new=%.8f\n",
                        it, attempt, lambda, res_new);
#endif
                }
            } else {
                lambda *= 100.0;
#ifdef XDBG
                printf("[adm] LM it=%d attempt=%d SINGULAR lambda->%.1e\n", it,
                       attempt, lambda);
#endif
            }
        }
        if (!accepted) {
            break; /* дальше уменьшать нечем */
        }
        if (lambda > 1e12) {
            break; /* застряли */
        }
    }
    *res_out = res_cur;
}

iod_status_t iod_admissible(const azel_t obs[], const vec3_t sta_eci[],
                            int n_obs, double mu, orbit_state_t *result) {
    if (n_obs < 3) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n_obs > 361) {
        n_obs = 361;
    }
    int mid = n_obs / 2;
    vec3_t los;
    azel_to_los_adm(obs[mid].azimuth, obs[mid].elevation, &sta_eci[mid], &los);
    double rho_min, rho_max;
    if (rho_bounds_analytic(&los, &sta_eci[mid], &rho_min, &rho_max) != 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    // sample 1000 in the admissible region, keep the K best distinct samples
    const int N_SAMPLE = 1000, K_STARTS = 5;
    double rhos[1000], rhodots[1000];
    uint64_t seed = 42 + (uint64_t)(fabs(obs[mid].azimuth) * 1e6) +
                    (uint64_t)(fabs(obs[mid].elevation) * 1e6);
    if (seed == 0) {
        seed = 12345;
    }
    for (int i = 0; i < N_SAMPLE; i++) {
        double rho = rand_uni(&seed, rho_min, rho_max);
        double r = sqrt(rho * rho + 2 * rho * vec3_dot(&los, &sta_eci[mid]) +
                        vec3_dot(&sta_eci[mid], &sta_eci[mid]));
        double v_esc = sqrt(2 * mu / fmax(r, IOD_EARTH_RADIUS));
        double rhodot = rand_uni(&seed, -v_esc, v_esc);
        rhos[i] = rho;
        rhodots[i] = rhodot;
    }
    double ts_mid = obs[mid].timestamp;
    double cand_res[K_STARTS], cand_rho[K_STARTS], cand_rhodot[K_STARTS];
    int n_cand = 0;
    double best_res_all = 1e99;
    for (int i = 0; i < N_SAMPLE; i++) {
        double rho = rhos[i], rhodot = rhodots[i];
        vec3_t r = {sta_eci[mid].x + rho * los.x, sta_eci[mid].y + rho * los.y,
                    sta_eci[mid].z + rho * los.z};
        vec3_t v = {rhodot * los.x, rhodot * los.y, rhodot * los.z};
        double res = 0;
        int complete = 1;
        for (int k = 0; k < n_obs; k++) {
            double dt = obs[k].timestamp - ts_mid;
            vec3_t rp, vp;
            kepler_propagate_adm(&r, &v, dt, mu, &rp, &vp);
            double azc, elc;
            compute_azel_adm(&rp, &sta_eci[k], &azc, &elc);
            double daz = obs[k].azimuth - azc;
            while (daz > IOD_PI) {
                daz -= 2 * IOD_PI;
            }
            while (daz < -IOD_PI) {
                daz += 2 * IOD_PI;
            }
            double del = obs[k].elevation - elc;
            res += daz * daz + del * del;
            if (res > best_res_all) {
                complete = 0;
                break;
            }  // early exit
        }
        if (!complete) {
            continue;  // обрезанный sample: его res неполон, в топ-K не годится
        }
        if (res < best_res_all) {
            best_res_all = res;
        }
        /* дедупликация: близкие (rho, rhodot) ведут в один и тот же базис
         * attraction */
        int dup = 0;
        for (int c = 0; c < n_cand; c++) {
            if (fabs(cand_rho[c] - rho) < 150.0 &&
                fabs(cand_rhodot[c] - rhodot) < 0.5) {
                dup = 1;
                break;
            }
        }
        if (dup) {
            continue;
        }
        if (n_cand < K_STARTS) {
            cand_res[n_cand] = res;
            cand_rho[n_cand] = rho;
            cand_rhodot[n_cand] = rhodot;
            n_cand++;
        } else {
            int w = 0;
            for (int c = 1; c < K_STARTS; c++) {
                if (cand_res[c] > cand_res[w]) {
                    w = c;
                }
            }
            if (res < cand_res[w]) {
                cand_res[w] = res;
                cand_rho[w] = rho;
                cand_rhodot[w] = rhodot;
            }
        }
    }
#ifdef XDBG
    printf("[adm] best_res_all=%.6f rho_bounds=[%.1f, %.1f] n_cand=%d\n",
           best_res_all, rho_min, rho_max, n_cand);
    for (int c = 0; c < n_cand; c++) {
        printf("[adm] cand %d rho=%.1f rhodot=%.3f res=%.4f\n", c, cand_rho[c],
               cand_rhodot[c], cand_res[c]);
    }
#endif
    if (n_cand == 0) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    /* multi-start: уточняем каждого кандидата демпфированным ГН, берём лучший
     * финал */
    double best_x[6] = {0, 0, 0, 0, 0, 0};
    double best_final = 1e99;
    for (int c = 0; c < n_cand; c++) {
        double x[6] = {sta_eci[mid].x + cand_rho[c] * los.x,
                       sta_eci[mid].y + cand_rho[c] * los.y,
                       sta_eci[mid].z + cand_rho[c] * los.z,
                       cand_rhodot[c] * los.x,
                       cand_rhodot[c] * los.y,
                       cand_rhodot[c] * los.z};
        double res_final;
        adm_refine_lm(x, obs, sta_eci, n_obs, mu, &res_final);
        if (res_final < best_final) {
            best_final = res_final;
            for (int i = 0; i < 6; i++) {
                best_x[i] = x[i];
            }
        }
    }
#ifdef XDBG
    printf("[adm] best_final=%.8f\n", best_final);
#endif
    vec3_t r_ref = {best_x[0], best_x[1], best_x[2]},
           v_ref = {best_x[3], best_x[4], best_x[5]};
    double rn = vec3_norm(&r_ref);
    if (rn < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    vec3_t h;
    vec3_cross(&r_ref, &v_ref, &h);
    double h2 = vec3_dot(&h, &h);
    double v2 = vec3_dot(&v_ref, &v_ref);
    double eps = v2 / 2 - mu / rn;
    double a = fabs(eps) > 1e-12 ? -mu / (2 * eps) : 1e10;
    if (a <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    double e = sqrt(fmax(0, 1 - h2 / (mu * a)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    if (!isfinite(r_ref.x)) {
        return IOD_ERR_NO_REAL_SOLUTION;
    }
    result->position = r_ref;
    result->velocity = v_ref;
    result->epoch = ts_mid;
    return IOD_SUCCESS;
}
