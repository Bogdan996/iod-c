/* gooding_n.c — N-наблюдательная коррекция в духе Gooding (N>=3).
 *
 * ПРОВЕНАНС:
 * Gooding R.H., "A new procedure for the solution of the classical problem of
 * minimal orbit determination from three lines of sight", Celest. Mech. Dyn.
 * Astron. 66:387-423, 1996 (DOI 10.1007/BF00049379). Метод Гудинга итерирует
 * ДВА скаляра — дальности на концах (rho1, rhoN), динамика между ними —
 * точная задача Ламберта; при N>3 невязки по всем промежуточным LOS идут в
 * МНК (так умеет оригинальный код Гудинга). Воспроизведено точно это:
 * итерация (rho1, rhoN) 2x2 Ньютоном по угловым невязкам промежуточных точек,
 * солвер Ламберта — универсальные переменные (Bate/Mueller/White, Alg. 5.2).
 * Якобиан — конечными разностями (в оригинале аналитический; FD — стандартная
 * практика, на результат не влияет, только на скорость сходимости).
 * Стартер: Escobal на триаде (first,mid,last) -> rho на концах.
 */
#include "iod.h"
#include <math.h>
#include <stdio.h>

/* --- Солвер Ламберта, универсальные переменные (BMW Alg. 5.2) --- */
static double lam_C(double z) {
    if (z > 1e-6) {
        double s = sqrt(z);
        return (1.0 - cos(s)) / z;
    }
    if (z < -1e-6) {
        double s = sqrt(-z);
        return (cosh(s) - 1.0) / (-z);
    }
    return 0.5 - z / 24.0 + z * z / 720.0;
}

static double lam_S(double z) {
    if (z > 1e-6) {
        double s = sqrt(z);
        return (s - sin(s)) / (s * z);
    }
    if (z < -1e-6) {
        double s = sqrt(-z);
        return (sinh(s) - s) / (s * (-z));
    }
    return 1.0 / 6.0 - z / 120.0 + z * z / 5040.0;
}

/* r1 -> rN за dt (короткий путь). Возвращает 0, v1 — нач. скорость. */
static int lambert_uv(const vec3_t *r1, const vec3_t *rN, double dt, double mu,
                      vec3_t *v1) {
    double r1n = vec3_norm(r1), rNn = vec3_norm(rN);
    vec3_t cr;
    vec3_cross(r1, rN, &cr);
    double crn = vec3_norm(&cr);
    double dcos = vec3_dot(r1, rN) / (r1n * rNn);
    if (dcos > 1.0) {
        dcos = 1.0;
    }
    if (dcos < -1.0) {
        dcos = -1.0;
    }
    if (crn < 1e-12 * r1n * rNn) {
        return -1; /* вырождение: коллинеарны */
    }
    double A = sqrt(r1n * rNn * (1.0 + dcos));
    if (A < 1e-12) {
        return -1;
    }
    /* A со знаком короткого пути: A>0 если sin(dnu)>0; cr.z знак ненадёжен в
     * общем случае — используем знак через направление: короткий путь всегда,
     * A>0 */
    double z = 0.0;
    double F = 1e300;
    int it;
    for (it = 0; it < 50; it++) {
        double C = lam_C(z), S = lam_S(z);
        double y = r1n + rNn + A * (z * S - 1.0) / sqrt(C > 1e-12 ? C : 1e-12);
        if (y < 0) {
            z += 0.5;
            continue;
        }
        double x = sqrt(y / (C > 1e-12 ? C : 1e-12));
        double dt_new = (x * x * x * S + A * sqrt(y)) / sqrt(mu);
        F = dt_new - dt;
        if (fabs(F) < 1e-7) {
            break;
        }
        /* Численная производная */
        double dz = 1e-4 * (1.0 + fabs(z));
        double Cp = lam_C(z + dz), Sp = lam_S(z + dz);
        double yp = r1n + rNn +
                    A * ((z + dz) * Sp - 1.0) / sqrt(Cp > 1e-12 ? Cp : 1e-12);
        double Fp;
        if (yp < 0) {
            Fp = F + 1.0;
        } else {
            double xp = sqrt(yp / (Cp > 1e-12 ? Cp : 1e-12));
            Fp = (xp * xp * xp * Sp + A * sqrt(yp)) / sqrt(mu) - dt;
        }
        double dF = (Fp - F) / dz;
        if (fabs(dF) < 1e-14) {
            return -1;
        }
        double zn = z - F / dF;
        if (fabs(zn - z) < 1e-10) {
            z = zn;
            break;
        }
        z = zn;
    }
    if (fabs(F) > 1e-5) {
        return -1;
    }
    {
        double C = lam_C(z);
        double y = r1n + rNn + A * (z * lam_S(z) - 1.0) / sqrt(C);
        double f = 1.0 - y / r1n;
        double g = A * sqrt(y / mu);
        if (fabs(g) < 1e-14) {
            return -1;
        }
        v1->x = (rN->x - f * r1->x) / g;
        v1->y = (rN->y - f * r1->y) / g;
        v1->z = (rN->z - f * r1->z) / g;
    }
    return 0;
}

/* Невязки промежуточных точек при (rho1, rhoN). y[2*m]. */
static void gn_resid(double rho1, double rhoN, const azel_t obs[],
                     const vec3_t site[], int n, double mu, double *y) {
    vec3_t L1, LN, r1, rN, v1;
    iodx_los(obs[0].azimuth, obs[0].elevation, &site[0], &L1);
    iodx_los(obs[n - 1].azimuth, obs[n - 1].elevation, &site[n - 1], &LN);
    r1.x = site[0].x + rho1 * L1.x;
    r1.y = site[0].y + rho1 * L1.y;
    r1.z = site[0].z + rho1 * L1.z;
    rN.x = site[n - 1].x + rhoN * LN.x;
    rN.y = site[n - 1].y + rhoN * LN.y;
    rN.z = site[n - 1].z + rhoN * LN.z;
    if (lambert_uv(&r1, &rN, obs[n - 1].timestamp - obs[0].timestamp, mu,
                   &v1) != 0) {
        for (int i = 1; i < n - 1; i++) {
            y[2 * (i - 1)] = 1e3;
            y[2 * (i - 1) + 1] = 1e3;
        }
        return;
    }
    for (int i = 1; i < n - 1; i++) {
        vec3_t rp, vp;
        iodx_propagate(&r1, &v1, obs[i].timestamp - obs[0].timestamp, mu, &rp,
                       &vp);
        double azc, elc;
        iodx_azel(&rp, &site[i], &azc, &elc);
        y[2 * (i - 1)] = iodx_daz(obs[i].azimuth, azc);
        y[2 * (i - 1) + 1] = obs[i].elevation - elc;
    }
}

iod_status_t iod_gooding_n(const azel_t obs[], const vec3_t site[], int n,
                           double mu, orbit_state_t *result) {
    if (n < 3) {
        return IOD_ERR_TOO_FEW_OBS;
    }
    if (n > 361) {
        n = 361;
    }
    int m = n - 2; /* число промежуточных */
    /* Стартер: Escobal на триаде -> rho концов через распространение;
     * запасной — DerGauss (безстартовый, силён там где Escobal падает). */
    double rho1 = 800.0, rhoN = 800.0;
    {
        azel_t o3[3] = {obs[0], obs[n / 2], obs[n - 1]};
        vec3_t q3[3] = {site[0], site[n / 2], site[n - 1]};
        orbit_state_t st;
        int esc = iod_escobal(o3, q3, mu, &st);
        if (esc != 0 && n >= 4) {
            /* Запасной — DerGauss_4 (разрешает неоднозначность; силён на HEO)
             */
            azel_t o4[4] = {obs[0], obs[n / 3], obs[2 * n / 3], obs[n - 1]};
            vec3_t q4[4] = {site[0], site[n / 3], site[2 * n / 3], site[n - 1]};
            esc = iod_der_gauss_4(o4, q4, mu, &st);
        }
        if (esc != 0) {
            esc = iod_der_gauss(o3, q3, mu, &st);
        }
#ifdef XDBG
        fprintf(stderr, "[gn] escobal st=%d r=(%.1f,%.1f,%.1f)\n", esc,
                st.position.x, st.position.y, st.position.z);
#endif
        if (esc == 0) {
            vec3_t rp, vp;
            iodx_propagate(&st.position, &st.velocity,
                           obs[0].timestamp - o3[1].timestamp, mu, &rp, &vp);
            vec3_t d1 = {rp.x - site[0].x, rp.y - site[0].y, rp.z - site[0].z};
            iodx_propagate(&st.position, &st.velocity,
                           obs[n - 1].timestamp - o3[1].timestamp, mu, &rp,
                           &vp);
            vec3_t dN = {rp.x - site[n - 1].x, rp.y - site[n - 1].y,
                         rp.z - site[n - 1].z};
            double n1 = vec3_norm(&d1), nN = vec3_norm(&dN);
            if (n1 > 50.0) {
                rho1 = n1;
            }
            if (nN > 50.0) {
                rhoN = nN;
            }
        }
    }
    double y[722], J[722][2];
#ifdef XDBG
    fprintf(stderr, "[gn] starter rho1=%.1f rhoN=%.1f\n", rho1, rhoN);
#endif
    for (int it = 0; it < 20; it++) {
        gn_resid(rho1, rhoN, obs, site, n, mu, y);
#ifdef XDBG
        {
            double yn = 0;
            for (int i = 0; i < 2 * m; i++) {
                yn += y[i] * y[i];
            }
            fprintf(stderr, "[gn] it=%d rho1=%.1f rhoN=%.1f |y|=%.3e\n", it,
                    rho1, rhoN, sqrt(yn));
        }
#endif
        double h1 = 1e-3 * (1.0 + fabs(rho1)), hN = 1e-3 * (1.0 + fabs(rhoN));
        double yp[722];
        gn_resid(rho1 + h1, rhoN, obs, site, n, mu, yp);
        for (int i = 0; i < 2 * m; i++) {
            J[i][0] = (yp[i] - y[i]) / h1;
        }
        gn_resid(rho1, rhoN + hN, obs, site, n, mu, yp);
        for (int i = 0; i < 2 * m; i++) {
            J[i][1] = (yp[i] - y[i]) / hN;
        }
        double JtJ[2][2] = {{0, 0}, {0, 0}}, Jty[2] = {0, 0};
        for (int i = 0; i < 2 * m; i++) {
            JtJ[0][0] += J[i][0] * J[i][0];
            JtJ[0][1] += J[i][0] * J[i][1];
            JtJ[1][1] += J[i][1] * J[i][1];
            Jty[0] += J[i][0] * y[i];
            Jty[1] += J[i][1] * y[i];
        }
        JtJ[1][0] = JtJ[0][1];
        JtJ[0][0] += 1e-12;
        JtJ[1][1] += 1e-12;
        double det = JtJ[0][0] * JtJ[1][1] - JtJ[0][1] * JtJ[1][0];
        if (fabs(det) < 1e-30) {
            return IOD_ERR_SINGULAR_MATRIX;
        }
        double d1 = -(JtJ[1][1] * Jty[0] - JtJ[0][1] * Jty[1]) / det;
        double dN = -(-JtJ[1][0] * Jty[0] + JtJ[0][0] * Jty[1]) / det;
        /* Линейный поиск назад */
        double step = 1.0, best = 1e300, bs = 1.0;
        double cur = 0.0;
        for (int i = 0; i < 2 * m; i++) {
            cur += y[i] * y[i];
        }
        for (int ls = 0; ls < 8; ls++) {
            double r1t = rho1 + step * d1, rNt = rhoN + step * dN;
            if (r1t < 50.0 || rNt < 50.0) {
                step *= 0.5;
                continue;
            }
            gn_resid(r1t, rNt, obs, site, n, mu, yp);
            double s = 0.0;
            for (int i = 0; i < 2 * m; i++) {
                s += yp[i] * yp[i];
            }
            if (s < best) {
                best = s;
                bs = step;
            }
            if (s < cur) {
                break;
            }
            step *= 0.5;
        }
        rho1 += bs * d1;
        rhoN += bs * dN;
        if (rho1 < 50.0 || rhoN < 50.0) {
            return IOD_ERR_NEGATIVE_RANGE;
        }
        if (sqrt(d1 * d1 + dN * dN) * bs < 1e-7 * (fabs(rho1) + fabs(rhoN))) {
            break;
        }
    }
    /* Финальное состояние в середине дуги */
    vec3_t L1, LN, r1, rN, v1;
    iodx_los(obs[0].azimuth, obs[0].elevation, &site[0], &L1);
    iodx_los(obs[n - 1].azimuth, obs[n - 1].elevation, &site[n - 1], &LN);
    r1.x = site[0].x + rho1 * L1.x;
    r1.y = site[0].y + rho1 * L1.y;
    r1.z = site[0].z + rho1 * L1.z;
    rN.x = site[n - 1].x + rhoN * LN.x;
    rN.y = site[n - 1].y + rhoN * LN.y;
    rN.z = site[n - 1].z + rhoN * LN.z;
    if (lambert_uv(&r1, &rN, obs[n - 1].timestamp - obs[0].timestamp, mu,
                   &v1) != 0) {
        return IOD_ERR_ITERATIONS;
    }
    int mid = n / 2;
    vec3_t rm, vm;
    iodx_propagate(&r1, &v1, obs[mid].timestamp - obs[0].timestamp, mu, &rm,
                   &vm);
    if (vec3_norm(&rm) < IOD_EARTH_RADIUS) {
        return IOD_ERR_NEGATIVE_RANGE;
    }
    double rn = vec3_norm(&rm), vn2 = vec3_dot(&vm, &vm);
    double eps = vn2 / 2 - mu / rn;
    double a_sma = (fabs(eps) > 1e-12) ? -mu / (2 * eps) : -1.0;
    if (a_sma <= 0) {
        return IOD_ERR_NEGATIVE_SMA;
    }
    vec3_t h;
    vec3_cross(&rm, &vm, &h);
    double e = sqrt(fmax(0.0, 1.0 - vec3_dot(&h, &h) / (mu * a_sma)));
    if (e < 0 || e >= 1) {
        return IOD_ERR_ECCENTRICITY;
    }
    result->position = rm;
    result->velocity = vm;
    result->epoch = obs[mid].timestamp;
    return IOD_SUCCESS;
}
