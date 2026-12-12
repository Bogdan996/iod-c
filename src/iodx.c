/* iodx.c — общие хелперы для расширенных angles-only IOD методов.
 * Используются: baker_jacoby.c, gooding_n.c, der_gauss.c, sysrange.c,
 * mossotti.c, ki_link2.c. Существующие файлы не трогает. */
#include "iod.h"
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Топoцентрический Az/El -> ECI единичный LOS (та же конвенция, что в gauss.c). */
void iodx_los(double az, double el, const vec3_t* station_eci, vec3_t* los_eci) {
    vec3_t sez;
    sez.x = -cos(el) * cos(az);
    sez.y = cos(el) * sin(az);
    sez.z = sin(el);
    double r_norm = vec3_norm(station_eci);
    vec3_t z = {station_eci->x / r_norm, station_eci->y / r_norm, station_eci->z / r_norm};
    vec3_t k = {0.0, 0.0, 1.0};
    vec3_t east, south;
    vec3_cross(&k, &z, &east);
    double en = vec3_norm(&east);
    if (en > 1e-15) { east.x /= en; east.y /= en; east.z /= en; }
    else { east.x = 0.0; east.y = 1.0; east.z = 0.0; }
    vec3_cross(&east, &z, &south);
    los_eci->x = sez.x * south.x + sez.y * east.x + sez.z * z.x;
    los_eci->y = sez.x * south.y + sez.y * east.y + sez.z * z.y;
    los_eci->z = sez.x * south.z + sez.y * east.z + sez.z * z.z;
    vec3_normalize(los_eci);
}

/* Кеплеровское распространение состояния (универсальные переменные). */
void iodx_propagate(const vec3_t* r0, const vec3_t* v0, double dt, double mu,
                    vec3_t* r_out, vec3_t* v_out) {
    double r0_norm = vec3_norm(r0);
    double v0_sq = vec3_dot(v0, v0);
    double vr0 = vec3_dot(r0, v0) / r0_norm;
    double alpha = 2.0 / r0_norm - v0_sq / mu;
    double f, g, f_dot, g_dot;
    if (kepler_universal(dt, r0_norm, vr0, alpha, mu, &f, &g, &f_dot, &g_dot) != 0) {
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
void iodx_azel(const vec3_t* r_sat, const vec3_t* sta_eci, double* az, double* el) {
    vec3_t dr = {r_sat->x - sta_eci->x, r_sat->y - sta_eci->y, r_sat->z - sta_eci->z};
    double n = vec3_norm(&dr);
    vec3_t los = {dr.x / n, dr.y / n, dr.z / n};
    double sn = vec3_norm(sta_eci);
    vec3_t z = {sta_eci->x / sn, sta_eci->y / sn, sta_eci->z / sn};
    vec3_t k = {0, 0, 1}, east, south;
    vec3_cross(&k, &z, &east);
    double en = vec3_norm(&east);
    if (en > 1e-15) { east.x /= en; east.y /= en; east.z /= en; }
    else { east.x = 0; east.y = 1; east.z = 0; }
    vec3_cross(&east, &z, &south);
    *az = atan2(vec3_dot(&los, &east), -vec3_dot(&los, &south));
    *el = asin(vec3_dot(&los, &z));
}

/* Завёрнутая угловая невязка Az. */
double iodx_daz(double az_obs, double az_calc) {
    double d = az_obs - az_calc;
    while (d > M_PI) d -= 2 * M_PI;
    while (d < -M_PI) d += 2 * M_PI;
    return d;
}

/* Скорость в средней точке по трём положениям через f/g 4-го порядка
 * (эквивалент Гиббса для коротких дуг; не требует компланарности;
 * 4-й порядок важен для вытянутых орбит). */
void iodx_vel_fg(const vec3_t* r1, const vec3_t* r2, const vec3_t* r3,
                 double tau1, double tau3, double mu, vec3_t* v2) {
    double r2n = vec3_norm(r2);
    double r23 = r2n * r2n * r2n, r26 = r23 * r23;
    double t1s = tau1 * tau1, t3s = tau3 * tau3;
    double f1 = 1.0 - 0.5 * mu * t1s / r23 + mu * mu * t1s * t1s / (24.0 * r26);
    double f3 = 1.0 - 0.5 * mu * t3s / r23 + mu * mu * t3s * t3s / (24.0 * r26);
    double g1 = tau1 - mu * tau1 * t1s / (6.0 * r23) + mu * mu * tau1 * t1s * t1s / (120.0 * r26);
    double g3 = tau3 - mu * tau3 * t3s / (6.0 * r23) + mu * mu * tau3 * t3s * t3s / (120.0 * r26);
    double den = f1 * g3 - f3 * g1;
    if (fabs(den) < 1e-20) { v2->x = v2->y = v2->z = 0.0; return; }
    v2->x = (-f3 * r1->x + f1 * r3->x) / den;
    v2->y = (-f3 * r1->y + f1 * r3->y) / den;
    v2->z = (-f3 * r1->z + f1 * r3->z) / den;
}

/* Суммарная угловая невязка состояния (r,v @ t_ref) по дуге. */
double iodx_total_res2(const vec3_t* r, const vec3_t* v, double t_ref,
                       const azel_t obs[], const vec3_t sta[], int n, double mu) {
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
void observation_jacobian_c(const vec3_t* r, const vec3_t* v, double dt,
                            const vec3_t* sta_eci, double mu, double H[2][6]) {
    double eps_base = sqrt(2.220446049250313e-16);
    double x0[6] = {r->x, r->y, r->z, v->x, v->y, v->z};
    vec3_t r_prop0, v_prop0;
    iodx_propagate(r, v, dt, mu, &r_prop0, &v_prop0);
    (void)r_prop0; (void)v_prop0;
    for (int i = 0; i < 6; i++) {
        double dx = eps_base * fmax(1.0, fabs(x0[i]));
        double x_plus[6], x_minus[6];
        for (int k = 0; k < 6; k++) { x_plus[k] = x0[k]; x_minus[k] = x0[k]; }
        x_plus[i] += dx; x_minus[i] -= dx;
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
        while (daz > M_PI) daz -= 2 * M_PI;
        while (daz < -M_PI) daz += 2 * M_PI;
        H[0][i] = daz / (2 * dx);
        H[1][i] = (el_p - el_m) / (2 * dx);
    }
}
