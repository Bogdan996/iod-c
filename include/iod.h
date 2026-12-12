#ifndef IOD_H
#define IOD_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ======================================================================
 * iod-c — angles-only Initial Orbit Determination (IOD) methods in C.
 *
 * This header declares ONLY angles-only IOD methods and the small support
 * layer they depend on (linear algebra, Keplerian propagation, topocentric
 * geometry).  Refinement / orbit-determination methods that are NOT IOD
 * (Batch Least Squares, EKF, UKF, Kalman filter, finite-difference correction
 * and the phased-array noise model) are intentionally NOT part of this
 * library.
 *
 * See README.md / README.ru.md for build, usage and API documentation.
 * ====================================================================== */

/* === Константы === */
#define IOD_EARTH_RADIUS 6378.137 /* км */
#define IOD_MU_EARTH 398600.4418  /* км^3/с^2 */
#define IOD_PI 3.14159265358979323846
#define IOD_DEG2RAD (IOD_PI / 180.0)
#define IOD_RAD2DEG (180.0 / IOD_PI)

/* === Типы данных === */

typedef struct {
    double x, y, z;
} vec3_t;

static inline vec3_t vec3(double x, double y, double z) {
    vec3_t v = {x, y, z};
    return v;
}

typedef struct {
    double timestamp;
    double azimuth;
    double elevation;
} azel_t;

typedef struct {
    vec3_t position;
    vec3_t velocity;
    double epoch;
} orbit_state_t;

typedef struct {
    double a;    /* semi-major axis (km) */
    double e;    /* eccentricity */
    double i;    /* inclination (rad) */
    double raan; /* right ascension of ascending node (rad) */
    double argp; /* argument of perigee (rad) */
    double nu;   /* true anomaly (rad) */
    double epoch;
} keplerian_t;

/* Коды возврата */
typedef enum {
    IOD_SUCCESS = 0,
    IOD_ERR_COMPLEX_ROOTS = -1,
    IOD_ERR_NO_REAL_SOLUTION = -2,
    IOD_ERR_SINGULAR_MATRIX = -3,
    IOD_ERR_NEGATIVE_RANGE = -4,
    IOD_ERR_NEGATIVE_SMA = -5,
    IOD_ERR_ECCENTRICITY = -6,
    IOD_ERR_TOO_FEW_OBS = -7,
    IOD_ERR_SMALL_ARC = -8,
    IOD_ERR_ITERATIONS = -9,
    IOD_ERR_TIMEOUT = -10,
    IOD_ERR_UNKNOWN = -99
} iod_status_t;

/* === linalg.c (векторная и матричная алгебра) === */
void mat3_identity(double m[3][3]);
void mat3_mul(const double a[3][3], const double b[3][3], double out[3][3]);
void mat3_vec3_mul(const double m[3][3], const vec3_t *v, vec3_t *out);
double mat3_det(const double m[3][3]);
int mat3_inv(const double m[3][3], double out[3][3]);
void mat3_transpose(const double m[3][3], double out[3][3]);
double vec3_dot(const vec3_t *a, const vec3_t *b);
void vec3_cross(const vec3_t *a, const vec3_t *b, vec3_t *out);
double vec3_norm(const vec3_t *v);
void vec3_sub(const vec3_t *a, const vec3_t *b, vec3_t *out);
void vec3_add(const vec3_t *a, const vec3_t *b, vec3_t *out);
void vec3_scale(const vec3_t *v, double s, vec3_t *out);
void vec3_normalize(vec3_t *v);

/* 6x6 операции, используются fg_series / admissible */
void mat6_identity(double m[6][6]);
void mat6_copy(const double src[6][6], double dst[6][6]);
void mat6_add(const double a[6][6], const double b[6][6], double out[6][6]);
void mat6_mul(const double a[6][6], const double b[6][6], double out[6][6]);
void mat6_transpose(const double m[6][6], double out[6][6]);
void mat6_vec6_mul(const double m[6][6], const double v[6], double out[6]);
int mat6_inv(const double m[6][6], double out[6][6]);
int mat6_cholesky(const double A[6][6], double L[6][6]);
void mat6_outer_add(double A[6][6], const double u[6], const double v[6],
                    double scale);

/* === kepler.c (универсальная переменная Кеплера) === */
double stumpff_c(double z);
double stumpff_s(double z);
void fg_series(double dt, double r0, double mu, double alpha, double *f,
               double *g, double *f_dot, double *g_dot);
int kepler_universal(double dt, double r0, double vr0, double alpha, double mu,
                     double *f, double *g, double *f_dot, double *g_dot);
void rv_to_keplerian(const vec3_t *r, const vec3_t *v, double mu,
                     keplerian_t *kep);
int validate_keplerian(const keplerian_t *kep);

/* === coords.c (топоцентрическая геометрия) === */
void azel_to_unit_vector(double az, double el, vec3_t *los);
void topo_to_eci(const vec3_t *station_eci, const vec3_t *los, double range,
                 vec3_t *result);
double angular_separation(const vec3_t *a, const vec3_t *b);
const char *iod_status_string(iod_status_t status);

/* === iodx.c (общие хелперы расширенных IOD) === */
void iodx_los(double az, double el, const vec3_t *station_eci, vec3_t *los_eci);
void iodx_propagate(const vec3_t *r0, const vec3_t *v0, double dt, double mu,
                    vec3_t *r_out, vec3_t *v_out);
void iodx_azel(const vec3_t *r_sat, const vec3_t *sta_eci, double *az,
               double *el);
double iodx_daz(double az_obs, double az_calc);
void iodx_vel_fg(const vec3_t *r1, const vec3_t *r2, const vec3_t *r3,
                 double tau1, double tau3, double mu, vec3_t *v2);
double iodx_total_res2(const vec3_t *r, const vec3_t *v, double t_ref,
                       const azel_t obs[], const vec3_t sta[], int n,
                       double mu);

/* Центральный разностный якобиан наблюдения (2x6): d(az,el)/d(state).
 * Используется admissible.c — относится к поддерживающему слою, а не к
 * самому по себе IOD-методу. */
void observation_jacobian_c(const vec3_t *r, const vec3_t *v, double dt,
                            const vec3_t *sta_eci, double mu, double H[2][6]);

/* Финальная доводка предварительной орбиты демпфированным Гауссом–Ньютоном
 * (Левенберг–Марквардт) по всем наблюдениям. Обновляет *r,*v на месте.
 * Возвращает финальную сумму квадратных невязок az/el. */
double iodx_refine_ls(vec3_t *r, vec3_t *v, double t_ref, const azel_t obs[],
                      const vec3_t sta[], int n, double mu, int max_iter);

/* === Устойчивое ядро семейства Гаусса (используется gauss/gooding/escobal).
 *
 * Классическая итерация с фиксированной точкой по r2 расходится. Здесь r2
 * ищется как корень скалярной функции несогласованности
 *     F(r2) = |R2 + rho2(r2)*L2| - r2 = 0
 * методом «скан за знаком + бисекция», что гарантированно сходится на
 * физически корректных дугах. */
typedef struct {
    double D0, D11, D12, D13;
    double D21, D22, D23;
    double D31, D32, D33;
    double tau1, tau3, mu;
} iodx_gauss_ctx_t;

/* Возвращает r2 > 0 при успехе, иначе <= 0.
 * order4: 1 — f/g 4-го порядка (точное согласование; используется всеми
 * методами семейства Гаусса при поиске корня), 0 — f/g 2-го порядка. */
double iodx_gauss_solve_r2(const iodx_gauss_ctx_t *ctx, const vec3_t *R2,
                           const vec3_t *L2, int order4);

/* ======================================================================
 * Angles-only IOD методы.
 *
 * Группа A (классические, 3 наблюдения):
 *   Gauss, Gooding, Laplace, Escobal / Double-R, Circular (e~0).
 * Группа N (N наблюдений):
 *   FG-Series, MultiLaplace, Admissible Regions, Systematic Range, KI-Link-2.
 * Расширенные (4 наблюдения или N):
 *   Baker-Jacoby, Der-Gauss (+Der-Gauss_4), Gooding-N, Mossotti.
 * ====================================================================== */

/* === gauss.c === */
iod_status_t iod_gauss(const azel_t obs[3], const vec3_t station_eci[3],
                       double mu, orbit_state_t *result);

/* === gooding.c === */
iod_status_t iod_gooding(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t *result);

/* === laplace.c === */
iod_status_t iod_laplace(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t *result);

/* === escobal.c — Escobal / Double-R === */
iod_status_t iod_escobal(const azel_t obs[3], const vec3_t station_eci[3],
                         double mu, orbit_state_t *result);
iod_status_t iod_escobal_true(const azel_t obs[3], const vec3_t station_eci[3],
                              double mu, orbit_state_t *result);

/* === circular.c — гипотеза круговой орбиты (e≈0) === */
iod_status_t iod_circular(const azel_t obs[3], const vec3_t site[3], double mu,
                          orbit_state_t *result);

/* === doubleR.c — Vallado Double-R === */
iod_status_t iod_doubleR(const azel_t obs[3], const vec3_t site[3], double mu,
                         orbit_state_t *result);

/* === fg_series.c — 5th-order f/g (N наблюдений) === */
iod_status_t iod_fg_series(const azel_t obs[], const vec3_t site[], int n,
                           double mu, orbit_state_t *result);

/* === multilaplace.c — Лаплас, 8-я степень (N наблюдений) === */
iod_status_t iod_multilaplace(const azel_t obs[], const vec3_t site[], int n,
                              double mu, orbit_state_t *result);

/* === admissible.c — допустимые области (N наблюдений) === */
iod_status_t iod_admissible(const azel_t obs[], const vec3_t sta_eci[],
                            int n_obs, double mu, orbit_state_t *result);

/* === sysrange.c — систематический диапазон (rho, rhodot) === */
iod_status_t iod_sysrange(const azel_t obs[], const vec3_t site[], int n,
                          double mu, orbit_state_t *result);

/* === ki_link2.c === */
iod_status_t iod_ki_link2(const azel_t obs[], const vec3_t site[], int n,
                          double mu, orbit_state_t *result);

/* === baker_jacoby.c === */
iod_status_t iod_baker_jacoby(const azel_t obs[4], const vec3_t site[4],
                              double mu, orbit_state_t *result);

/* === der_gauss.c === */
iod_status_t iod_der_gauss(const azel_t obs[3], const vec3_t site[3], double mu,
                           orbit_state_t *result);
iod_status_t iod_der_gauss_4(const azel_t obs[4], const vec3_t site[4],
                             double mu, orbit_state_t *result);

/* === gooding_n.c === */
iod_status_t iod_gooding_n(const azel_t obs[], const vec3_t site[], int n,
                           double mu, orbit_state_t *result);

/* === mossotti.c === */
iod_status_t iod_mossotti(const azel_t obs[4], const vec3_t site[4], double mu,
                          orbit_state_t *result);

#ifdef __cplusplus
}
#endif

#endif /* IOD_H */
