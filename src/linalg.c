#include "iod.h"
#include <math.h>

void mat3_identity(double m[3][3]) {
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            m[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
}

void mat3_mul(const double a[3][3], const double b[3][3], double out[3][3]) {
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            out[i][j] = 0.0;
            for (int k = 0; k < 3; k++) {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
}

void mat3_vec3_mul(const double m[3][3], const vec3_t *v, vec3_t *out) {
    double vd[3] = {v->x, v->y, v->z};
    out->x = m[0][0] * vd[0] + m[0][1] * vd[1] + m[0][2] * vd[2];
    out->y = m[1][0] * vd[0] + m[1][1] * vd[1] + m[1][2] * vd[2];
    out->z = m[2][0] * vd[0] + m[2][1] * vd[1] + m[2][2] * vd[2];
}

double mat3_det(const double m[3][3]) {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
           m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
           m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

int mat3_inv(const double m[3][3], double out[3][3]) {
    double det = mat3_det(m);
    if (fabs(det) < 1e-30) {
        return -1;
    }

    double invdet = 1.0 / det;
    out[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * invdet;
    out[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * invdet;
    out[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * invdet;
    out[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * invdet;
    out[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * invdet;
    out[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * invdet;
    out[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * invdet;
    out[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * invdet;
    out[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * invdet;
    return 0;
}

void mat3_transpose(const double m[3][3], double out[3][3]) {
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            out[i][j] = m[j][i];
        }
    }
}

double vec3_dot(const vec3_t *a, const vec3_t *b) {
    return a->x * b->x + a->y * b->y + a->z * b->z;
}

void vec3_cross(const vec3_t *a, const vec3_t *b, vec3_t *out) {
    out->x = a->y * b->z - a->z * b->y;
    out->y = a->z * b->x - a->x * b->z;
    out->z = a->x * b->y - a->y * b->x;
}

double vec3_norm(const vec3_t *v) {
    return sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
}

void vec3_sub(const vec3_t *a, const vec3_t *b, vec3_t *out) {
    out->x = a->x - b->x;
    out->y = a->y - b->y;
    out->z = a->z - b->z;
}

void vec3_add(const vec3_t *a, const vec3_t *b, vec3_t *out) {
    out->x = a->x + b->x;
    out->y = a->y + b->y;
    out->z = a->z + b->z;
}

void vec3_scale(const vec3_t *v, double s, vec3_t *out) {
    out->x = v->x * s;
    out->y = v->y * s;
    out->z = v->z * s;
}

void vec3_normalize(vec3_t *v) {
    double n = vec3_norm(v);
    if (n > 1e-15) {
        v->x /= n;
        v->y /= n;
        v->z /= n;
    }
}

/* === 4x4 матричные операции === */

void mat4_identity(double m[4][4]) {
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            m[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
}

void mat4_mul(const double a[4][4], const double b[4][4], double out[4][4]) {
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            out[i][j] = 0.0;
            for (int k = 0; k < 4; k++) {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
}

void mat4_vec4_mul(const double m[4][4], const double v[4], double out[4]) {
    for (int i = 0; i < 4; i++) {
        out[i] = 0.0;
        for (int k = 0; k < 4; k++) {
            out[i] += m[i][k] * v[k];
        }
    }
}

void mat4_transpose(const double m[4][4], double out[4][4]) {
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            out[i][j] = m[j][i];
        }
    }
}

double mat4_det(const double m[4][4]) {
    double det = 0.0;
    double minor[3][3];

    for (int j = 0; j < 4; j++) {
        int col = 0;
        for (int c = 0; c < 4; c++) {
            if (c == j) {
                continue;
            }
            for (int r = 1; r < 4; r++) {
                minor[r - 1][col] = m[r][c];
            }
            col++;
        }
        double sign = (j % 2 == 0) ? 1.0 : -1.0;
        det += sign * m[0][j] * mat3_det(minor);
    }
    return det;
}

int mat4_inv(const double m[4][4], double out[4][4]) {
    double det = mat4_det(m);
    if (fabs(det) < 1e-30) {
        return -1;
    }

    double invdet = 1.0 / det;
    double minor[3][3];

    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            int row = 0;
            for (int r = 0; r < 4; r++) {
                if (r == i) {
                    continue;
                }
                int col = 0;
                for (int c = 0; c < 4; c++) {
                    if (c == j) {
                        continue;
                    }
                    minor[row][col] = m[r][c];
                    col++;
                }
                row++;
            }
            double sign = ((i + j) % 2 == 0) ? 1.0 : -1.0;
            out[j][i] = sign * mat3_det(minor) * invdet;
        }
    }
    return 0;
}

/* === 2x2 операции === */

void mat2_identity(double m[2][2]) {
    m[0][0] = 1.0;
    m[0][1] = 0.0;
    m[1][0] = 0.0;
    m[1][1] = 1.0;
}

void mat2_add(const double a[2][2], const double b[2][2], double out[2][2]) {
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            out[i][j] = a[i][j] + b[i][j];
        }
    }
}

int mat2_inv(const double m[2][2], double out[2][2]) {
    double det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    if (fabs(det) < 1e-30) {
        return -1;
    }

    double invdet = 1.0 / det;
    out[0][0] = m[1][1] * invdet;
    out[0][1] = -m[0][1] * invdet;
    out[1][0] = -m[1][0] * invdet;
    out[1][1] = m[0][0] * invdet;
    return 0;
}

/* === 6x6 орбитальные операции — speed-optimized, no malloc, Gauss-Jordan with
 * partial pivot === */
void mat6_identity(double m[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            m[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
}

void mat6_copy(const double src[6][6], double dst[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            dst[i][j] = src[i][j];
        }
    }
}

void mat6_add(const double a[6][6], const double b[6][6], double out[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            out[i][j] = a[i][j] + b[i][j];
        }
    }
}

void mat6_mul(const double a[6][6], const double b[6][6], double out[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            double s = 0;
            for (int k = 0; k < 6; k++) {
                s += a[i][k] * b[k][j];
            }
            out[i][j] = s;
        }
    }
}

void mat6_transpose(const double m[6][6], double out[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            out[i][j] = m[j][i];
        }
    }
}

void mat6_vec6_mul(const double m[6][6], const double v[6], double out[6]) {
    for (int i = 0; i < 6; i++) {
        double s = 0;
        for (int k = 0; k < 6; k++) {
            s += m[i][k] * v[k];
        }
        out[i] = s;
    }
}

void mat6_outer_add(double A[6][6], const double u[6], const double v[6],
                    double scale) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            A[i][j] += scale * u[i] * v[j];
        }
    }
}

int mat6_inv(const double m[6][6], double out[6][6]) {
    double aug[6][12];
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            aug[i][j] = m[i][j];
        }
        for (int j = 0; j < 6; j++) {
            aug[i][6 + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < 6; col++) {
        int pivot = col;
        double maxv = fabs(aug[col][col]);
        for (int r = col + 1; r < 6; r++) {
            double v = fabs(aug[r][col]);
            if (v > maxv) {
                maxv = v;
                pivot = r;
            }
        }
        if (maxv < 1e-30) {
            return -1;
        }
        if (pivot != col) {
            for (int c = col; c < 12; c++) {
                double tmp = aug[col][c];
                aug[col][c] = aug[pivot][c];
                aug[pivot][c] = tmp;
            }
        }
        double div = aug[col][col];
        for (int c = col; c < 12; c++) {
            aug[col][c] /= div;
        }
        for (int r = 0; r < 6; r++) {
            if (r != col) {
                double factor = aug[r][col];
                if (fabs(factor) < 1e-18) {
                    continue;
                }
                for (int c = col; c < 12; c++) {
                    aug[r][c] -= factor * aug[col][c];
                }
            }
        }
    }
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            out[i][j] = aug[i][6 + j];
        }
    }
    return 0;
}

int mat6_cholesky(const double A[6][6], double L[6][6]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            L[i][j] = 0.0;
        }
    }
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0;
            for (int k = 0; k < j; k++) {
                s += L[i][k] * L[j][k];
            }
            if (i == j) {
                double val = A[i][i] - s;
                if (val <= 1e-18) {
                    return -1;  // not SPD, add jitter
                }
                L[i][j] = sqrt(val);
            } else {
                if (fabs(L[j][j]) < 1e-15) {
                    return -1;
                }
                L[i][j] = (A[i][j] - s) / L[j][j];
            }
        }
    }
    return 0;
}
