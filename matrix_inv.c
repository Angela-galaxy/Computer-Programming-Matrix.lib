#include "matrix.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>

// Matrices are stored row-major: element (i, j) of an n x n matrix is A[i * n + j].

// Below this absolute value a determinant is treated as zero (singular matrix).
#define DET_EPSILON 1e-6f

// Jacobi iteration in pseudoInverse: relative orthogonality threshold and sweep limit.
#define JACOBI_EPSILON 1e-15
#define JACOBI_MAX_SWEEPS 30

// Determinant of a 2x2 matrix {a, b, c, d}: ad - bc.
// Returns 0 when A is NULL.
float determinant2x2(float *A)
{
    if (A == NULL) {
        return 0.0f;
    }
    return A[0] * A[3] - A[1] * A[2];
}

// Copy the 2x2 minor of a 3x3 matrix obtained by deleting row r and column c.
static void minor3x3(const float *A, int r, int c, float *out)
{
    int k = 0;
    for (int i = 0; i < 3; i++) {
        if (i == r) {
            continue;
        }
        for (int j = 0; j < 3; j++) {
            if (j == c) {
                continue;
            }
            out[k++] = A[i * 3 + j];
        }
    }
}

// Cofactor C(r, c) = (-1)^(r + c) * det(minor(r, c)).
static float cofactor3x3(const float *A, int r, int c)
{
    float m[4];
    minor3x3(A, r, c, m);
    float d = determinant2x2(m);
    return ((r + c) % 2 == 0) ? d : -d;
}

// Determinant of a 3x3 matrix by cofactor expansion along the first row.
// Returns 0 when A is NULL.
float determinant3x3(float *A)
{
    if (A == NULL) {
        return 0.0f;
    }
    float det = 0.0f;
    for (int j = 0; j < 3; j++) {
        det += A[j] * cofactor3x3(A, 0, j);
    }
    return det;
}

// Adjugate (classical adjoint) of a 3x3 matrix: the transpose of the cofactor matrix.
// Only 3x3 is supported; returns NULL for any other size, for NULL input,
// or when memory allocation fails. The caller must free the result.
float *adjoint(float *A, int rows, int cols)
{
    if (A == NULL || rows != 3 || cols != 3) {
        return NULL;
    }

    float *result = malloc(9 * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            // adj(A)[j][i] = C(i, j)
            result[j * 3 + i] = cofactor3x3(A, i, j);
        }
    }
    return result;
}

// Inverse of a 3x3 matrix: A^-1 = adj(A) / det(A).
// Returns NULL when the size is not 3x3, A is NULL, the matrix is singular
// (|det| < DET_EPSILON), or memory allocation fails. The caller must free the result.
float *invMatrix3x3(float *A, int rows, int cols)
{
    if (A == NULL || rows != 3 || cols != 3) {
        return NULL;
    }

    float det = determinant3x3(A);
    if (fabsf(det) < DET_EPSILON) {
        return NULL;
    }

    float *result = adjoint(A, rows, cols);
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < 9; i++) {
        result[i] /= det;
    }
    return result;
}

// Moore-Penrose pseudoinverse of a 3x3 matrix, computed from its SVD.
// Unlike invMatrix3x3 it also exists for singular matrices; for an invertible
// matrix it equals the inverse, and for the zero matrix it is the zero matrix.
// Returns NULL when the size is not 3x3, A is NULL, or memory allocation fails.
// The caller must free the result.
float *pseudoInverse(float *A, int rows, int cols)
{
    if (A == NULL || rows != 3 || cols != 3) {
        return NULL;
    }

    float *result = malloc(9 * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    // One-sided Jacobi: rotate pairs of columns until W = A * V has orthogonal
    // columns. Then W = U * S, so column j of W has length sigma_j.
    double W[9];
    double V[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    for (int i = 0; i < 9; i++) {
        W[i] = A[i];
    }

    int rotated = 1;
    for (int sweep = 0; sweep < JACOBI_MAX_SWEEPS && rotated; sweep++) {
        rotated = 0;
        for (int p = 0; p < 2; p++) {
            for (int q = p + 1; q < 3; q++) {
                double pp = 0.0, qq = 0.0, pq = 0.0;
                for (int i = 0; i < 3; i++) {
                    pp += W[i * 3 + p] * W[i * 3 + p];
                    qq += W[i * 3 + q] * W[i * 3 + q];
                    pq += W[i * 3 + p] * W[i * 3 + q];
                }
                if (fabs(pq) <= JACOBI_EPSILON * sqrt(pp * qq)) {
                    continue; // already orthogonal
                }
                rotated = 1;

                double zeta = (qq - pp) / (2.0 * pq);
                double t = (zeta >= 0.0 ? 1.0 : -1.0) / (fabs(zeta) + sqrt(1.0 + zeta * zeta));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = c * t;
                for (int i = 0; i < 3; i++) {
                    double wp = W[i * 3 + p], wq = W[i * 3 + q];
                    W[i * 3 + p] = c * wp - s * wq;
                    W[i * 3 + q] = s * wp + c * wq;
                    double vp = V[i * 3 + p], vq = V[i * 3 + q];
                    V[i * 3 + p] = c * vp - s * vq;
                    V[i * 3 + q] = s * vp + c * vq;
                }
            }
        }
    }

    double sigma[3];
    double sigma_max = 0.0;
    for (int j = 0; j < 3; j++) {
        sigma[j] = sqrt(W[j] * W[j] + W[3 + j] * W[3 + j] + W[6 + j] * W[6 + j]);
        if (sigma[j] > sigma_max) {
            sigma_max = sigma[j];
        }
    }

    // A+ = V * S+ * U^T = sum over nonzero sigma_j of v_j * w_j^T / sigma_j^2.
    // Singular values within float rounding error of zero (relative to the
    // largest one) are treated as zero.
    double tolerance = 3.0 * FLT_EPSILON * sigma_max;
    double sum[9] = {0};
    for (int k = 0; k < 3; k++) {
        if (sigma[k] <= tolerance) {
            continue;
        }
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                sum[i * 3 + j] += V[i * 3 + k] * W[j * 3 + k] / (sigma[k] * sigma[k]);
            }
        }
    }
    for (int i = 0; i < 9; i++) {
        result[i] = (float)sum[i];
    }
    return result;
}
