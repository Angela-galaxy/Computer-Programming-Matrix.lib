#include "matrix.h"
#include <math.h>
#include <stdlib.h>

// Matrices are stored row-major: element (i, j) of an n x n matrix is A[i * n + j].

// Below this absolute value a determinant is treated as zero (singular matrix).
#define DET_EPSILON 1e-6f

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
