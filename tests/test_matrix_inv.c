#include "../matrix.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define EPS 1e-4f

static int near(float a, float b)
{
    return fabsf(a - b) < EPS;
}

static void check_matrix(const float *got, const float *expected, int n)
{
    for (int i = 0; i < n; i++) {
        assert(near(got[i], expected[i]));
    }
}

// Check that A * B is the 3x3 identity matrix.
static void check_identity(const float *A, const float *B)
{
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            float sum = 0.0f;
            for (int k = 0; k < 3; k++) {
                sum += A[i * 3 + k] * B[k * 3 + j];
            }
            assert(near(sum, i == j ? 1.0f : 0.0f));
        }
    }
}

static void multiply3x3(const float *A, const float *B, float *out)
{
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            out[i * 3 + j] = 0.0f;
            for (int k = 0; k < 3; k++) {
                out[i * 3 + j] += A[i * 3 + k] * B[k * 3 + j];
            }
        }
    }
}

// Check the four Penrose conditions, which uniquely define the pseudoinverse:
// APA = A, PAP = P, and both AP and PA are symmetric.
static void check_pseudo_inverse(float *A)
{
    float AP[9], PA[9], tmp[9];
    float *P = pseudoInverse(A, 3, 3);
    assert(P != NULL && P != A);
    multiply3x3(A, P, AP);
    multiply3x3(P, A, PA);
    multiply3x3(AP, A, tmp);
    check_matrix(tmp, A, 9);
    multiply3x3(PA, P, tmp);
    check_matrix(tmp, P, 9);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < i; j++) {
            assert(near(AP[i * 3 + j], AP[j * 3 + i]));
            assert(near(PA[i * 3 + j], PA[j * 3 + i]));
        }
    }
    free(P);
}

int main(void)
{
    // determinant2x2
    float m2[] = {1, 2, 3, 4};
    float m2b[] = {-1.5f, 2, 0.5f, 4};
    assert(near(determinant2x2(m2), -2.0f));
    assert(near(determinant2x2(m2b), -7.0f));
    assert(determinant2x2(NULL) == 0.0f);
    puts("PASS: determinant2x2");

    // determinant3x3
    float a[] = {1, 2, 3, 0, 1, 4, 5, 6, 0};      // det = 1
    float b[] = {4, 7, 2, 3, 6, 1, 2, 5, 3};      // det = 9
    float diag[] = {2, 0, 0, 0, 3, 0, 0, 0, 4};   // det = 24
    float sing[] = {1, 2, 3, 4, 5, 6, 7, 8, 9};   // det = 0
    assert(near(determinant3x3(a), 1.0f));
    assert(near(determinant3x3(b), 9.0f));
    assert(near(determinant3x3(diag), 24.0f));
    assert(near(determinant3x3(sing), 0.0f));
    assert(determinant3x3(NULL) == 0.0f);
    puts("PASS: determinant3x3");

    // adjoint
    float adj_a[] = {-24, 18, 5, 20, -15, -4, -5, 4, 1};
    float adj_diag[] = {12, 0, 0, 0, 8, 0, 0, 0, 6};
    float *adj = adjoint(a, 3, 3);
    assert(adj != NULL);
    check_matrix(adj, adj_a, 9);
    free(adj);
    adj = adjoint(diag, 3, 3);
    assert(adj != NULL);
    check_matrix(adj, adj_diag, 9);
    free(adj);
    assert(adjoint(NULL, 3, 3) == NULL);
    assert(adjoint(a, 2, 2) == NULL);
    assert(adjoint(a, 3, 2) == NULL);
    puts("PASS: adjoint");

    // invMatrix3x3
    float a_copy[9];
    for (int i = 0; i < 9; i++) {
        a_copy[i] = a[i];
    }
    float *inv = invMatrix3x3(a, 3, 3);
    assert(inv != NULL && inv != a);
    check_matrix(inv, adj_a, 9);     // det = 1, so inverse == adjoint
    check_matrix(a, a_copy, 9);      // input unchanged
    check_identity(a, inv);
    free(inv);

    float inv_diag[] = {0.5f, 0, 0, 0, 1.0f / 3.0f, 0, 0, 0, 0.25f};
    inv = invMatrix3x3(diag, 3, 3);
    assert(inv != NULL);
    check_matrix(inv, inv_diag, 9);
    free(inv);

    inv = invMatrix3x3(b, 3, 3);
    assert(inv != NULL);
    check_identity(b, inv);
    check_identity(inv, b);
    free(inv);
    puts("PASS: invMatrix3x3 values, A * inv(A) = I");

    assert(invMatrix3x3(sing, 3, 3) == NULL);
    assert(invMatrix3x3(NULL, 3, 3) == NULL);
    assert(invMatrix3x3(a, 2, 2) == NULL);
    assert(invMatrix3x3(a, 3, 4) == NULL);
    puts("PASS: singular matrix, NULL and invalid sizes");

    // pseudoInverse
    float *pinv = pseudoInverse(a, 3, 3);
    assert(pinv != NULL);
    check_matrix(pinv, adj_a, 9);    // invertible: equals the inverse
    check_matrix(a, a_copy, 9);      // input unchanged
    free(pinv);

    float rank2[] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    float pinv_rank2[] = {-23.0f / 36, -1.0f / 6, 11.0f / 36,
                          -1.0f / 18, 0, 1.0f / 18,
                          19.0f / 36, 1.0f / 6, -7.0f / 36};
    pinv = pseudoInverse(rank2, 3, 3);
    assert(pinv != NULL);
    check_matrix(pinv, pinv_rank2, 9);
    free(pinv);

    float rank1[] = {1, 2, 3, 2, 4, 6, 3, 6, 9};
    float nonsym1[] = {0, 1, 2, 0, 0, 0, 0, 3, 6};
    float zero[9] = {0};
    check_pseudo_inverse(a);
    check_pseudo_inverse(b);
    check_pseudo_inverse(diag);
    check_pseudo_inverse(sing);
    check_pseudo_inverse(rank2);
    check_pseudo_inverse(rank1);
    check_pseudo_inverse(nonsym1);
    pinv = pseudoInverse(zero, 3, 3);
    assert(pinv != NULL);
    check_matrix(pinv, zero, 9);
    free(pinv);

    // Small but invertible: the zero threshold must be relative, not absolute.
    float tiny[] = {1e-4f, 0, 0, 0, 2e-4f, 0, 0, 0, 4e-4f};
    pinv = pseudoInverse(tiny, 3, 3);
    assert(pinv != NULL);
    assert(fabsf(pinv[0] - 10000.0f) < 0.1f);
    assert(fabsf(pinv[4] - 5000.0f) < 0.1f);
    assert(fabsf(pinv[8] - 2500.0f) < 0.1f);
    free(pinv);

    assert(pseudoInverse(NULL, 3, 3) == NULL);
    assert(pseudoInverse(a, 2, 2) == NULL);
    assert(pseudoInverse(a, 3, 4) == NULL);
    puts("PASS: pseudoInverse");
    return 0;
}
