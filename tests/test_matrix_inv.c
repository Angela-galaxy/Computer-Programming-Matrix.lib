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
    return 0;
}
