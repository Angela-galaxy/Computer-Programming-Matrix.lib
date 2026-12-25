#include "../matrix.h"
#include <assert.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static void check_sum(float *a, float *b, const float *expected, int rows, int cols)
{
    float *sum = matrixAdd(a, b, rows, cols);
    assert(sum != NULL && sum != a && sum != b);
    for (size_t i = 0; i < (size_t)rows * (size_t)cols; i++) {
        assert(sum[i] == expected[i]);
    }
    free(sum);
}

int main(void)
{
    float a[] = {1, 2, 3, 4, 5, 6};
    float b[] = {6, 4, 2, 1, 3, 5};
    float zeros[6] = {0};
    float expected[] = {7, 6, 5, 5, 8, 11};
    check_sum(a, b, expected, 2, 2);
    check_sum(a, b, expected, 2, 3);
    float original[] = {1, 2, 3, 4, 5, 6};
    check_sum(a, zeros, original, 2, 3);
    check_sum(zeros, a, original, 3, 2);
    check_sum(b, a, expected, 6, 1);
    float doubled[] = {2, 4, 6, 8, 10, 12};
    check_sum(a, a, doubled, 1, 6);
    check_sum(a, b, expected, 1, 1);
    puts("PASS: square, rectangular, zero, 1x1, column, row, shared input");

    float x[] = {-1.5f, 2.25f};
    float y[] = {0.5f, -3.0f};
    float answer[] = {-1.0f, -0.75f};
    check_sum(x, y, answer, 1, 2);
    assert(x[0] == -1.5f && x[1] == 2.25f);
    assert(y[0] == 0.5f && y[1] == -3.0f);
    puts("PASS: negative and fractional values, unchanged inputs");

    assert(matrixAdd(NULL, NULL, 1, 1) == NULL);
    assert(matrixAdd(NULL, b, 1, 1) == NULL);
    assert(matrixAdd(a, NULL, 1, 1) == NULL);
    assert(matrixAdd(a, b, 0, 1) == NULL);
    assert(matrixAdd(a, b, 1, 0) == NULL);
    assert(matrixAdd(a, b, -1, 1) == NULL);
    assert(matrixAdd(a, b, 1, -1) == NULL);
    puts("PASS: NULL inputs, zero and negative dimensions");

    // These sizes overflow a 32-bit size_t with four-byte floats.
#if SIZE_MAX == UINT32_MAX && INT_MAX == 2147483647
    assert(matrixAdd(a, b, 65536, 65536) == NULL);
    assert(matrixAdd(a, b, 32768, 32768) == NULL);
    puts("PASS: element count and byte size overflow");
#else
    puts("SKIP: overflow cases require the 32-bit build");
#endif
    return 0;
}
