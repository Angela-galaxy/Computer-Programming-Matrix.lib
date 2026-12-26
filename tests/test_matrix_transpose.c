#include "../matrix.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

// All test matrices contain at most six elements.
static void check(float *a, int rows, int cols, const float *expected)
{
    float original[6];
    size_t count = (size_t)rows * (size_t)cols;
    assert(count <= 6);
    for (size_t i = 0; i < count; i++) {
        original[i] = a[i];
    }

    float *t = transpose(a, rows, cols);
    assert(t != NULL && t != a);
    for (size_t i = 0; i < count; i++) {
        assert(t[i] == expected[i]);
        assert(a[i] == original[i]);
    }

    float *back = transpose(t, cols, rows);
    assert(back != NULL && back != t);
    for (size_t i = 0; i < count; i++) {
        assert(back[i] == original[i]);
    }
    free(back);
    free(t);
}

int main(void)
{
    float a[] = {1, 2, 3, 4, 5, 6};
    float square[] = {1, 3, 2, 4};
    float wide[] = {1, 4, 2, 5, 3, 6};
    float tall[] = {1, 3, 5, 2, 4, 6};
    check(a, 2, 2, square);
    check(a, 2, 3, wide);
    check(a, 3, 2, tall);
    check(a, 1, 1, a);
    check(a, 1, 6, a);
    check(a, 6, 1, a);
    float zeros[6] = {0};
    check(zeros, 2, 3, zeros);
    float x[] = {-1.5f, 2.25f, 0, -3};
    float y[] = {-1.5f, 0, 2.25f, -3};
    check(x, 2, 2, y);
    puts("PASS: shapes, values, unchanged input, double transpose");

    assert(transpose(NULL, 1, 1) == NULL);
    assert(transpose(a, 0, 1) == NULL);
    assert(transpose(a, 1, 0) == NULL);
    assert(transpose(a, -1, 1) == NULL);
    assert(transpose(a, 1, -1) == NULL);
    puts("PASS: NULL and invalid dimensions");

#if SIZE_MAX == UINT32_MAX
    assert(transpose(a, 65536, 65536) == NULL);
    assert(transpose(a, 32768, 32768) == NULL);
    puts("PASS: element count and byte size overflow");
#endif
    return 0;
}
