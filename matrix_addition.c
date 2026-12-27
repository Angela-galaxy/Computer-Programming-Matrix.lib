#include "matrix.h"
#include <stdint.h>
#include <stdlib.h>

float *matrixAdd(float *A, float *B, int rows, int cols)
{
    if (A == NULL || B == NULL || rows <= 0 || cols <= 0) {
        return NULL;
    }

    // Check both the element count and the allocation size before multiplying.
    size_t r = (size_t)rows;
    size_t c = (size_t)cols;
    if (r > SIZE_MAX / c) {
        return NULL;
    }
    size_t count = r * c;
    if (count > SIZE_MAX / sizeof(float)) {
        return NULL;
    }

    float *result = malloc(count * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (size_t i = 0; i < count; i++) {
        result[i] = A[i] + B[i];
    }
    return result;
}
