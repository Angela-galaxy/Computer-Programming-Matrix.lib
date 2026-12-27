#include "matrix.h"
#include <stdint.h>
#include <stdlib.h>

float *transpose(float *A, int rows, int cols)
{
    if (A == NULL || rows <= 0 || cols <= 0) {
        return NULL;
    }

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

    // The transposed matrix has c rows and r columns.
    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < c; j++) {
            result[j * r + i] = A[i * c + j];
        }
    }
    return result;
}
