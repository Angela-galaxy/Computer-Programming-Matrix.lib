#include "matrix.h"
#include <stdlib.h>

static int valid_size(int rows, int cols)
{
    return rows > 0 && rows <= 3 && cols > 0 && cols <= 3;
}
float *elementWiseMultiply(float *A, float *B, int rows, int cols)
{
    if (!A || !B || !valid_size(rows, cols)) return NULL;
    float *result = malloc((size_t)rows * cols * sizeof *result);
    if (!result) return NULL;
    for (int i = 0; i < rows * cols; ++i) result[i] = A[i] * B[i];
    return result;
}
