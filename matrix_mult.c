#include "matrix.h"
#include <stdlib.h>

static int valid_size(int rows, int cols)
{
    return rows > 0 && rows <= 3 && cols > 0 && cols <= 3;
}
float *matrixMultiply3x3(float *A, float *B, int rowsA, int colsA, int rowsB, int colsB)
{
    if (!A || !B || !valid_size(rowsA, colsA) ||
        !valid_size(rowsB, colsB) || colsA != rowsB) return NULL;
    float *result = malloc((size_t)rowsA * colsB * sizeof *result);
    if (!result) return NULL;
    for (int i = 0; i < rowsA; ++i) {
        for (int j = 0; j < colsB; ++j) {
            result[i * colsB + j] = 0.0f;
            for (int k = 0; k < colsA; ++k)
                result[i * colsB + j] += A[i * colsA + k] * B[k * colsB + j];
        }
    }
    return result;
}
