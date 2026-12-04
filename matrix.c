#include "matrix.h"
#include <stdlib.h>

// elementwise multiplication of two matrices
float* elementWiseMultiply(float* A, float* B, int rows, int cols) {
    float* result = (float*)malloc(rows * cols * sizeof(float));
    if (result == NULL) {
        return NULL;
    }
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[i * cols + j] = A[i * cols + j] * B[i * cols + j];
        }
    }
    return result;
}
