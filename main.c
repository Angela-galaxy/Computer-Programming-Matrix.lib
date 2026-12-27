#include <stdio.h>
#include <stdlib.h>
#include "matrix.h"

int main(void) {
    float A[4] = {1, 2, 3, 4};
    float B[4] = {5, 6, 7, 8};

    float* R = elementWiseMultiply(A, B, 2, 2);

    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            printf("%.1f ", R[i * 2 + j]);
        }
        printf("\n");
    }
    free(R);
    return 0;
}