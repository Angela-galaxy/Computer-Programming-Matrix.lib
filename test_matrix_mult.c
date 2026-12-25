#include "matrix.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    float a[9] = {1,2,3,4,5,6,7,8,9};
    float b[9] = {9,8,7,6,5,4,3,2,1};
    float expected[9] = {30,24,18,84,69,54,138,114,90};
    float *result = matrixMultiply3x3(a, b, 3, 3, 3, 3);
    assert(result);
    for (int i = 0; i < 9; ++i)
        assert(fabsf(result[i] - expected[i]) < 0.0001f);
    free(result);
    float c[6] = {1,2,3,4,5,6};
    float d[6] = {7,8,9,10,11,12};
    float rectangular[4] = {58,64,139,154};
    result = matrixMultiply3x3(c, d, 2, 3, 3, 2);
    assert(result);
    for (int i = 0; i < 4; ++i)
        assert(fabsf(result[i] - rectangular[i]) < 0.0001f);
    free(result);
    assert(!matrixMultiply3x3(a, NULL, 3, 3, 3, 3));
    assert(!matrixMultiply3x3(a, b, 3, 3, 2, 3));
    puts("Matrix multiplication tests passed.");
    return 0;
}