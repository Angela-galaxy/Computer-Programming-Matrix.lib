#include "matrix.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    float a[9] = {1,2,3,4,5,6,7,8,9};
    float b[9] = {9,8,7,6,5,4,3,2,1};
    float expected[9] = {9,16,21,24,25,24,21,16,9};
    float *result = elementWiseMultiply(a, b, 3, 3);
    assert(result);
    for (int i = 0; i < 9; ++i)
        assert(fabsf(result[i] - expected[i]) < 0.0001f);
    free(result);
    assert(!elementWiseMultiply(NULL, b, 3, 3));
    assert(!elementWiseMultiply(a, b, 4, 3));
    puts("Elementwise multiplication tests passed.");
    return 0;
}