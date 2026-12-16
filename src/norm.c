#include "../include/linear_algebra.h"
#include <assert.h>
#include <math.h>

double max_norm(MatrixView *x) {

    assert(x->cols == 1);

    double max = 0;
    for (size_t i = 0; i < x->rows; i++) {

        if (fabs(x->data[x->row_stride * i]) > max) {
            max = fabs(x->data[x->row_stride * i]);
        }
    }

    return max;
}
