#include "../include/linear_algebra.h"
#include <assert.h>

int main() {
    double y_data[3] = {1, 2, 3};
    MatrixView y = {
        .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = y_data};

    double x_data[3] = {3, 2, 1};
    MatrixView x = {
        .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = x_data};

    matrix_axpy(-1.0, &x, &y);

    double expected_data[3] = {-2, 0, 2};
    MatrixView expected = {.rows = 3,
                           .cols = 1,
                           .row_stride = 1,
                           .col_stride = 1,
                           .data = expected_data};

    assert(matrix_approximately_equal(&y, &expected, 1e-15));

    double A_data[3 * 3] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    MatrixView A = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = A_data};

    matrix_gemv(1, &A, &x, 0.5, &y);

    double expected_gemv_data[3] = {9, 28, 47};
    MatrixView expected_gemv = {.rows = 3,
                                .cols = 1,
                                .row_stride = 1,
                                .col_stride = 1,
                                .data = expected_gemv_data};
    assert(matrix_approximately_equal(&y, &expected_gemv, 1e-15));

    assert(matrix_scalar_product(&x, &y) == 3 * 9 + 2 * 28 + 1 * 47);

    double B_data[3 * 3] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    MatrixView B = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = A_data};

    matrix_scale(0.5, &B);

    double C_data[3 * 3] = {0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5};
    MatrixView C = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = A_data};

    assert(matrix_approximately_equal(&B, &C, 1e-15));

    MatrixView *Z = matrix_zero(3, 2);
    double Z_expected_data[3 * 2] = {0, 0, 0, 0, 0, 0};
    MatrixView Z_expected = {.rows = 3,
                             .cols = 2,
                             .row_stride = 2,
                             .col_stride = 1,
                             .data = Z_expected_data};

    assert(matrix_approximately_equal(Z, &Z_expected, 1e-15));

    matrix_free(Z);

    return 0;
}
