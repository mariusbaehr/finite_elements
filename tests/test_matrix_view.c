#include "../include/linear_algebra.h"
#include <assert.h>

int main() {
    double a_data[3] = {1, 2, 3};
    MatrixView a = {
        .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = a_data};

    double b_data[3] = {3, 2, 1};
    MatrixView b = {
        .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = b_data};

    matrix_axpy(-1.0, &b, &a);

    double a_expected_data[3] = {-2, 0, 2};
    MatrixView a_expected = {.rows = 3,
                             .cols = 1,
                             .row_stride = 1,
                             .col_stride = 1,
                             .data = a_expected_data};

    assert(matrix_approximately_equal(&a, &a_expected, 1e-15));

    double c_data[3 * 3] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    MatrixView c = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = c_data};

    matrix_gemv(1, &c, &b, 0.5, &a);

    double a2_expected_data[3] = {9, 28, 47};
    MatrixView a2_expected = {.rows = 3,
                              .cols = 1,
                              .row_stride = 1,
                              .col_stride = 1,
                              .data = a2_expected_data};
    assert(matrix_approximately_equal(&a, &a2_expected, 1e-15));

    assert(matrix_scalar_product(&b, &a) == 3 * 9 + 2 * 28 + 1 * 47);

    double d_data[3 * 3] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    MatrixView d = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = d_data};

    matrix_scale(0.5, &d);

    double e_data[3 * 3] = {0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5};
    MatrixView e = {
        .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = e_data};

    assert(matrix_approximately_equal(&d, &e, 1e-15));

    MatrixView *f = matrix_zero(3, 2);
    double f_expected_data[3 * 2] = {0, 0, 0, 0, 0, 0};
    MatrixView f_expected = {.rows = 3,
                             .cols = 2,
                             .row_stride = 2,
                             .col_stride = 1,
                             .data = f_expected_data};

    assert(matrix_approximately_equal(f, &f_expected, 1e-15));

    matrix_free(f);

    double g_data[3 * 3] = {1, 2, 3, 4, 5, 6, 7, 8, 9};

    MatrixView g_view2 = {
        .rows = 1, .cols = 5, .row_stride = 0, .col_stride = 2, .data = g_data};

    MatrixView *g_view2_copy = matrix_copy(&g_view2);

    for (size_t i = 0; i < 5; i++) {
        assert(g_view2_copy->data[i] == 1 + i * 2);
        // Specifically test that underlying data is continuous;
    }

    matrix_free(g_view2_copy);

    return 0;
}
