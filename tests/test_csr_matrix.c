#include "../include/linear_algebra.h"
#include <assert.h>

int main() {

    COOList *A_list = coo_list_empty(5, 4, 1);

    for (size_t i = 1; i < 4; i++) {
        coo_push_back(A_list, i, 3 - i, i);
    }
    coo_push_back(A_list, 2, 2, 22);
    coo_push_back(A_list, 3, 1, 31);
    coo_push_back(A_list, 4, 2, 42);
    coo_push_back(A_list, 4, 3, 43);

    CSRMatrix *A = csr_from_coo(A_list);
    coo_free(A_list);

    double x_data[4] = {1, 2, 3, 4};
    MatrixView x = {
        .rows = 4, .cols = 1, .row_stride = 1, .col_stride = 0, .data = x_data};

    double y_data[5] = {5, 6, 7, 8, 9};
    MatrixView y = {
        .rows = 5, .cols = 1, .row_stride = 1, .col_stride = 0, .data = y_data};

    csr_gemv(0.42, A, &x, 0.2049, &y);

    double expected_data[5] = {1.0245, 2.4894, 30.8343, 28.9392, 127.0041};
    MatrixView expected = {.rows = 5,
                           .cols = 1,
                           .row_stride = 1,
                           .col_stride = 0,
                           .data = expected_data};

    assert(matrix_approximately_equal(&y, &expected, 1e-15));

    csr_free(A);

    return 0;
}
