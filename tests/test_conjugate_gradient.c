#include "../include/linear_algebra.h"
#include <assert.h>
#include <stdio.h>

int main() {

    const size_t rows = 5;

    COOList *A_coo = coo_list_empty(rows, rows, 1);
    for (size_t i = 0; i < rows; i++) {
        coo_push_back(A_coo, i, i, 4);
    }

    for (size_t i = 0; i < rows - 1; i++) {
        coo_push_back(A_coo, i + 1, i, -1);
        coo_push_back(A_coo, i, i + 1, -1);
    }

    CSRMatrix *A = csr_from_coo(A_coo);
    coo_free(A_coo);

    COOList *Preconditioner_coo = coo_list_empty(rows, rows, 1);
    for (size_t i = 0; i < rows; i++) {
        coo_push_back(Preconditioner_coo, i, i, 1.0 / 4);
    }

    CSRMatrix *Preconditioner = csr_from_coo(Preconditioner_coo);
    coo_free(Preconditioner_coo);

    double *y_data = malloc(rows * sizeof(double));
    for (size_t i = 0; i < rows; i++) {
        y_data[i] = i;
    }
    MatrixView y = {.rows = rows,
                    .cols = 1,
                    .row_stride = 1,
                    .col_stride = 0,
                    .data = y_data};

    MatrixView *x = matrix_zero(rows, 1);

    Status status = conjugate_gradient(A, &y, x, Preconditioner, 1e-15);

    assert(status == 0);

    double expected_data[5] = {0.1307692308, 0.5230769231, 0.9615384615,
                               1.3230769231, 1.3307692308};
    MatrixView expected = {.rows = 5,
                           .cols = 1,
                           .row_stride = 1,
                           .col_stride = 0,
                           .data = expected_data};

    assert(matrix_approximately_equal(x, &expected, 1e-10));

    csr_free(A);
    csr_free(Preconditioner);
    free(y_data);
    matrix_free(x);

    return 0;
}
