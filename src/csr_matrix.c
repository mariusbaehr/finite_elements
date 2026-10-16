#include "../include/linear_algebra.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

void csr_gemv(double alpha, const CSRMatrix *A, const MatrixView *x,
              double beta, MatrixView *y) {

    assert(A->cols == x->rows);
    assert(A->rows == y->rows);
    assert(x->cols == 1);
    assert(y->cols == 1);

    for (size_t row = 0; row < y->rows; row++) {
        y->data[row * y->row_stride] *= beta;
    }

    size_t row = 0;
    for (size_t element = 0; element < A->data_count; element++) {

        if (A->row_prefix[row + 1] == element) {
            row++;
        }

        size_t col = A->col_index[element];
        y->data[row * y->row_stride] +=
            alpha * A->data[element] * x->data[col * x->row_stride];
    }
}

void csr_free(CSRMatrix *A) {

    free(A->data);
    free(A->col_index);
    free(A->row_prefix);
    free(A);
}

void csr_printer(const CSRMatrix *A) {

    size_t row = 0;
    size_t col = 0;
    size_t row_prefix = 0;

    size_t i = 0;

    while (row < A->rows) {

        if ((col == 0) && (row == 0)) {
            printf("[[");
        } else if (col == 0) {
            printf(" [");
        }

        if ((row_prefix < A->row_prefix[row + 1]) && (A->col_index[i] == col)) {
            printf("%.2f", A->data[i]);
            i++;
            row_prefix++;
        } else {
            printf("    ");
        }

        col++;

        if ((col == A->cols) && (row + 1 == A->rows)) {
            printf("]]\n");
            row++;
            col = 0;
        } else if (col == A->cols) {
            printf("]\n");
            row++;
            col = 0;
        } else {
            printf(", ");
        }
    }

    printf("data:         [");
    for (size_t i = 0; i + 1 < A->data_count; i++) {
        printf("%f, ", A->data[i]);
    }
    printf("%f]\n", A->data[A->data_count - 1]);

    printf("column index: [");
    for (size_t i = 0; i + 1 < A->data_count; i++) {
        printf("%lu, ", A->col_index[i]);
    }
    printf("%lu]\n", A->col_index[A->data_count - 1]);

    printf("row prefix:   [");
    for (size_t i = 0; i < A->rows; i++) {
        printf("%lu, ", A->row_prefix[i]);
    }
    printf("%lu]\n", A->row_prefix[A->rows]);
}
