#include "../include/linear_algebra.h"
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>

void matrix_view_printer(const MatrixView *A) {

    printf("[");
    for (size_t row = 0; row < A->rows; row++) {

        if (row != 0) {
            printf(" ");
        }
        printf("[");

        for (size_t col = 0; col < A->cols - 1; col++) {
            printf("%f, ", A->data[row * A->row_stride + col * A->col_stride]);
        }
        printf("%f]",
               A->data[row * A->row_stride + (A->cols - 1) * A->col_stride]);

        if (row == A->rows - 1) {
            printf("]\n");
        } else {
            printf("\n");
        }
    }
}

bool matrix_approximately_equal(const MatrixView *A, const MatrixView *B,
                                double tol) {

    assert(A->rows == B->rows);
    assert(A->cols == B->cols);

    for (size_t row = 0; row < A->rows; row++) {
        for (size_t col = 0; col < A->cols; col++) {

            double distance =
                B->data[row * B->row_stride + col * B->col_stride] -
                A->data[row * A->row_stride + col * A->col_stride];

            if ((distance > tol) || (-distance > tol)) {
                return false;
            }
        }
    }

    return true;
}

void matrix_axpy(double alpha, const MatrixView *x, MatrixView *y) {

    assert(x->rows == y->rows);
    assert(x->cols == 1);
    assert(y->cols == 1);

    for (size_t row = 0; row < x->rows; row++) {
        y->data[row * y->row_stride] += alpha * x->data[row * x->row_stride];
    }
}

void matrix_gemv(double alpha, const MatrixView *A, const MatrixView *x,
                 double beta, MatrixView *y) {

    assert(A->rows == y->rows);
    assert(A->cols == x->rows);
    assert(x->cols == 1);
    assert(y->cols == 1);

    for (size_t i = 0; i < y->rows; i++) {

        y->data[i * y->row_stride] *= beta;
        for (size_t j = 0; j < A->rows; j++) {
            y->data[i * y->row_stride] +=
                alpha * A->data[i * A->row_stride + j * A->col_stride] *
                x->data[j * x->row_stride];
        }
    }
}

double matrix_scalar_product(const MatrixView *x, const MatrixView *y) {

    assert(x->rows == y->rows);
    assert(x->cols == 1);
    assert(y->cols == 1);

    double scalar_product = 0;

    for (size_t row = 0; row < x->rows; row++) {
        scalar_product +=
            y->data[row * y->row_stride] * x->data[row * x->row_stride];
    }

    return scalar_product;
}

void matrix_scale(double alpha, MatrixView *y) {

    for (size_t row = 0; row < y->rows; row++) {
        for (size_t col = 0; col < y->cols; col++) {

            y->data[row * y->row_stride + col * y->col_stride] *= alpha;
        }
    }
}

MatrixView *matrix_zero(size_t rows, size_t cols) {

    MatrixView *A = malloc(sizeof(MatrixView));
    A->rows = rows;
    A->cols = cols;
    A->row_stride = cols;
    A->col_stride = 1;
    A->data = calloc(rows * cols, sizeof(double));

    return A;
}

// MatrixView *matrix_copy(const MatrixView *A);
void matrix_free(MatrixView *A) {

    free(A->data);
    free(A);
}
