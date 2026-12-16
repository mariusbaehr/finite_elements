#ifndef LINEAR_ALGEBRA_H
#define LINEAR_ALGEBRA_H

#include <stdbool.h>
#include <stdlib.h>

typedef struct {
    size_t rows;
    size_t cols;
    size_t row_stride;
    size_t col_stride;
    double *data;
} MatrixView;

void matrix_view_printer(const MatrixView *A);
bool matrix_approximately_equal(const MatrixView *A, const MatrixView *B,
                                double tol);
void matrix_axpy(double alpha, const MatrixView *x, MatrixView *y);
void matrix_gemv(double alpha, const MatrixView *A, const MatrixView *x,
                 double beta, MatrixView *y);
double matrix_scalar_product(const MatrixView *x, const MatrixView *y);
void matrix_scale(double alpha, MatrixView *y);
MatrixView *matrix_zero(size_t rows, size_t cols);
MatrixView *matrix_copy(const MatrixView *A);
void matrix_free(MatrixView *A);

typedef struct {
    size_t rows;
    size_t cols;
    size_t data_count;
    double *data;
    size_t *col_index;
    size_t *row_prefix;
} CSRMatrix;

void csr_gemv(double alpha, const CSRMatrix *A, const MatrixView *x,
              double beta, MatrixView *y);
void csr_free(CSRMatrix *A);
void csr_printer(const CSRMatrix *A);

typedef struct {
    size_t row;
    size_t col;
    double data;
} COOEntry;

typedef struct {
    size_t rows;
    size_t cols;
    size_t length;
    size_t capacity;
    COOEntry *coo_entries;
} COOList;

CSRMatrix *csr_from_coo(COOList *coo_list);
COOList *coo_list_empty(size_t rows, size_t cols, size_t capacity);
void coo_push_back(COOList *coo_list, size_t row, size_t col, double data);
void coo_free(COOList *coo_list);

typedef enum { SUCCESSFUL = 0, MAX_ITERATIONS_REACHED = 1 } Status;
Status conjugate_gradient(const CSRMatrix *A, const MatrixView *y,
                          MatrixView *x0, const CSRMatrix *Preconditioner,
                          double tol);

double max_norm(MatrixView *x);
#endif
