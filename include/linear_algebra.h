#include <stdlib.h>

struct matrix_view {
	size_t rows;
	size_t cols;
	size_t row_stride;
	size_t col_stride;
	double *data;
};
typedef struct matrix_view MatrixView;

void matrix_axpy (double alpha, const MatrixView *x, MatrixView *y);
void matrix_gemv (double alpha, const MatrixView *A, const MatrixView *x, double beta, MatrixView *y);
double matrix_scalar_product(const MatrixView *x, const MatrixView *y);


struct csr_matrix{
	size_t rows;
	size_t cols;
	size_t data_count;
	double *data;
	size_t *col_index;
	size_t *row_prefix;
};
typedef struct csr_matrix CSRMatrix;

void csr_gemv(double alpha, const CSRMatrix *A, const MatrixView *x, double beta, MatrixView *y);
void csr_free(CSRMatrix *A);
void crs_printer(const CSRMatrix *A);


struct coo_entry{
	size_t row;
	size_t column;
	double data;
};
typedef struct coo_entry COOEntry;

struct coo_list{
	size_t rows;
	size_t cols;
	size_t length;
	size_t capacity;
	COOEntry *coo_entries;
};
typedef struct coo_list COOList;

CSRMatrix *csr_from_coo(const COOList *coo_list);
COOList *coo_list_empty(size_t rows, size_t cols, size_t capacity);
void coo_push_back(COOList *coo_list, size_t row, size_t col, double data);
void coo_free(COOList *coo_list);


void conjugate_gradients(const CSRMatrix *A, const MatrixView *y, MatrixView *x0, double tolerance);
