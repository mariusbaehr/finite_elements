#include "../include/linear_algebra.h"
#include <assert.h>

int main () {
	double y_data[3*3] = {1, 1, 1, 2, 2, 2, 3, 3, 3};
	MatrixView y = { .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = y_data};

	double x_data[3*3] = {1, 1, 1, 2, 2, 2, 3, 3, 3};
	MatrixView x_transposed = { .rows = 3, .cols = 3, .row_stride = 1, .col_stride = 3, .data = x_data};

	matrix_axpy(-1.0, &x_transposed, &y);

	double expected_data[3*3] = {0, -1, -2, 1, 0, -1, 2, 1, 0};
	MatrixView expected = { .rows = 3, .cols = 3, .row_stride = 3, .col_stride = 1, .data = expected_data};

	assert(matrix_approximately_equal(&y, &expected, 1e-15));
	
	return 0;
}
