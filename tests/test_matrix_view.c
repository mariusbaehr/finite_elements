#include "../include/linear_algebra.h"
#include <assert.h>

int main () {
	double y_data[3] = {1, 2, 3};
	MatrixView y = { .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = y_data};

	double x_data[3] = {3, 2, 1};
	MatrixView x = { .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = x_data};

	matrix_axpy(-1.0, &x, &y);

	double expected_data[3] = {-2, 0, 2};
	MatrixView expected = { .rows = 3, .cols = 1, .row_stride = 1, .col_stride = 1, .data = expected_data};

	assert(matrix_approximately_equal(&y, &expected, 1e-15));
	
	return 0;
}
