#include "../include/linear_algebra.h"
#include <assert.h>
#include <string.h>

size_t CG_MAX_ITERATIONS = 100;

Status conjugate_gradient(const CSRMatrix *A, const MatrixView *y,
                          MatrixView *x0, const CSRMatrix *Preconditioner,
                          double tol) {

    size_t rows = A->rows;

    assert(A->cols == rows);
    assert(y->rows == rows);
    assert(y->cols == 1);
    assert(x0->rows == rows);
    assert(x0->cols == 1);
    if (Preconditioner != NULL) {
        assert(Preconditioner->rows == rows);
        assert(Preconditioner->cols == rows);
    }

    Status status = MAX_ITERATIONS_REACHED;

    MatrixView *residual = matrix_copy(y);
    csr_gemv(-1, A, x0, 1, residual);

    MatrixView *descent_direction = matrix_zero(rows, 1);

    if (Preconditioner != NULL) {
        csr_gemv(1, Preconditioner, residual, 0, descent_direction);
    } else {
        matrix_axpy(1, residual, descent_direction);
    }

    MatrixView *preconditioner_times_residual = matrix_copy(descent_direction);

    double squared_error = matrix_scalar_product(
        residual, preconditioner_times_residual); // Technicaly this is only an
                                                  // approximation of the error
    double step_length;

    MatrixView *conjugate_descent_direction = matrix_zero(rows, 1);
    double descent_multiplier;

    for (size_t i = 0; i < CG_MAX_ITERATIONS; i++) {

        csr_gemv(1, A, descent_direction, 0, conjugate_descent_direction);
        step_length =
            squared_error / matrix_scalar_product(descent_direction,
                                                  conjugate_descent_direction);

        matrix_axpy(step_length, descent_direction, x0);
        matrix_axpy(-1 * step_length, conjugate_descent_direction, residual);
        if (Preconditioner != NULL) {
            csr_gemv(1, Preconditioner, residual, 0,
                     preconditioner_times_residual);
        } else {
            matrix_scale(0, preconditioner_times_residual);
            matrix_axpy(1, residual, preconditioner_times_residual);
        }

        descent_multiplier = 1 / squared_error;
        squared_error =
            matrix_scalar_product(residual, preconditioner_times_residual);
        descent_multiplier *= squared_error;

        matrix_scale(descent_multiplier, descent_direction);
        matrix_axpy(1, preconditioner_times_residual, descent_direction);

        if (squared_error < tol * tol) {
            status = SUCCESSFUL;
            break;
        }
    }

    matrix_free(residual);
    matrix_free(descent_direction);
    matrix_free(preconditioner_times_residual);
    matrix_free(conjugate_descent_direction);

    return status;
}
