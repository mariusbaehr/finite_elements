#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>

// Source:
// https://stackoverflow.com/questions/2049582/how-to-determine-if-a-point-is-in-a-2d-triangle
bool point_inside_triangle(double *point, double *v0, double *v1, double *v2) {
    // TODO: would be saver if point was a matrix view

    double d0 = (point[0] - v0[0]) * (v1[1] - v0[1]) -
                (point[1] - v0[1]) * (v1[0] - v0[0]);
    double d1 = (point[0] - v1[0]) * (v2[1] - v1[1]) -
                (point[1] - v1[1]) * (v2[0] - v1[0]);
    double d2 = (point[0] - v2[0]) * (v0[1] - v2[1]) -
                (point[1] - v2[1]) * (v0[0] - v2[0]);

    bool inside =
        (d0 >= 0 && d1 >= 0 && d2 >= 0) || (d0 <= 0 && d1 <= 0 && d2 <= 0);

    return inside;
}

double fem_evaluate(Mesh *mesh, MatrixView *coefficients, MatrixView *x) {

    assert(coefficients->cols == 1);

    // TODO only works for 2d, and TRIANGLE3

    size_t volume_index;
    ElementType volume_type;
    size_t volume_point_count;
    size_t volume_start;
    size_t volume_end;
    volume_elements(mesh, &volume_index, &volume_type, &volume_point_count,
                    &volume_start, &volume_end);

    assert(volume_type == TRIANGLE3);
    for (size_t e = volume_start; e < volume_end; e += volume_point_count) {

        size_t v0_index = mesh->element_points[e];
        size_t v1_index = mesh->element_points[e + 1];
        size_t v2_index = mesh->element_points[e + 2];

        double *v0 = mesh->points + 2 * v0_index;
        double *v1 = mesh->points + 2 * v1_index;
        double *v2 = mesh->points + 2 * v2_index;

        bool inside = point_inside_triangle(x->data, v0, v1, v2);
        if (inside) {

            ElementTransform transform;
            calculate_element_transform(&transform, mesh, volume_type, e);

            MatrixView *tmp = matrix_copy(x);
            matrix_axpy(-1, &transform.origin, tmp);

            MatrixView *x_ref = matrix_zero(tmp->rows, tmp->cols);
            matrix_gemv(1, &transform.jac_inverse, tmp, 0, x_ref);

            double y = ref_basis(volume_type, 0, x_ref) *
                       coefficients->data[coefficients->row_stride * v0_index];
            y += ref_basis(volume_type, 1, x_ref) *
                 coefficients->data[coefficients->row_stride * v1_index];
            y += ref_basis(volume_type, 2, x_ref) *
                 coefficients->data[coefficients->row_stride * v2_index];

            matrix_free(tmp);
            matrix_free(x_ref);

            return y;
        }
    }
}
