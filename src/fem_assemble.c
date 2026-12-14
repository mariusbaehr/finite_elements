#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include "../include/quadrature.h"
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

typedef struct {
    MatrixView *(*kappa)(MatrixView *);
    double (*kappa0)(MatrixView *);

    size_t i;
    size_t j;

    MatrixView *vertex1;
    MatrixView *jac;
    double det_jac;
    MatrixView *jac_inverse;
    MatrixView *jac_inverse_T;

} IntegrandData;

double integrand(MatrixView *x, void *data_) {

    IntegrandData *data = (IntegrandData *)data_;

    MatrixView *ref_x = matrix_copy(data->vertex1);
    matrix_gemv(1, data->jac, x, 1, ref_x);
    MatrixView *ref_kappa = data->kappa(ref_x);

    MatrixView *grad_ref_basis_i = grad_ref_basis(TRIANGLE3, data->i, x);
    MatrixView *tmp1 = grad_ref_basis(TRIANGLE3, data->j, x);
    MatrixView *tmp2 = matrix_zero(x->rows, x->cols);
    matrix_gemv(1, data->jac_inverse_T, tmp1, 0, tmp2);
    matrix_gemv(1, ref_kappa, tmp2, 0, tmp1);
    matrix_gemv(1, data->jac_inverse, tmp1, 0, tmp2);

    double y = matrix_scalar_product(grad_ref_basis_i, tmp2);

    y += data->kappa0(ref_x) * ref_basis(TRIANGLE3, data->i, x) *
         ref_basis(TRIANGLE3, data->j, x);

    y *= fabs(data->det_jac);

    matrix_free(ref_x);
    matrix_free(ref_kappa);
    matrix_free(grad_ref_basis_i);
    matrix_free(tmp1);
    matrix_free(tmp2);

    return y;
}

CSRMatrix *fem_assemble_stiffnes(Mesh *mesh, MatrixView *(*kappa)(MatrixView *),
                                 double (*kappa0)(MatrixView *)) {

    size_t volume_index; // volume here refers top dimensional elements
                         // TODO: Assert for the moment there is only one
    for (size_t i = 0; i < mesh->element_types_count; i++) {

        if (element_type_topological_dimension(mesh->element_types[i]) ==
            mesh->top_dim) {
            assert(mesh->element_types[i] ==
                   TRIANGLE3); // TODO: Assert for the moment its TRIANGLE3
            volume_index = i;
        }
    }
    size_t volume_point_count =
        element_type_point_count(mesh->element_types[volume_index]);
    size_t volume_start = mesh->element_points_offsets[volume_index];
    size_t volume_end = mesh->element_points_offsets[volume_index + 1];

    size_t rows = mesh->points_count;
    size_t cols = rows;
    size_t capacity = (volume_end - volume_start) * volume_point_count;

    COOList *coo_stiffnes = coo_list_empty(rows, cols, capacity);

    for (size_t e = volume_start; e < volume_end; e += volume_point_count) {

        // TODO: Only works for TRIANGLE3

        size_t v1_index = mesh->element_points[e];
        size_t v2_index = mesh->element_points[e + 1];
        size_t v3_index = mesh->element_points[e + 2];

        double v1_0 = mesh->points[2*v1_index];
        double v1_1 = mesh->points[2*v1_index + 1];
        double v2_0 = mesh->points[2*v2_index];
        double v2_1 = mesh->points[2*v2_index + 1];
        double v3_0 = mesh->points[2*v3_index];
        double v3_1 = mesh->points[2*v3_index + 1];

        MatrixView vertex1 = {.rows = 2,
                              .cols = 1,
                              .row_stride = 1,
                              .col_stride = 0,
                              .data = (double[]){v1_0, v1_1}};
        MatrixView jac = {.rows = 2,
                          .cols = 2,
                          .row_stride = 2,
                          .col_stride = 1,
                          .data = (double[]){v2_0 - v1_0, v3_0 - v1_0,
                                             v2_1 - v1_1, v3_1 - v1_1}};
        double det_jac = jac.data[0] * jac.data[3] - jac.data[1] * jac.data[2];
        MatrixView jac_inverse = {.rows = 2,
                                  .cols = 2,
                                  .row_stride = 2,
                                  .col_stride = 1,
                                  .data = (double[]){jac.data[3], -jac.data[1],
                                                     -jac.data[2], jac.data[0]}};
        matrix_scale(1 / det_jac, &jac_inverse);
        MatrixView jac_inverse_T = {.rows = 2,
                                    .cols = 2,
                                    .row_stride = 1,
                                    .col_stride = 2,
                                    .data = jac_inverse.data};

        IntegrandData data = {.kappa = kappa,
                              .kappa0 = kappa0,
                              .vertex1 = &vertex1,
                              .jac = &jac,
                              .det_jac = det_jac,
                              .jac_inverse = &jac_inverse,
                              .jac_inverse_T = &jac_inverse_T};

        for (size_t i = 0; i < volume_point_count; i++) {
            for (size_t j = 0; j < volume_point_count; j++) {

                data.i = i;
                data.j = j;

		   		size_t global_i = mesh->element_points[e + i];
				size_t global_j = mesh->element_points[e + j];
				printf( "Element: %zu | local (%zu,%zu) | global (%zu,%zu)\n", e / volume_point_count, i, j, global_i, global_j);

                double integral = quadrature_on_triangle(
                    4, integrand, &data); // TODO works only in 2d

                coo_push_back(coo_stiffnes, mesh->element_points[e + i],
                              mesh->element_points[e + j], integral);
            }
        }
    }
    CSRMatrix *stiffnes = csr_from_coo(coo_stiffnes);
    coo_free(coo_stiffnes);
    return stiffnes;
}


MatrixView* fem_assemble_load(Mesh *mesh, double (*f)(MatrixView *));
