#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include "../include/quadrature.h"
#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

typedef struct {
    MatrixView *(*kappa)(MatrixView *);
    double (*kappa0)(MatrixView *);
    ElementTransform transform;
    size_t i;
    size_t j;
} StiffnesIntegrandData;

double stiffnes_integrand(MatrixView *x, void *data_) {

    StiffnesIntegrandData *data = (StiffnesIntegrandData *)data_;

    MatrixView *ref_x = matrix_copy(&data->transform.origin);
    matrix_gemv(1, &data->transform.jac, x, 1, ref_x);
    MatrixView *ref_kappa = data->kappa(ref_x);

    MatrixView *grad_ref_basis_i = grad_ref_basis(TRIANGLE3, data->i, x);
    MatrixView *tmp1 = grad_ref_basis(TRIANGLE3, data->j, x);
    MatrixView *tmp2 = matrix_zero(x->rows, x->cols);
    matrix_gemv(1, &data->transform.jac_inverse_T, tmp1, 0, tmp2);
    matrix_gemv(1, ref_kappa, tmp2, 0, tmp1);
    matrix_gemv(1, &data->transform.jac_inverse, tmp1, 0, tmp2);

    double y = matrix_scalar_product(grad_ref_basis_i, tmp2);

    y += data->kappa0(ref_x) * ref_basis(TRIANGLE3, data->i, x) *
         ref_basis(TRIANGLE3, data->j, x);

    y *= fabs(data->transform.det_jac);

    matrix_free(ref_x);
    matrix_free(ref_kappa);
    matrix_free(grad_ref_basis_i);
    matrix_free(tmp1);
    matrix_free(tmp2);

    return y;
}

CSRMatrix *fem_assemble_stiffnes(Mesh *mesh, MatrixView *(*kappa)(MatrixView *),
                                 double (*kappa0)(MatrixView *)) {

    size_t volume_index;
    ElementType volume_type;
    size_t volume_point_count;
    size_t volume_start;
    size_t volume_end;
    volume_elements(mesh, &volume_index, &volume_type, &volume_point_count,
                    &volume_start, &volume_end);

    size_t rows = mesh->points_count;
    size_t cols = rows;
    size_t capacity = (volume_end - volume_start) * volume_point_count;

    COOList *coo_stiffnes = coo_list_empty(rows, cols, capacity);

    for (size_t e = volume_start; e < volume_end; e += volume_point_count) {

        ElementTransform transform;
        calculate_element_transform(&transform, mesh, volume_type, e);

        StiffnesIntegrandData data = {
            .kappa = kappa, .kappa0 = kappa0, .transform = transform};

        for (size_t i = 0; i < volume_point_count; i++) {
            for (size_t j = 0; j < volume_point_count; j++) {

                data.i = i;
                data.j = j;

                double integral = quadrature_on_triangle(
                    4, stiffnes_integrand,
                    &data); // TODO works only for TRIANGLE3 embedded into R^2

                coo_push_back(coo_stiffnes, mesh->element_points[e + i],
                              mesh->element_points[e + j], integral);
            }
        }
    }
    CSRMatrix *stiffnes = csr_from_coo(coo_stiffnes);
    coo_free(coo_stiffnes);
    return stiffnes;
}

typedef struct {
    double (*f)(MatrixView *);
    ElementTransform transform;
    size_t i;

} LoadIntegrandData;

double load_integrand(MatrixView *x, void *data_) {

    // currently only works for Dirichlet boundary conditions, which is not
    // checked
    LoadIntegrandData *data = (LoadIntegrandData *)data_;

    MatrixView *ref_x = matrix_copy(&data->transform.origin);
    matrix_gemv(1, &data->transform.jac, x, 1, ref_x);

    double y = data->f(ref_x) * ref_basis(TRIANGLE3, data->i, x);
    y *= fabs(data->transform.det_jac);
    matrix_free(ref_x);

    return y;
}

MatrixView *fem_assemble_load(Mesh *mesh, double (*f)(MatrixView *)) {

    size_t volume_index;
    ElementType volume_type;
    size_t volume_point_count;
    size_t volume_start;
    size_t volume_end;
    volume_elements(mesh, &volume_index, &volume_type, &volume_point_count,
                    &volume_start, &volume_end);

    size_t rows = mesh->points_count;

    double *load_data = calloc(rows, sizeof(double));
    MatrixView *load = malloc(sizeof(MatrixView));
    load->rows = rows;
    load->cols = 1;
    load->row_stride = 1;
    load->col_stride = 0;
    load->data = load_data;

    for (size_t e = volume_start; e < volume_end; e += volume_point_count) {

        ElementTransform transform;
        calculate_element_transform(&transform, mesh, volume_type, e);

        LoadIntegrandData data = {.f = f, .transform = transform};

        for (size_t i = 0; i < volume_point_count; i++) {

            data.i = i;

            double integral = quadrature_on_triangle(
                4, load_integrand,
                &data); // TODO works only for TRIANGLE3 embedded into R^2

            load_data[mesh->element_points[e + i]] += integral;
        }
    }
    return load;
}
