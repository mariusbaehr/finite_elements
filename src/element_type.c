#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>

size_t element_type_point_count(ElementType element_type) {
    switch (element_type) {
    case POINT1:
        return 1;
    case LINE2:
        return 2;
    case LINE3:
        return 3;
    case TRIANGLE3:
        return 3;
    case TRIANGLE6:
        return 4;
    case TETRAHEDRON4:
        return 6;
    default:
        assert(false);
    }
}

size_t element_type_topological_dimension(ElementType element_type) {

    switch (element_type) {
    case POINT1:
        return 0;
    case LINE2:
        return 1;
    case LINE3:
        return 1;
    case TRIANGLE3:
        return 2;
    case TRIANGLE6:
        return 2;
    case TETRAHEDRON4:
        return 3;
    default:
        assert(false);
    }
}

double ref_basis(ElementType element_type, size_t loc_index, MatrixView *x) {

    assert(x->cols == 1);

    switch (element_type) {
    case TRIANGLE3:

        assert(x->rows == 2);
        assert(loc_index < 3);

        switch (loc_index) {
        case 0:
            return 1 - x->data[x->row_stride * 0] - x->data[x->row_stride * 1];
        case 1:
            return x->data[x->row_stride * 0];
        case 2:
            return x->data[x->row_stride * 1];
        default:
            assert(false);
        }

    default:
        assert(false);
    }
}

MatrixView *grad_ref_basis(ElementType element_type, size_t loc_index,
                           MatrixView *x) {

    assert(x->cols == 1);

    switch (element_type) {
    case TRIANGLE3:

        assert(x->rows == 2);

        double *data = malloc(2 * sizeof(double));
        switch (loc_index) {
        case 0:
            data[0] = -1;
            data[1] = -1;
            break;
        case 1:
            data[0] = 1;
            data[1] = 0;
            break;
        case 2:
            data[0] = 0;
            data[1] = 1;
            break;
        default:
            assert(loc_index < 3);
        }

        MatrixView *grad = malloc(sizeof(MatrixView));
        grad->rows = 2;
        grad->cols = 1;
        grad->row_stride = 1;
        grad->col_stride = 0;
        grad->data = data;

        return grad;

    default:
        fprintf(stderr,
                "Error in grad_base_ref: Unsupported element type = %d\n",
                element_type);
        assert(false);
    }
}

void calculate_element_transform(ElementTransform *transform, const Mesh *mesh,
                                 ElementType element_type, size_t element) {

    assert(element_type == TRIANGLE3);

    size_t origin_index = mesh->element_points[element];
    size_t v2_index = mesh->element_points[element + 1];
    size_t v3_index = mesh->element_points[element + 2];

    transform->origin_data[0] = mesh->points[2 * origin_index];
    transform->origin_data[1] = mesh->points[2 * origin_index + 1];
    double v2_data[2] = {mesh->points[2 * v2_index],
                         mesh->points[2 * v2_index + 1]};
    double v3_data[2] = {mesh->points[2 * v3_index],
                         mesh->points[2 * v3_index + 1]};

    transform->origin = (MatrixView){.rows = 2,
                                     .cols = 1,
                                     .row_stride = 1,
                                     .col_stride = 0,
                                     .data = transform->origin_data};

    transform->jac_data[0] = v2_data[0] - transform->origin_data[0];
    transform->jac_data[1] = v3_data[0] - transform->origin_data[0];
    transform->jac_data[2] = v2_data[1] - transform->origin_data[1];
    transform->jac_data[3] = v3_data[1] - transform->origin_data[1];

    transform->jac = (MatrixView){.rows = 2,
                                  .cols = 2,
                                  .row_stride = 2,
                                  .col_stride = 1,
                                  .data = transform->jac_data};

    transform->det_jac = transform->jac.data[0] * transform->jac.data[3] -
                         transform->jac.data[1] * transform->jac.data[2];
    assert(fabs(transform->det_jac) > 0);

    transform->jac_inverse_data[0] = transform->jac.data[3];
    transform->jac_inverse_data[1] = -transform->jac.data[1];
    transform->jac_inverse_data[2] = -transform->jac.data[2];
    transform->jac_inverse_data[3] = transform->jac.data[0];

    transform->jac_inverse = (MatrixView){.rows = 2,
                                          .cols = 2,
                                          .row_stride = 2,
                                          .col_stride = 1,
                                          .data = transform->jac_inverse_data};

    matrix_scale(1 / transform->det_jac, &transform->jac_inverse);
    transform->jac_inverse_T =
        (MatrixView){.rows = 2,
                     .cols = 2,
                     .row_stride = 1,
                     .col_stride = 2,
                     .data = transform->jac_inverse_data};
}
