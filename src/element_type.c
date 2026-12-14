#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include <assert.h>
#include <stdbool.h>

size_t element_type_point_count(ElementType element_type) {
    switch (element_type) {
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
        assert(false);
    }
}
