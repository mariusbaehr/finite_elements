#include "../include/linear_algebra.h"
#include "../include/quadrature.h"
#include <assert.h>

#define MAX_ORDER 4

// Source: https://doi.org/10.1002/nme.1620210612

double points1_data[1 * 2] = {1.0 / 3.0, 1.0 / 3.0};
double points2_data[3 * 2] = {1.0 / 2.0, 0, 1.0 / 2.0, 1.0 / 2.0, 0, 1.0 / 2.0};
double points3_data[4 * 2] = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 5.0, 1.0 / 5.0,
                              1.0 / 5.0, 3.0 / 5.0, 3.0 / 5.0, 1.0 / 5.0};
double points4_data[6 * 2] = {
    0.108103018168070, 0.445948490915965, 0.445948490915965, 0.108103018168070,
    0.445948490915965, 0.445948490915965, 0.816847572980459, 0.091576213509771,
    0.091576213509771, 0.816847572980459, 0.091576213509771, 0.091576213509771};

double weights1_data[1] = {1.0 / 2.0};
double weights2_data[3] = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};
double weights3_data[4] = {-9.0 / 32.0, 25.0 / 96.0, 25.0 / 96.0, 25.0 / 96.0};
double weights4_data[6] = {0.111690794839006, 0.111690794839006,
                           0.111690794839006, 0.054975871827661,
                           0.054975871827661, 0.054975871827661};

MatrixView points1 = {.rows = 1,
                      .cols = 2,
                      .row_stride = 2,
                      .col_stride = 1,
                      .data = points1_data};
MatrixView points2 = {.rows = 3,
                      .cols = 2,
                      .row_stride = 2,
                      .col_stride = 1,
                      .data = points2_data};
MatrixView points3 = {.rows = 4,
                      .cols = 2,
                      .row_stride = 2,
                      .col_stride = 1,
                      .data = points3_data};
MatrixView points4 = {.rows = 6,
                      .cols = 2,
                      .row_stride = 2,
                      .col_stride = 1,
                      .data = points4_data};

MatrixView weights1 = {.rows = 1,
                       .cols = 1,
                       .row_stride = 1,
                       .col_stride = 0,
                       .data = weights1_data};
MatrixView weights2 = {.rows = 3,
                       .cols = 1,
                       .row_stride = 1,
                       .col_stride = 0,
                       .data = weights2_data};
MatrixView weights3 = {.rows = 4,
                       .cols = 1,
                       .row_stride = 1,
                       .col_stride = 0,
                       .data = weights3_data};
MatrixView weights4 = {.rows = 6,
                       .cols = 1,
                       .row_stride = 1,
                       .col_stride = 0,
                       .data = weights4_data};

typedef struct {
    size_t points_count;
    MatrixView *points;
    MatrixView *weights;
} QuadratureRule;

QuadratureRule quadrature_rules[MAX_ORDER] = {
    [0] = {.points_count = 1, .points = &points1, .weights = &weights1},

    [1] = {.points_count = 3, .points = &points2, .weights = &weights2},

    [2] = {.points_count = 4, .points = &points3, .weights = &weights3},

    [3] = {.points_count = 6, .points = &points4, .weights = &weights4}};

double quadrature_on_triangle(int order,
                              double (*integrand)(MatrixView *, void *),
                              void *data) {

    assert(order <= MAX_ORDER);

    QuadratureRule quadrature_rule = quadrature_rules[order - 1];

    MatrixView *points = quadrature_rule.points;
    MatrixView *weights = quadrature_rule.weights;

    double integral = 0;
    for (size_t i = 0; i < quadrature_rule.points_count; i++) {

        MatrixView point = {.rows = points->cols,
                            .cols = 1,
                            .row_stride = 1,
                            .col_stride = 0,
                            &points->data[i * points->row_stride]};
        // Returns points[i,:].T
        // Does only work if point1,point2... are the rows of points
        integral +=
            weights->data[weights->row_stride * i] * integrand(&point, data);
    }

    return integral;
}
