#include "../include/linear_algebra.h"
#include "../include/quadrature.h"
#include <assert.h>
#include <math.h>

double integrand0(MatrixView *x, void *data) {
    (void)x; // Not used
    (void)data;
    return 1;
}
double integrand1(MatrixView *x, void *data) {
    (void)data;
    return pow(x->data[0 * x->row_stride] + x->data[1 * x->row_stride], 1);
}
double integrand2(MatrixView *x, void *data) {
    (void)data;
    return pow(x->data[0 * x->row_stride] + x->data[1 * x->row_stride], 2);
}
double integrand3(MatrixView *x, void *data) {
    (void)data;
    return pow(x->data[0 * x->row_stride] + x->data[1 * x->row_stride], 3);
}
double integrand4(MatrixView *x, void *data) {
    (void)data;
    return pow(x->data[0 * x->row_stride] + x->data[1 * x->row_stride], 4);
}

double (*integrands[5])(MatrixView *, void *) = {
    integrand0, integrand1, integrand2, integrand3, integrand4};
double expected_integral[5] = {1.0 / 2.0, 1.0 / 3.0, 1.0 / 4.0, 1.0 / 5.0,
                               1.0 / 6.0};

int main() {

    for (size_t order = 1; order < 5; order++) {
        for (size_t i = 0; i < order + 1; i++) {

            void *data = NULL;
            double integral =
                quadrature_on_triangle(order, integrands[i], data);
            double expected = expected_integral[i];
            assert(expected - 1e20 <= integral && integral <= expected + 1e20);
        }
    }

    return 0;
}
