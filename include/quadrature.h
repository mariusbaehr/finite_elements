#ifndef QUADRATURE_H
#define QUADRATURE_H

#include "linear_algebra.h"

double quadrature_on_triangle(int order,
                              double (*integrand)(MatrixView *, void *),
                              void *data);
#endif
