#ifndef FINITE_ELEMENTS_H
#define FINITE_ELEMENTS_H

#include "linear_algebra.h"
#include "mesh.h"
#include <stdlib.h>

CSRMatrix *fem_assemble_stiffnes(Mesh *mesh, MatrixView *(*kappa)(MatrixView *),
                                 double (*kappa0)(MatrixView *));

MatrixView *fem_assemble_load(Mesh *mesh, double (*f)(MatrixView *));

double fem_evaluate(Mesh *mesh, MatrixView *coefficients, MatrixView *x);

#endif
