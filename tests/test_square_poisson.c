#include "../include/finite_elements.h"
#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include <assert.h>
#include <gmshc.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define PI 3.1415926535897932384626433

MatrixView *kappa(MatrixView *x) {
    assert(x->cols == 1);

    double *id_data = calloc(x->rows * x->rows, sizeof(double));
    for (size_t i = 0; i < x->rows; i++) {
        id_data[i * x->rows + i] = 1;
    }

    MatrixView *id = malloc(sizeof(MatrixView));
    id->rows = x->rows;
    id->cols = x->rows;
    id->row_stride = x->rows;
    id->col_stride = 1;
    id->data = id_data;

    return id;
}

double kappa0(MatrixView *x) {
    (void)x;
    return 0;
}

double f(MatrixView *x) {

    assert(x->rows == 2);
    assert(x->cols == 1);

    return 2 * PI * PI * sin(PI * x->data[x->row_stride * 0]) *
           sin(PI * x->data[x->row_stride * 1]);
}

double exact_solution(MatrixView *x) {
    return sin(PI * x->data[x->row_stride * 0]) *
           sin(PI * x->data[x->row_stride * 1]);
}

double boundary_value(MatrixView *x) {
    (void)x;
    return 0.0;
}

void generate_unit_square_mesh(char *path, double h) {
    int ierr = 0;

    gmshInitialize(0, NULL, 0, 0, &ierr);
    gmshOptionSetNumber("General.Terminal", 0, &ierr);

    gmshModelAdd("unit_square", &ierr);

    gmshModelGeoAddPoint(0.0, 0.0, 0.0, h, 1, &ierr);
    gmshModelGeoAddPoint(1.0, 0.0, 0.0, h, 2, &ierr);
    gmshModelGeoAddPoint(1.0, 1.0, 0.0, h, 3, &ierr);
    gmshModelGeoAddPoint(0.0, 1.0, 0.0, h, 4, &ierr);

    gmshModelGeoAddLine(1, 2, 1, &ierr);
    gmshModelGeoAddLine(2, 3, 2, &ierr);
    gmshModelGeoAddLine(3, 4, 3, &ierr);
    gmshModelGeoAddLine(4, 1, 4, &ierr);

    int curves[] = {1, 2, 3, 4};
    gmshModelGeoAddCurveLoop(curves, 4, 1, -1, &ierr);
    gmshModelGeoAddPlaneSurface((int[]){1}, 1, 1, &ierr);

    gmshModelGeoSynchronize(&ierr);

    int boundary[] = {1, 2, 3, 4};
    gmshModelAddPhysicalGroup(1, boundary, 4, 1, "Dirichlet", &ierr);
    gmshModelSetPhysicalName(1, 1, "Dirichlet", &ierr);

    int surface[] = {1};
    gmshModelAddPhysicalGroup(2, surface, 1, 2, "Domain", &ierr);

    gmshModelMeshGenerate(2, &ierr);

    gmshWrite(path, &ierr);
    gmshFinalize(&ierr);
}

int main() {

    double h[5] = {0.2, 0.1, 0.05, 0.025, 0.0125};

    printf("=======================================\n");
    printf("  Poisson Equation on Square FEM TEST  \n");
    printf("=======================================\n");
    printf(" Mesh size:         Maximum error:\n");

    for (size_t i = 0; i < 5; i++) {
        char path[100];
        snprintf(path, sizeof(path), "meshes/unit_square_%.4f.msh", h[i]);

        generate_unit_square_mesh(path, h[i]);

        Mesh *mesh = mesh_read(path);

        COOList *stiffnes_list = fem_assemble_stiffnes(mesh, kappa, kappa0);
        MatrixView *load = fem_assemble_load(mesh, f);

        fem_apply_dirichlet(stiffnes_list, load, mesh, *boundary_value);

        CSRMatrix *stiffnes = csr_from_coo(stiffnes_list);
        coo_free(stiffnes_list);

        MatrixView *coefficients = matrix_zero(stiffnes->rows, 1);

        Status status =
            conjugate_gradient(stiffnes, load, coefficients, NULL, 1e-10);
        assert(status == 0);

        size_t test_N = 10;
        double test_h = 1.0 / test_N;
        MatrixView *exact_solution_evaluation =
            matrix_zero((test_N + 1) * (test_N + 1), 1);
        MatrixView *fem_solution_evaluation =
            matrix_zero((test_N + 1) * (test_N + 1), 1);

        for (size_t i = 0; i < test_N + 1; i++) {
            for (size_t j = 0; j < test_N + 1; j++) {

                double data[2] = {i * test_h, j * test_h};
                MatrixView x = {.rows = 2,
                                .cols = 1,
                                .row_stride = 1,
                                .col_stride = 0,
                                .data = data};
                exact_solution_evaluation->data[test_N * i + j] =
                    exact_solution(&x);
                fem_solution_evaluation->data[test_N * i + j] =
                    fem_evaluate(mesh, coefficients, &x);
            }
        }

        matrix_axpy(-1, exact_solution_evaluation, fem_solution_evaluation);
        double max = max_norm(fem_solution_evaluation);
        printf(" %-12.6lf       %12.4e\n", h[i], max);

        matrix_free(exact_solution_evaluation);
        matrix_free(fem_solution_evaluation);
        matrix_free(load);
        csr_free(stiffnes);
        mesh_free(mesh);
        matrix_free(coefficients);
    }

    return 0;
}
