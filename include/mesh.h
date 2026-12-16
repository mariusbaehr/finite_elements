#ifndef MESH_H
#define MESH_H

#include "../include/linear_algebra.h"
#include <stdlib.h>

typedef enum {
    POINT1,
    LINE2,
    LINE3,
    TRIANGLE3,
    TRIANGLE6,
    TETRAHEDRON4,
} ElementType;

size_t element_type_point_count(ElementType element_type);
size_t element_type_topological_dimension(ElementType element_type);

double ref_basis(ElementType element_type, size_t loc_index, MatrixView *x);
MatrixView *grad_ref_basis(ElementType element_type, size_t loc_index,
                           MatrixView *x);

typedef struct {
    double origin_data[2]; // TODO such a structure works only for elements
                           // where
    MatrixView origin;     // 1. jac is constant
                           // 2. Affine transformations are sufficient
                           // 3. 2d
    double jac_data[2 * 2];
    MatrixView jac;

    double det_jac;

    double jac_inverse_data[2 * 2];
    MatrixView jac_inverse;
    MatrixView jac_inverse_T;
} ElementTransform;

typedef struct {
    size_t geo_dim;
    size_t top_dim;
    size_t points_count;
    double *points;

    size_t element_types_count;
    ElementType *element_types;
    size_t *element_points_offsets; // Because of the different simplex types
                                    // (e.g. LINE2 for the boundary and
                                    // TRIANGLE3 for the surface)
    size_t *element_points;         // All elements, including boundary

    size_t *elements_offsets;
    int *physical_types; // Material, or Neuman, Diriclet boundary type
} Mesh;

void volume_elements(Mesh *mesh, size_t *volume_index, ElementType *volume_type,
                     size_t *volume_point_count, size_t *volume_start,
                     size_t *volume_end);

void calculate_element_transform(ElementTransform *transform, const Mesh *mesh,
                                 ElementType element_type, size_t element);
Mesh *mesh_read(char *path);
void mesh_free(Mesh *mesh);

#endif
