#include "../include/linear_algebra.h"
#include "../include/mesh.h"
#include "../include/quadrature.h"
#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

bool *get_dirichlet_boundary(Mesh *mesh) {

    bool *is_dirichlet = calloc(mesh->points_count, sizeof(bool));

    size_t surface_index; // TODO abstract this functionality and merge it with
                          // volume_elements
    for (size_t i = 0; i < mesh->element_types_count; i++) {
        if (element_type_topological_dimension(mesh->element_types[i]) ==
            mesh->top_dim - 1) {
            assert(mesh->element_types[i] == LINE2);
            surface_index = i;
            break;
        }
    }

    for (size_t e = mesh->elements_offsets[surface_index];
         e < mesh->elements_offsets[surface_index + 1]; e++) {

        if (mesh->physical_types[e] != 1) {
            // TODO make sure Dirichlet has type 1
            continue;
        }

        // TODO general element types

        size_t surface_offset = mesh->element_points_offsets[surface_index];
        size_t node0 = mesh->element_points[surface_offset + 2 * e];
        size_t node1 = mesh->element_points[surface_offset + 2 * e + 1];

        is_dirichlet[node0] = true;
        is_dirichlet[node1] = true;
    }

    return is_dirichlet;
}

void fem_apply_dirichlet(COOList *stiffnes_list, MatrixView *load, Mesh *mesh,
                         double (*boundary_value)(MatrixView *)) {

    bool *is_dirichlet = get_dirichlet_boundary(mesh);

    for (size_t i = 0; i < stiffnes_list->length; i++) {

        COOEntry coo_entry = stiffnes_list->coo_entries[i];
        if (!is_dirichlet[coo_entry.row] && is_dirichlet[coo_entry.col]) {
            double *data = &mesh->points[2 * coo_entry.col];
            MatrixView x = {.rows = 2,
                            .cols = 1,
                            .row_stride = 1,
                            .col_stride = 0,
                            .data = data};
            load->data[load->row_stride * coo_entry.row] -=
                coo_entry.data * boundary_value(&x);
        }
    }

    for (size_t i = 0; i < mesh->points_count; i++) {
        if (is_dirichlet[i]) {
            double *data = &mesh->points[2 * i];
            MatrixView x = {.rows = 2,
                            .cols = 1,
                            .row_stride = 1,
                            .col_stride = 0,
                            .data = data};
            load->data[load->row_stride * i] = boundary_value(&x);
        }
    }

    for (size_t i = 0; i < stiffnes_list->length; i++) {

        COOEntry *coo_entry = &stiffnes_list->coo_entries[i];
        if (is_dirichlet[coo_entry->row] || is_dirichlet[coo_entry->col]) {
            coo_entry->data = 0;
        }
    }

    for (size_t i = 0; i < mesh->points_count; i++) {
        if (is_dirichlet[i]) {
            coo_push_back(stiffnes_list, i, i, 1);
        }
    }

    free(is_dirichlet);
}
