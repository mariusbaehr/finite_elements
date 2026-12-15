#include "../include/mesh.h"
#include <assert.h>

void volume_elements(Mesh *mesh, size_t *volume_index, ElementType *volume_type,
                     size_t *volume_point_count, size_t *volume_start,
                     size_t *volume_end) {

    size_t volume_elements_count = 0;
    for (size_t i = 0; i < mesh->element_types_count; i++) {

        if (element_type_topological_dimension(mesh->element_types[i]) ==
            mesh->top_dim) {
            assert(mesh->element_types[i] ==
                   TRIANGLE3); // TODO: Assert for the moment its TRIANGLE3
            *volume_index = i; // volume here refers top dimensional elements
                               // TODO: Assert for the moment there is only one
            *volume_type = mesh->element_types[i];

            volume_elements_count++;
        }
    }
    assert(volume_elements_count == 1);
    *volume_point_count =
        element_type_point_count(mesh->element_types[*volume_index]);
    *volume_start = mesh->element_points_offsets[*volume_index];
    *volume_end = mesh->element_points_offsets[*volume_index + 1];
}
