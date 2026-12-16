#include "../include/mesh.h"
#include "../include/algorithms.h"
#include <assert.h>
#include <gmshc.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

ElementType gmsh_type_translator(int gmsh_type) {

    switch (gmsh_type) {
    case 1:
        return LINE2;
    case 8:
        return LINE3;
    case 2:
        return TRIANGLE3;
    case 4:
        return TRIANGLE6;
    case 9:
        return TETRAHEDRON4;
    case 15:
        return POINT1;
    default:
        fprintf(stderr, "Error: Not supported type = %d\n", gmsh_type);
        assert(false);
    }
}

Mesh *mesh_read(char *path) {

    Mesh *mesh = calloc(1, sizeof(Mesh));
    mesh->geo_dim = 3;

    int ierr = 0;
    gmshInitialize(0, NULL, 0, 0, &ierr);
    gmshOptionSetNumber("General.Terminal", 0, &ierr);

    gmshOpen(path, &ierr);

    mesh->top_dim = (size_t)gmshModelGetDimension(
        &ierr); // Note in gmsh my top dimension is their physical dimension

    gmshModelMeshRenumberNodes(NULL, 0, NULL, 0,
                               &ierr); // With this, it holds that nodeTags[i]
                                       // == i+1 and can be disregarded
    double *gmsh_points;
    gmshModelMeshGetNodes(NULL, &mesh->points_count, &gmsh_points, NULL, NULL,
                          NULL, -1, -1, 0, 0, &ierr);

    mesh->geo_dim = 2;
    for (size_t i = 0; i < mesh->points_count; i++) {
        if (gmsh_points[3 * i + 2] != 0) {
            mesh->geo_dim = 3;
            break;
        }
    }

    mesh->points = malloc(mesh->geo_dim * mesh->points_count * sizeof(double));
    if (mesh->geo_dim == 2) {

        for (size_t i = 0; i < mesh->points_count; i++) {
            mesh->points[2 * i] = gmsh_points[3 * i];
            mesh->points[2 * i + 1] = gmsh_points[3 * i + 1];
        }

    } else {
        memcpy(mesh->points, gmsh_points,
               mesh->geo_dim * mesh->points_count * sizeof(double));
    }

    gmshModelMeshRenumberElements(NULL, 0, NULL, 0, &ierr);
    int *gmsh_element_types;
    size_t *gmsh_elements_per_types;
    size_t **gmsh_nodes;
    size_t *gmsh_nodes_count;
    size_t **gmsh_element_tags;
    gmshModelMeshGetElements(&gmsh_element_types, &mesh->element_types_count,
                             &gmsh_element_tags, &gmsh_elements_per_types, NULL,
                             &gmsh_nodes, &gmsh_nodes_count, NULL, -1, -1,
                             &ierr);

    mesh->element_types =
        malloc(mesh->element_types_count * sizeof(ElementType));
    mesh->element_points_offsets =
        calloc(mesh->element_types_count + 1, sizeof(size_t));
    mesh->elements_offsets =
        calloc(mesh->element_types_count + 1, sizeof(size_t));

    for (size_t type = 0; type < mesh->element_types_count; type++) {

        ElementType element_type =
            gmsh_type_translator(gmsh_element_types[type]);
        mesh->element_types[type] = element_type;

        size_t points_count = element_type_point_count(element_type);

        mesh->elements_offsets[type] = gmsh_elements_per_types[type];
        mesh->element_points_offsets[type] =
            points_count * gmsh_elements_per_types[type];
    }
    exclusive_scan(mesh->elements_offsets, mesh->element_types_count + 1);
    exclusive_scan(mesh->element_points_offsets, mesh->element_types_count + 1);

    size_t total_element_points =
        mesh->element_points_offsets[mesh->element_types_count];

    mesh->element_points = malloc(total_element_points * sizeof(size_t));
    mesh->physical_types =
        malloc(mesh->elements_offsets[mesh->element_types_count] * sizeof(int));

    for (size_t type = 0; type < mesh->element_types_count; type++) {
        memcpy(mesh->element_points + mesh->element_points_offsets[type],
               gmsh_nodes[type], gmsh_nodes_count[type] * sizeof(size_t));
    }
    for (size_t i = 0; i < total_element_points; i++) {
        mesh->element_points[i]--; // Because gmsh uses 1-based indexing for
                                   // nodes
    }

    for (size_t type = 0; type < mesh->element_types_count; type++) {
        for (size_t e = 0; e < gmsh_elements_per_types[type]; e++) {
            size_t gmsh_element_tag = gmsh_element_tags[type][e];
            int gmsh_dim;
            int gmsh_entity_tag;

            int dummy_gmsh_element_type; // For some reason i can not pass 0

            gmshModelMeshGetElement(gmsh_element_tag, &dummy_gmsh_element_type,
                                    NULL, 0, &gmsh_dim, &gmsh_entity_tag,
                                    &ierr);

            int *gmsh_physical_tags;
            size_t gmsh_physical_tags_count;
            gmshModelGetPhysicalGroupsForEntity(
                gmsh_dim, gmsh_entity_tag, &gmsh_physical_tags,
                &gmsh_physical_tags_count, &ierr);
            assert(gmsh_physical_tags_count <= 1);
            mesh->physical_types[mesh->elements_offsets[type] + e] =
                gmsh_physical_tags_count > 0 ? gmsh_physical_tags[0] : -1;
            gmshFree(gmsh_physical_tags);
        }
    }

    gmshFree(gmsh_points);
    gmshFree(gmsh_element_types);
    gmshFree(gmsh_elements_per_types);
    for (size_t i = 0; i < mesh->element_types_count; i++) {
        gmshFree(gmsh_nodes[i]);
        gmshFree(gmsh_element_tags[i]);
    }
    gmshFree(gmsh_nodes);
    gmshFree(gmsh_element_tags);
    gmshFree(gmsh_nodes_count);

    gmshFinalize(&ierr);

    return mesh;
}

void mesh_free(Mesh *mesh) {

    free(mesh->points);
    free(mesh->element_types);
    free(mesh->element_points_offsets);
    free(mesh->element_points);
    free(mesh->elements_offsets);
    free(mesh->physical_types);
    free(mesh);
}
