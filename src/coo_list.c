#include "../include/linear_algebra.h"
#include <assert.h>

// CSRMatrix *csr_from_coo(const COOList *coo_list); //TODO: Summ elements with
// same coordinates
COOList *coo_list_empty(size_t rows, size_t cols, size_t capacity) {

    COOList *coo_list = malloc(sizeof(COOList));

    coo_list->rows = rows;
    coo_list->cols = cols;
    coo_list->length = 0;
    coo_list->capacity = capacity;
    coo_list->coo_entries = malloc(sizeof(COOEntry) * capacity);

    return coo_list;
}

void coo_push_back(COOList *coo_list, size_t row, size_t col, double data) {

    assert(row < coo_list->rows);
    assert(col < coo_list->cols);

    if (coo_list->length >= coo_list->capacity) {
        coo_list->capacity *= 2;
        coo_list->coo_entries = realloc(coo_list->coo_entries,
                                        sizeof(COOEntry) * coo_list->capacity);
    }

    coo_list->coo_entries[coo_list->length] =
        (COOEntry){.row = row, .col = col, .data = data};
    coo_list->length += 1;
}

void coo_free(COOList *coo_list) {
    free(coo_list->coo_entries);
    free(coo_list);
}
