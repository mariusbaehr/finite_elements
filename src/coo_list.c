#include "../include/algorithms.h"
#include "../include/linear_algebra.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>

int compare_row_then_col(const void *element1, const void *element2) {

    COOEntry *coo_entry1 = (COOEntry *)element1;
    COOEntry *coo_entry2 = (COOEntry *)element2;

    if (coo_entry1->row < coo_entry2->row) {
        return -1;
    } else if (coo_entry1->row > coo_entry2->row) {
        return 1;
    }

    if (coo_entry1->col < coo_entry2->col) {
        return -1;
    } else if (coo_entry1->col > coo_entry2->col) {
        return 1;
    }

    return 0;
}

void sum_duplicates(COOList *coo_list) {

    size_t written = 1;
    for (size_t i = 1; i < coo_list->length; i++) {

        COOEntry *last_written = &coo_list->coo_entries[written - 1];
        if (coo_list->coo_entries[i].col == last_written->col &&
            coo_list->coo_entries[i].row == last_written->row) {
            last_written->data += coo_list->coo_entries[i].data;
        } else {
            coo_list->coo_entries[written] = coo_list->coo_entries[i];
            written++;
        }
    }

    coo_list->length = written;
}

void remove_zeros(COOList *coo_list) {

    size_t written = 0;
    for (size_t i = 0; i < coo_list->length; i++) {
        if (fabs(coo_list->coo_entries[i].data) < 1E-16) {
            continue;
        }

        coo_list->coo_entries[written++] = coo_list->coo_entries[i];
    }
    coo_list->length = written;
}

CSRMatrix *csr_from_coo(COOList *coo_list) {
    // TODO remove zero entries

    quick_sort(coo_list->coo_entries, coo_list->length, sizeof(COOEntry),
               compare_row_then_col);

    sum_duplicates(coo_list);
    remove_zeros(coo_list);

    CSRMatrix *csr_matrix = malloc(sizeof(CSRMatrix));
    csr_matrix->rows = coo_list->rows;
    csr_matrix->cols = coo_list->cols;
    csr_matrix->data_count = coo_list->length;
    csr_matrix->data = malloc(csr_matrix->data_count * sizeof(double));
    csr_matrix->col_index = malloc(csr_matrix->data_count * sizeof(size_t));
    csr_matrix->row_prefix = calloc(csr_matrix->rows + 1, sizeof(size_t));

    for (size_t i = 0; i < coo_list->length; i++) {
        csr_matrix->data[i] = coo_list->coo_entries[i].data;
        csr_matrix->col_index[i] = coo_list->coo_entries[i].col;
        csr_matrix->row_prefix[coo_list->coo_entries[i].row]++;
    }

    exclusive_scan(csr_matrix->row_prefix, csr_matrix->rows + 1);

    return csr_matrix;
}

COOList *coo_list_empty(size_t rows, size_t cols, size_t capacity) {

    assert(capacity > 0);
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
                                        coo_list->capacity * sizeof(COOEntry));
    }

    coo_list->coo_entries[coo_list->length] =
        (COOEntry){.row = row, .col = col, .data = data};
    coo_list->length++;
}

void coo_free(COOList *coo_list) {
    free(coo_list->coo_entries);
    free(coo_list);
}
