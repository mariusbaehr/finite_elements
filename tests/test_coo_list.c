#include "../include/linear_algebra.h"
#include <assert.h>

int main() {

    COOList *A_list = coo_list_empty(4, 4, 1);

    for (size_t i = 0; i < 4; i++) {
        coo_push_back(A_list, i, 3 - i, i);
    }
    coo_push_back(A_list, 1, 3, 3);
    coo_push_back(A_list, 1, 3, 3);
    coo_push_back(A_list, 1, 3, 7);
    coo_push_back(A_list, 3, 1, -31);
    coo_push_back(A_list, 3, 1, 62);

    CSRMatrix *A = csr_from_coo(A_list);
    coo_free(A_list);

    double expected_data[5] = {1, 13, 2, 3, 31};
    size_t expected_col_index[5] = {2, 3, 1, 0, 1};
    for (size_t i = 0; i < 5; i++) {
        assert(expected_data[i] == A->data[i]);
        assert(expected_col_index[i] == A->col_index[i]);
    }

    size_t expected_row_prefix[5] = {0, 0, 2, 3, 5};
    for (size_t i = 0; i < 5; i++) {
        assert(expected_row_prefix[i] == A->row_prefix[i]);
    }

    csr_free(A);

    return 0;
}
