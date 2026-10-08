#include "../include/linear_algebra.h"
#include <assert.h>


//CSRMatrix *csr_from_coo(const COOList *coo_list);
COOList *coo_list_empty(size_t rows, size_t cols, size_t capacity) {

	COOList *coo_list = malloc(sizeof(COOList));

	coo_list->rows = rows;
	coo_list->cols = cols;
	coo_list->length = 0;
	coo_list->capacity = capacity;
	coo_list->coo_entries = malloc(sizeof(COOEntry)*capacity);

	return coo_list;

}
//void coo_push_back(COOList *coo_list, size_t row, size_t col, double data);
//void coo_free(COOList *coo_list);
