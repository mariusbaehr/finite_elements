#include <stdlib.h>

void swap(void *element1, void *element2, size_t element_size);
void insertion_sort(void *array, size_t element_size, size_t length, int (*comparator) (const void*, const void*));
void quick_sort(void *array, size_t element_size, size_t length, int (*comparator) (const void*, const void*));

