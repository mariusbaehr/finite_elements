#ifndef ALGORITHMS_H
#define ALGORITHMS_H

#include <stdlib.h>

void swap(void *element1, void *element2, size_t element_size);

void insertion_sort(void *array, size_t length, size_t element_size,
                    int (*comparator)(const void *, const void *));
void quick_sort(void *array, size_t length, size_t element_size,
                int (*comparator)(const void *, const void *));

void exclusive_scan(size_t *array, size_t length);

#endif
