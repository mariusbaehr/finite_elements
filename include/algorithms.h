#include <stdlib.h>

void swap(const void *element1, const void *element2,
          const size_t element_size);

void insertion_sort(const void *array, const size_t length,
                    const size_t element_size,
                    int (*comparator)(const void *, const void *));
void quick_sort(const void *array, const size_t length,
                const size_t element_size,
                int (*comparator)(const void *, const void *));
