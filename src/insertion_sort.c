#include "../include/algorithms.h"
#include <stdlib.h>
#include <string.h>

void insertion_sort(const void *array, const size_t length,
                    const size_t element_size,
                    int (*comparator)(const void *, const void *)) {

    if (length <= 1) {
        return;
    }

    for (size_t i = 1; i < length; i++) {
        // Invariant a[0] <= ... <= a[i-1]
        char next_to_sort[element_size];
        memcpy(next_to_sort, (char *)array + i * element_size, element_size);

        size_t j = i;
        while (j > 0 && comparator((char *)array + (j - 1) * element_size,
                                   next_to_sort) > 0) {

            memcpy((char *)array + j * element_size,
                   (char *)array + (j - 1) * element_size, element_size);
            j--;
        }
        memcpy((char *)array + j * element_size, next_to_sort, element_size);
    }
}
