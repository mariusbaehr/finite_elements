#include "../include/algorithms.h"
#include <stdlib.h>

size_t base_case_length = 128; // TODO Test value

void quick_sort(const void *array, const size_t length,
                const size_t element_size,
                int (*comparator)(const void *, const void *)) {

    if (length <= base_case_length) {
        insertion_sort(array, length, element_size, comparator);
        return;
    }

    char *pivot = (char *)array + element_size * (rand() % length);
    swap(pivot, array, element_size); // Swap pivot with first element
    pivot = (char *)array;

    char *left = (char *)array + 1 * element_size;
    char *right = (char *)array + (length - 1) * element_size;

    while (left <= right) {
        if (0 >= comparator(left, pivot)) {
            left += element_size;
            continue;
        }

        if (0 < comparator(right, pivot)) {
            right -= element_size;
            continue;
        }

        if (left < right) {
            swap(left, right, element_size);
            left += element_size;
            right -= element_size;
        }
    }

    swap(pivot, right,
         element_size); // Swap the first element (which is the pivot) with
                        // right, to leave it out of the recursion and guarantee
                        // determination

    // Notice that after the while loop left == right + 1
    size_t left_length = left - (char *)array - 1 * element_size;
    left_length /= element_size;
    size_t right_length = (char *)array + length * element_size - left;
    right_length /= element_size;

    quick_sort(array, left_length, element_size, comparator);
    quick_sort(left, right_length, element_size, comparator);
}
