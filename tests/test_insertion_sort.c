#include "../include/algorithms.h"
#include <assert.h>
#include <stdlib.h>
#include <string.h>

int compare_int(const void *element1, const void *element2) {

    int int1 = *(int *)element1;
    int int2 = *(int *)element2;

    if (int1 < int2) {
        return -1;
    } else if (int1 == int2) {
        return 0;
    } else {
        return 1;
    }
}

int main() {

    size_t length = 1000;

    int *array = malloc(length * sizeof(int));
    for (size_t i = 0; i < length; i++) {
        array[i] = rand() % 999;
    }

    int *array_expected = malloc(length * sizeof(int));
    memcpy(array_expected, array, sizeof(int) * length);
    qsort(array_expected, length, sizeof(int), compare_int);

    insertion_sort(array, length, sizeof(int), compare_int);

    for (size_t i = 0; i < length; i++) {
        assert(array[i] == array_expected[i]);
    }

    free(array);
    free(array_expected);

    return 0;
}
