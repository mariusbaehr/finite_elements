#include "../include/algorithms.h"

void exclusive_scan(size_t *array, size_t length) {

    size_t exclusive_sum = 0;

    for (size_t i = 0; i < length; i++) {

        size_t tmp = array[i];
        array[i] = exclusive_sum;
        exclusive_sum += tmp;
    }
}
