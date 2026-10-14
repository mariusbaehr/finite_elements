#include "../include/algorithms.h"
#include <assert.h>

int main() {

    size_t array[10] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    size_t expected[10] = {0, 1, 3, 6, 10, 15, 21, 28, 36, 45};

    exclusive_scan(array, 10);

    for (size_t i = 0; i < 10; i++) {
        assert(array[i] == expected[i]);
    }

    return 0;
}
