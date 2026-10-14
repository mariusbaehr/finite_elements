#include <stdlib.h>
#include <string.h>

void swap(void *element1, void *element2,
          size_t element_size) {

    char temp[element_size];
    memcpy(temp, element1, element_size);
    memcpy(element1, element2, element_size);
    memcpy(element2, temp, element_size);
}
