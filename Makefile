CC := gcc

CFLAGS := -std=c17 \
          -Wall -Wextra -Wpedantic \
          -fsanitize=address,undefined \
          -g \
		  -lm \
          -Iinclude \
		  -lgmsh

SRC := $(wildcard src/*.c)
OBJ := $(patsubst src/%.c,build/obj/%.o,$(SRC))

TARGET := build/finite_elements.a

all: $(TARGET)

$(TARGET): $(OBJ)
	ar rcs $@ $^

build/obj/%.o: src/%.c
	mkdir -p build/obj
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -rf build

TEST_SRC := $(wildcard tests/*.c)
TEST_BIN := $(patsubst tests/%.c,build/tests/%,$(TEST_SRC))

tests: $(TEST_BIN)

build/tests/%: tests/%.c $(TARGET)
	mkdir -p build/tests
	$(CC) $(CFLAGS) $< $(TARGET) -o $@

test: tests
	for test in $(TEST_BIN); do \
		$$test; \
	done

HEADER := $(wildcard include/*.h)

lint: 
	clang-format -i $(SRC) $(TEST_SRC) $(HEADER)
