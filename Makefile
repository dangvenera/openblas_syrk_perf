CC ?= gcc
CFLAGS ?= -std=c99 -O2 -Wall -Wextra
OPENBLAS_PREFIX ?= $(HOME)/openblas
OPENBLAS_INC ?= $(OPENBLAS_PREFIX)/include
OPENBLAS_LIB ?= $(OPENBLAS_PREFIX)/lib
BUILD_DIR ?= build

INCLUDES = -Iinclude -I$(OPENBLAS_INC)
LIBS = -L$(OPENBLAS_LIB) -lopenblas -lm

.PHONY: all test perf clean

all: $(BUILD_DIR)/test_syrk_correctness $(BUILD_DIR)/perf_syrk

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/my_syrk.o: src/my_syrk.c include/my_syrk.h | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c src/my_syrk.c -o $@

$(BUILD_DIR)/test_syrk_correctness: tests/test_syrk_correctness.c $(BUILD_DIR)/my_syrk.o | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) tests/test_syrk_correctness.c $(BUILD_DIR)/my_syrk.o $(LIBS) -o $@

$(BUILD_DIR)/perf_syrk: tests/perf_syrk.c $(BUILD_DIR)/my_syrk.o | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) tests/perf_syrk.c $(BUILD_DIR)/my_syrk.o $(LIBS) -o $@

test: $(BUILD_DIR)/test_syrk_correctness
	LD_LIBRARY_PATH=$(OPENBLAS_LIB):$$LD_LIBRARY_PATH $(BUILD_DIR)/test_syrk_correctness | tee $(BUILD_DIR)/functional_test_result.txt

perf: $(BUILD_DIR)/perf_syrk
	OPENBLAS_PREFIX=$(OPENBLAS_PREFIX) OPENBLAS_LIB=$(OPENBLAS_LIB) BUILD_DIR=$(BUILD_DIR) bash scripts/run_perf.sh

clean:
	rm -rf $(BUILD_DIR)
