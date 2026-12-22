CXX := clang++
CXXFLAGS := -Wall -Wextra -Wno-missing-field-initializers -std=c++20
OPTFLAGS := -O3 -flto=thin -ffast-math -fstrict-aliasing -fomit-frame-pointer \
             -funroll-loops -fvectorize -fslp-vectorize \
             -march=native -mtune=native \
             -fstrict-enums -fstrict-vtable-pointers \
             -fno-exceptions -fno-rtti \
             -ffp-contract=fast -fno-rounding-math \
             -mllvm -inline-threshold=1000 \
             -mllvm -enable-unroll-and-jam=true

SRC_DIR := src
INC_DIR := include
BIN := build/diffuser

RAYLIB_DIR := ./raylib/lib
LDFLAGS := -L$(RAYLIB_DIR) -Wl,-rpath,$(RAYLIB_DIR)
LDLIBS := -lraylib -lm

SRCS := $(wildcard $(SRC_DIR)/*.cpp)

all: $(BIN)

$(BIN): $(SRCS) $(INC_DIR)/solver.hpp
	@mkdir -p $(dir $(BIN))
	$(CXX) $(CXXFLAGS) $(OPTFLAGS) -I$(INC_DIR) $(SRCS) -o $@ $(LDFLAGS) $(LDLIBS)

test: build/solver-test
	./build/solver-test

build/solver-test: tests/solver.cpp src/solver.cpp $(INC_DIR)/solver.hpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -I$(INC_DIR) tests/solver.cpp src/solver.cpp -o $@ $(LDFLAGS) $(LDLIBS)

benchmark: build/solver-benchmark
	./build/solver-benchmark

build/solver-benchmark: tests/benchmark.cpp src/solver.cpp $(INC_DIR)/solver.hpp Makefile
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(OPTFLAGS) -I$(INC_DIR) tests/benchmark.cpp src/solver.cpp -o $@ $(LDFLAGS) $(LDLIBS)

clean:
	rm -f $(BIN) build/solver-test build/solver-benchmark

.PHONY: all clean test benchmark
