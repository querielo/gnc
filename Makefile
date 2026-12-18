CXX ?= g++
SIMD ?= 1
SIMD_FLAGS := $(if $(filter 1,$(SIMD)),-DGNC_ENABLE_SIMD=1,)
CXXFLAGS ?= -O3 -march=native -std=c++20 -Wall -Wextra -Wno-unused-function $(SIMD_FLAGS)
LDLIBS ?= -lzstd -lz -pthread

SOURCE := src/gnc.cpp $(wildcard src/*.inc)
TESTS := gnc carrier_sketch zero_decode pack stream anchor_projection referee_adversarial \
         attack_oracle strengthening_oracle biological_contract
SANFLAGS := -O1 -g -std=c++20 -Wall -Wextra -Wno-unused-function -fsanitize=address,undefined -fno-omit-frame-pointer

all: gnc libgnc.so

gnc: $(SOURCE)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

libgnc.so: $(SOURCE)
	$(CXX) $(CXXFLAGS) -fPIC -shared -DGNC_BUILD_LIB $< -o $@ $(LDFLAGS) $(LDLIBS)

test-range: tests/test_range_bound.cpp $(SOURCE)
	$(CXX) -O0 -std=c++20 $< -o gnc_range_test $(LDFLAGS) $(LDLIBS)
	./gnc_range_test
	$(RM) gnc_range_test

test: gnc libgnc.so test-python
test-python: gnc libgnc.so
	python3 -B tests/test_integration.py --bin ./gnc --lib "$(abspath libgnc.so)"
	python3 -B tests/test_mixer_quantization.py
	python3 -B tests/test_pygnc.py --lib "$(abspath libgnc.so)"

test-san: export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
test-san: export UBSAN_OPTIONS := print_stacktrace=1:halt_on_error=1
test-san: TESTS += integration
test-san: gnc_san
gnc_san: $(SOURCE)
	$(CXX) $(SANFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

test test-san:
	set -e; for t in $(TESTS); do python3 -B tests/test_$$t.py --bin ./$<; done
	python3 -B tests/test_exhaustive.py --bin ./$< --fuzz-trials $(if $(filter test-san,$@),20,30)

clean:
	$(RM) gnc libgnc.so gnc_san gnc_range_test

.PHONY: all test test-python test-range test-san clean
