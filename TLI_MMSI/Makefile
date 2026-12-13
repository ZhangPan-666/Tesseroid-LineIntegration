CXX = mpiicpc
DIGITS ?= 10
SIMD := $(shell grep -qw avx2 /proc/cpuinfo && grep -qw fma /proc/cpuinfo && echo -march=core-avx2)
CXXFLAGS = -O2 -std=c++17 -fp-model strict -no-ftz $(SIMD) -DTLI_ENABLE_MPI -DTLI_MMSI_DIGITS=$(DIGITS)
PROGS := $(basename $(wildcard Work*.cpp))

.PHONY: all clean
all: $(PROGS)

$(PROGS): %: %.cpp $(wildcard *.h) Makefile
	$(CXX) $(CXXFLAGS) "$<" -o "$@" $(LDFLAGS)

clean:
	rm -f $(PROGS)
