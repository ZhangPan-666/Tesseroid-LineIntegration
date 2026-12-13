SHELL := /bin/bash

CXX = mpiicpc
STD = -std=c++17
OPT = -O2 -m64
FPFLAGS = -fp-model precise
CPPFLAGS = -I.
CXXFLAGS = $(OPT) $(STD) $(FPFLAGS) $(CPPFLAGS)

PROGS = \
  Work1_GravityEstimateMPI \
  Work1_MagneticEstimateMPI

HEADERS = \
  _TLI_forward_file.h \
  _TLI_estimate.h \
  _TLI_near_field.h \
  _TLI_gauss_legendre.h \
  _TLI_precision.h \
  _TLI_integralkernel.h \
  _integral.h

.PHONY: all clean

all: $(PROGS)

Work1_GravityEstimateMPI: Work1_GravityEstimateMPI.cpp $(HEADERS) Makefile
	$(CXX) $(CXXFLAGS) "$<" -o "$@" $(LDFLAGS)

Work1_MagneticEstimateMPI: Work1_MagneticEstimateMPI.cpp $(HEADERS) Makefile
	$(CXX) $(CXXFLAGS) "$<" -o "$@" $(LDFLAGS)

clean:
	rm -f $(PROGS)
	rm -f *.o *.obj *.pdb *.dwf *.exe
