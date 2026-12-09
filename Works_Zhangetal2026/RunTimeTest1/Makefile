PROFILE ?= intel

ifeq ($(PROFILE),intel)
MPICXX := mpiicpc
FPFLAGS := -fp-model strict -no-ftz
else ifeq ($(PROFILE),intel-llvm)
MPICXX := mpiicpx
FPFLAGS := -fp-model=precise -ffp-contract=off
else ifeq ($(PROFILE),gnu)
MPICXX := mpicxx
FPFLAGS := -fno-fast-math -ffp-contract=off
else
$(error PROFILE must be intel, intel-llvm or gnu)
endif

FLAGS := -O2 -std=c++17 $(FPFLAGS)
BIN := Results_RT1/.bin
DRIVERS := Test_RuntimeTest
HEADERS := _TLI_estimate.h _TLI_gauss_legendre.h _TLI_integralkernel.h _TLI_near_field.h _TLI_precision.h _integral.h _mpi_progress.h

.PHONY: all compiler
all: $(addprefix $(BIN)/,$(DRIVERS)) $(BIN)/validate_output

compiler:
	$(MPICXX) --version

$(BIN):
	mkdir -p "$@"

$(addprefix $(BIN)/,$(DRIVERS)): $(BIN)/%: %.cpp $(HEADERS) Makefile | $(BIN)
	$(MPICXX) $(FLAGS) "$<" -o "$@"

$(BIN)/validate_output: validate_output.cpp Makefile | $(BIN)
	$(MPICXX) $(FLAGS) "$<" -o "$@"
