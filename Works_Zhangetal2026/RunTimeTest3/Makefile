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
BIN := Results_RT3/.bin
DRIVERS := Work1_MagnetizationShellIntegrationMPI Work2_MagnetizationShellIntegrationVectorMPI
HEADERS := _TLI_estimate.h _TLI_integralkernel.h _integral.h _integral2.h _sphinterp.h _tesseroid_MSI.h _tesseroid_surfacekernel.h _mpi_progress.h

.PHONY: all compiler
all: $(addprefix $(BIN)/,$(DRIVERS)) $(BIN)/validate_output

compiler:
	$(MPICXX) --version

$(BIN):
	mkdir -p "$@"

$(addprefix $(BIN)/,$(DRIVERS)): $(BIN)/%: %.cpp $(HEADERS) Makefile | $(BIN)
	$(MPICXX) $(FLAGS) -DTLI_ENABLE_MPI "$<" -o "$@"

$(BIN)/validate_output: validate_output.cpp Makefile | $(BIN)
	$(MPICXX) $(FLAGS) "$<" -o "$@"
