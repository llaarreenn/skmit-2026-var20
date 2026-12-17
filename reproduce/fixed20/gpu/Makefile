ARCH ?= sm_60
HOST_COMP ?= mpicc

.PHONY: all clean
all: build/solver_cuda_$(ARCH) build/solver_original_$(ARCH)

build/%_$(ARCH): %.cu Makefile
	mkdir -p build
	nvcc -O2 -std=c++11 -arch=$(ARCH) -DOMPI_SKIP_MPICXX=1 -ccbin $(HOST_COMP) $< -o $@ -lstdc++ -lm

clean:
	rm -f build/solver_cuda_sm_35 build/solver_cuda_sm_60
	rm -f build/solver_original_sm_35 build/solver_original_sm_60
