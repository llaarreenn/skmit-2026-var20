ARCH ?= sm_60
HOST_COMP ?= mpicc

build/solver_cuda_$(ARCH): solver_cuda.cu Makefile
	mkdir -p build
	nvcc -O2 -std=c++11 -arch=$(ARCH) -DOMPI_SKIP_MPICXX=1 -ccbin $(HOST_COMP) $< -o $@ -lstdc++ -lm

.PHONY: clean
clean:
	rm -f build/solver_cuda_sm_35 build/solver_cuda_sm_60
