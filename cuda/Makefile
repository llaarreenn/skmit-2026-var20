ARCH ?= sm_60
HOST_COMP ?= mpicc

solver_cuda_$(ARCH): solver_cuda_conv.cu build_fast.h detail.h Makefile
	nvcc -O2 -std=c++11 -arch=$(ARCH) -DOMPI_SKIP_MPICXX=1 -ccbin $(HOST_COMP) -DFAST_BUILD $< -o $@ -lstdc++ -lm

.PHONY: clean
clean:
	rm -f solver_cuda_sm_35 solver_cuda_sm_60
