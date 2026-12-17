ARCH ?= sm_60
HOST_COMP ?= mpicc
BIN ?= build
CXXFLAGS = -O2 -std=c++11 -Wall -Wextra
NVCC = nvcc -O2 -std=c++11 -arch=$(ARCH) -DOMPI_SKIP_MPICXX=1 -ccbin $(HOST_COMP)

.PHONY: gpu cpu
gpu:
	mkdir -p $(BIN)
	$(NVCC) -DFAST_BUILD -DFIXED_STEPS=14 solver_cuda.cu -o $(BIN)/cuda_fast_14_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFIXED_STEPS=14 solver_cuda.cu -o $(BIN)/cuda_base_14_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFAST_BUILD -DFIXED_STEPS=20 solver_cuda.cu -o $(BIN)/cuda_fast_20_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFIXED_STEPS=20 solver_cuda.cu -o $(BIN)/cuda_base_20_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFAST_BUILD solver_cuda_conv.cu -o $(BIN)/cuda_fast_conv_$(ARCH) -lstdc++ -lm
	$(NVCC) solver_cuda_conv.cu -o $(BIN)/cuda_base_conv_$(ARCH) -lstdc++ -lm

cpu:
	mkdir -p $(BIN)
	set -ex; for mode in mpi hybrid; do \
	    omp=""; if [ "$$mode" = hybrid ]; then omp=-fopenmp; fi; \
	    for v in fast base; do \
	        flag=""; if [ "$$v" = fast ]; then flag=-DFAST_BUILD; fi; \
	        for k in 14 20; do \
	            mpicxx $(CXXFLAGS) $$omp $$flag -DFIXED_STEPS=$$k solver_$$mode.cpp -o $(BIN)/$${mode}_$${v}_$$k; \
	        done; \
	        mpicxx $(CXXFLAGS) $$omp $$flag solver_$${mode}_conv.cpp -o $(BIN)/$${mode}_$${v}_conv; \
	    done; \
	done
