CXX = g++
MPICXX = mpicxx
CXXFLAGS = -O2 -std=c++11 -Wall -Wextra
OMPFLAGS = -fopenmp
ARCH ?= sm_60
HOST_COMP ?= mpicc
BIN ?= build
NVCC = nvcc -O2 -std=c++11 -arch=$(ARCH) -DOMPI_SKIP_MPICXX=1 -ccbin $(HOST_COMP)

.PHONY: gpu cpu cpu_fast
gpu:
	mkdir -p $(BIN)
	$(NVCC) -DFIXED_STEPS=14 solver_cuda.cu -o $(BIN)/base_14_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFIXED_STEPS=14 -DFAST_BUILD solver_cuda.cu -o $(BIN)/fast_14_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFIXED_STEPS=20 solver_cuda.cu -o $(BIN)/base_20_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFIXED_STEPS=20 -DFAST_BUILD solver_cuda.cu -o $(BIN)/fast_20_$(ARCH) -lstdc++ -lm
	$(NVCC) solver_original.cu -o $(BIN)/base_conv_$(ARCH) -lstdc++ -lm
	$(NVCC) -DFAST_BUILD solver_original.cu -o $(BIN)/fast_conv_$(ARCH) -lstdc++ -lm

cpu:
	mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) solver_seq.cpp -o $(BIN)/solver_seq
	$(CXX) $(CXXFLAGS) solver_omp.cpp $(OMPFLAGS) -o $(BIN)/solver_omp
	$(MPICXX) $(CXXFLAGS) solver_mpi.cpp -o $(BIN)/solver_mpi
	$(MPICXX) $(CXXFLAGS) solver_hybrid.cpp $(OMPFLAGS) -o $(BIN)/solver_hybrid

cpu_fast:
	mkdir -p $(BIN)
	$(MPICXX) $(CXXFLAGS) solver_mpi_fast.cpp -o $(BIN)/solver_mpi_fast
	$(MPICXX) $(CXXFLAGS) solver_hybrid_fast.cpp $(OMPFLAGS) -o $(BIN)/solver_hybrid_fast
