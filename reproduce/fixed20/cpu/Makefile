CXX = g++
MPICXX = mpicxx
CXXFLAGS = -O2 -std=c++11 -Wall -Wextra
OMPFLAGS = -fopenmp

.PHONY: all clean
all: solver_seq solver_omp solver_mpi solver_hybrid

solver_seq: solver_seq.cpp affinity.h
	$(CXX) $(CXXFLAGS) $< -o $@

solver_omp: solver_omp.cpp affinity.h
	$(CXX) $(CXXFLAGS) $< $(OMPFLAGS) -o $@

solver_mpi: solver_mpi.cpp affinity.h
	$(MPICXX) $(CXXFLAGS) $< -o $@

solver_hybrid: solver_hybrid.cpp affinity.h
	$(MPICXX) $(CXXFLAGS) $< $(OMPFLAGS) -o $@

clean:
	rm -f solver_seq solver_omp solver_mpi solver_hybrid
