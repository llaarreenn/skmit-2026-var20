MPICXX ?= mpicxx
CXXFLAGS ?= -O2

solver_mpi: solver_mpi.cpp
	$(MPICXX) -std=c++11 $(CXXFLAGS) $< -o $@

.PHONY: clean
clean:
	rm -f solver_mpi
