MPICXX ?= mpicxx
CXXFLAGS ?= -O2 -Wall -Wextra
OMPFLAGS ?= -fopenmp

solver_hybrid: solver_hybrid.cpp
	$(MPICXX) -std=c++11 $(CXXFLAGS) $< $(OMPFLAGS) -o $@

.PHONY: clean
clean:
	rm -f solver_hybrid
