CXX = g++
CXXFLAGS = -O2 -std=c++11 -Wall -Wextra

.PHONY: all clean
all: solver_omp omp_thread_probe

solver_omp: solver_omp.cpp
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

omp_thread_probe: omp_thread_probe.cpp
	$(CXX) -O2 -std=c++11 -fopenmp $< -o $@

clean:
	rm -f solver_omp omp_thread_probe
