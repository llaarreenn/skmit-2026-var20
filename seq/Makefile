CXX = g++
CXXFLAGS = -O2 -std=c++11 -Wall -Wextra

solver_seq: solver_seq.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

.PHONY: clean
clean:
	rm -f solver_seq
