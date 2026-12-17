#pragma once
#include <cstdio>
#include <cstdlib>

#ifdef __linux__
#include <sched.h>
#include <sstream>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Проверяем маски нитей после замера. Время проверки в total_seconds не входит.
void check_affinity(int rank) {
    const char* list = std::getenv("GOMP_CPU_AFFINITY");
    if (!list) return;
    std::istringstream input(list);
    std::vector<int> expected;
    int cpu;
    while (input >> cpu) expected.push_back(cpu);

    int errors = 0;
#ifdef _OPENMP
    #pragma omp parallel reduction(+:errors)
#endif
    {
#ifdef _OPENMP
        const int id = omp_get_thread_num(), count = omp_get_num_threads();
#else
        const int id = 0, count = 1;
#endif
        cpu_set_t mask;
        if (count != int(expected.size()) || sched_getaffinity(0, sizeof(mask), &mask) != 0 ||
            CPU_COUNT(&mask) != 1 || !CPU_ISSET(expected[id], &mask))
            ++errors;
    }
    std::fprintf(stderr, "rank=%d cpus=%s affinity=%s\n", rank, list, errors ? "FAIL" : "OK");
    if (errors) std::exit(3);
}
#else
void check_affinity(int) {}
#endif
