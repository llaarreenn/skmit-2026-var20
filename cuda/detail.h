#pragma once
#include <chrono>
#include <cstdio>

// Таймеры на хосте. Вызовы вне PCG выполняются по одному разу на процесс.
namespace p8 {
using Clock = std::chrono::steady_clock;
Clock::time_point start;
double init, world_query, cart, cart_query, split, local_query, gather, local_free;
double build, barrier, check, final_reduce, reduce, comm_free, finalize;

void begin() {
    start = Clock::now();
}

double elapsed() {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

// После MPI_Finalize и полного замера. Дополнительных обменов не требуется.
// Порядок полей подписан в stats.awk. halo и allreduce измерены в самом PCG.
void print(int rank, double halo, double allreduce) {
    std::printf("p8 %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g"
                " %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                rank, init, world_query, cart, cart_query, split, local_query,
                gather, local_free, barrier, halo, allreduce, final_reduce,
                reduce, comm_free, finalize, build, check);
}
}
