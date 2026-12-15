#include <omp.h>
#include <iostream>

int main() {
    int actual = 0;

    #pragma omp parallel
    {
        #pragma omp single
        actual = omp_get_num_threads();
    }

    std::cout << actual << '\n';
    return 0;
}
