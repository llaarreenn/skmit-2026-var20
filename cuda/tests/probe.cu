#include <mpi.h>
#include <cuda_runtime.h>
#include <cstdio>

#define CUDA_CHECK(call) do { \
    cudaError_t e = (call); \
    if (e != cudaSuccess) { \
        fprintf(stderr, "%s: %s\n", #call, cudaGetErrorString(e)); \
        MPI_Abort(MPI_COMM_WORLD, 1); \
    } \
} while (0)

__global__ void test(double *out, double value) {
    for (int d = 16; d > 0; d /= 2)
        value += __shfl_down_sync(0xffffffffu, value, d);
    if (threadIdx.x == 0)
        *out = value;
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    int rank, size, local_rank, count;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    MPI_Comm local;
    MPI_Comm_split_type(MPI_COMM_WORLD,
        MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local);
    MPI_Comm_rank(local, &local_rank);

    CUDA_CHECK(cudaGetDeviceCount(&count));
    if (count == 0 || (count > 1 && local_rank >= count))
        MPI_Abort(MPI_COMM_WORLD, 2);

    int dev = count == 1 ? 0 : local_rank;
    CUDA_CHECK(cudaSetDevice(dev));

    cudaDeviceProp prop;
    CUDA_CHECK(cudaGetDeviceProperties(&prop, dev));

    char bus[32];
    CUDA_CHECK(cudaDeviceGetPCIBusId(bus, sizeof(bus), dev));

    double *d_out, value, sum;
    CUDA_CHECK(cudaMalloc((void**)&d_out, sizeof(double)));

    test<<<1,32>>>(d_out, rank + 1.0);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaMemcpy(&value, d_out,
        sizeof(double), cudaMemcpyDeviceToHost));

    size_t free_mem, total_mem;
    CUDA_CHECK(cudaMemGetInfo(&free_mem, &total_mem));

    printf("rank=%d local_rank=%d visible=%d GPU=%d "
           "PCI=%s model=%s CC=%d.%d free=%.2f GiB "
           "total=%.2f GiB result=%.1f\n",
           rank, local_rank, count, dev, bus, prop.name,
           prop.major, prop.minor,
           free_mem/1073741824.0,
           total_mem/1073741824.0, value);

    MPI_Allreduce(&value, &sum, 1, MPI_DOUBLE,
                  MPI_SUM, MPI_COMM_WORLD);

    double expected = 16.0 * size * (size + 1);
    if (rank == 0)
        printf("MPI sum=%.1f expected=%.1f %s\n",
               sum, expected,
               sum == expected ? "PASS" : "FAIL");

    CUDA_CHECK(cudaFree(d_out));
    MPI_Comm_free(&local);
    MPI_Finalize();
    return sum == expected ? 0 : 1;
}
