// Задание 1. Ларионов Никита Сергеевич, группа 614, вариант 20. MPI + CUDA.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <utility>
#include <vector>

#include <mpi.h>
#include "detail.h"
#include <cuda_runtime.h>

using Field = std::vector<double>;

const double x_min = -1.1, x_max = 1.1, y_min = -0.1, y_max = 1.2;
const double x_join = 1.0 / std::sqrt(5.0);
const double delta = 1e-9;
const int fixed_steps = FIXED_STEPS;  // Считаем только принятые шаги PCG.

// Каждый процесс суммирует только время внутри вызовов MPI в цикле PCG.
double mpi_halo_seconds = 0;
double mpi_allreduce_seconds = 0;

struct Grid {
    int M, N, width, node_count, unknowns;
    double hx, hy, cell_area, cx, cy, penalty;
};

struct Block {
    MPI_Comm comm;
    int x_offset, y_offset, nx, ny, width, node_count;
    int left, right, bottom, top;
};

struct Result {
    int iterations, attempts, restarts;
    double step_norm;
};

Grid make_grid(int M, int N) {
    const int width = M + 1;
    const double hx = (x_max - x_min) / M, hy = (y_max - y_min) / N;
    const double h = std::max(hx, hy);
    const double epsilon = h * h;
    return {M, N, width, width * (N + 1), (M - 1) * (N - 1),
            hx, hy, hx * hy, 1.0 / (hx * hx), 1.0 / (hy * hy),
            1.0 / (epsilon * epsilon)};
}

int block_begin(int intervals, int parts, int part) {
    const int short_parts = parts - intervals % parts;
    return part * (intervals / parts) + std::max(0, part - short_parts);
}

bool make_block(const Grid& g, int rank, int processes, Block& b) {
    int dims[2] = {0, 0};
    for (int px = 1; px < g.M && px <= processes; ++px) {
        if (processes % px != 0) continue;
        const int py = processes / px;
        if (py >= g.N) continue;
        // В геометрическом домене считаются обе граничные линии.
        const int min_x = g.M / px + 1, min_y = g.N / py + 1;
        const int max_x = min_x + (g.M % px != 0), max_y = min_y + (g.N % py != 0);
        if (max_x > 2 * min_y || max_y > 2 * min_x) continue;
        dims[0] = px;
        dims[1] = py;
        break;
    }
    if (dims[0] == 0) return false;
    const int periods[2] = {0, 0};
    p8::begin();
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, 0, &b.comm);
    p8::cart = p8::elapsed();
    int coords[2];
    p8::begin();
    MPI_Cart_coords(b.comm, rank, 2, coords);
    MPI_Cart_shift(b.comm, 0, 1, &b.left, &b.right);
    MPI_Cart_shift(b.comm, 1, 1, &b.bottom, &b.top);
    p8::cart_query = p8::elapsed();

    b.x_offset = block_begin(g.M, dims[0], coords[0]);
    b.y_offset = block_begin(g.N, dims[1], coords[1]);
    // Общая линия принадлежит блоку слева или снизу. Внешняя рамка исключена.
    b.nx = std::min(block_begin(g.M, dims[0], coords[0] + 1), g.M - 1) - b.x_offset;
    b.ny = std::min(block_begin(g.N, dims[1], coords[1] + 1), g.N - 1) - b.y_offset;
    b.width = b.nx + 2;
    b.node_count = b.width * (b.ny + 2);
    return true;
}

double boundary_height(double x) {
    if (std::abs(x) < x_join) return 2.0 - std::sqrt(1.0 - x * x);
    return 2.0 - 2.0 * std::abs(x);
}

// Площадь под отрезком внутри прямоугольной полосы.
double area_under_line(double width, double y1, double y2, double bottom, double top) {
    const double y_low = std::min(y1, y2), y_high = std::max(y1, y2);
    const double height = top - bottom;
    if (y_high <= bottom) return 0.0;
    if (y_low >= top) return width * height;
    if (y_low == y_high) return width * (y_low - bottom);

    // При необходимости отражаем полосу, чтобы отрезок шёл вверх.
    const double rise = y_high - y_low;
    const double x_begin = std::max(0.0, width * (bottom - y_low) / rise);
    const double x_end = std::min(width, width * (top - y_low) / rise);
    const double h_begin = std::max(0.0, y_low - bottom);
    const double h_end = std::min(y_high, top) - bottom;
    const double trapezoid = (x_end - x_begin) * (h_begin + h_end) / 2;
    const double rectangle = (width - x_end) * height;
    return trapezoid + rectangle;
}

// Доля ячейки вне области. В средней полосе дугу заменяет одна хорда.
double outside_fraction(double left, double right, double bottom, double top) {
    if (right <= -1.0 || left >= 1.0 || top <= 0.0) return 1.0;
    const double cut_bottom = std::max(0.0, bottom);
    const double height = top - bottom;
    const double x_limits[] = {-1.0, -x_join, x_join, 1.0};
    const double outside_width = std::max(0.0, -1.0 - left) + std::max(0.0, right - 1.0);
    double inside_area = 0.0, outside_area = outside_width * height;
    for (int s = 0; s < 3; ++s) {
        const double strip_left = std::max(left, x_limits[s]);
        const double strip_right = std::min(right, x_limits[s + 1]);
        if (strip_left >= strip_right) continue;
        const double width = strip_right - strip_left;
        const double y1 = boundary_height(strip_left), y2 = boundary_height(strip_right);
        const double strip_inside = area_under_line(width, y1, y2, cut_bottom, top);
        inside_area += strip_inside;
        const double strip_area = width * height;
        if (strip_inside < strip_area) outside_area += strip_area - strip_inside;
    }
    return outside_area / (inside_area + outside_area);
}

#ifdef FAST_BUILD
#include "build_fast.h"
#else
void build_system(const Grid& g, const Block& b,
                  Field& q, Field& rhs) {
    for (int lj = 1; lj <= b.ny; ++lj) {
        const int j = b.y_offset + lj;
        const double y = y_min + j * g.hy;
        for (int li = 1; li <= b.nx; ++li) {
            const int i = b.x_offset + li;
            const double x = x_min + i * g.hx;
            const int k = lj * b.width + li;
            const double outside = outside_fraction(x - g.hx / 2, x + g.hx / 2,
                                                    y - g.hy / 2, y + g.hy / 2);
            q[k] = outside * g.penalty;
            rhs[k] = (1.0 - outside) + q[k] * std::sin(x + y);
            // Значения на внешней рамке переносим в правую часть.
            if (i == 1) rhs[k] += g.cx * std::sin(x_min + y);
            if (i == g.M - 1) rhs[k] += g.cx * std::sin(x_max + y);
            if (j == 1) rhs[k] += g.cy * std::sin(x + y_min);
            if (j == g.N - 1) rhs[k] += g.cy * std::sin(x + y_max);
        }
    }
}
#endif

double diagonal(const Grid& g, double q) {
    return 2 * g.cx + 2 * g.cy + q;
}

double A_at_node(const Grid& g, double q, const Field& u, int k, int width) {
    return diagonal(g, q) * u[k]
           - g.cx * (u[k - 1] + u[k + 1])
           - g.cy * (u[k - width] + u[k + width]);
}

void check_cuda(cudaError_t error, const char* operation) {
    if (error == cudaSuccess) return;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "rank=%d %s: %s\n", rank, operation, cudaGetErrorString(error));
    MPI_Abort(MPI_COMM_WORLD, 1);
}

void exchange_column(const Block& b, double* u, Field& column,
                     int from, int to, int dest, int source) {
    const size_t pitch = b.width * sizeof(double);
    // В каждой строке берём один элемент, на CPU столбец лежит подряд.
    if (dest != MPI_PROC_NULL)
        check_cuda(cudaMemcpy2D(column.data(), sizeof(double), u + b.width + from, pitch,
                                sizeof(double), b.ny, cudaMemcpyDeviceToHost), "read column");
    const double start = MPI_Wtime();
    MPI_Sendrecv_replace(column.data(), b.ny, MPI_DOUBLE, dest, 0, source, 0,
                         b.comm, MPI_STATUS_IGNORE);
    mpi_halo_seconds += MPI_Wtime() - start;
    if (source != MPI_PROC_NULL)
        check_cuda(cudaMemcpy2D(u + b.width + to, pitch, column.data(), sizeof(double),
                                sizeof(double), b.ny, cudaMemcpyHostToDevice), "write column");
}

void exchange_row(const Block& b, double* u, Field& send, Field& recv,
                  int from, int to, int dest, int source, int tag) {
    const size_t bytes = b.nx * sizeof(double);
    if (dest != MPI_PROC_NULL)
        check_cuda(cudaMemcpy(send.data(), u + from * b.width + 1, bytes,
                              cudaMemcpyDeviceToHost), "read row");
    const double start = MPI_Wtime();
    MPI_Sendrecv(send.data(), b.nx, MPI_DOUBLE, dest, tag,
                 recv.data(), b.nx, MPI_DOUBLE, source, tag, b.comm, MPI_STATUS_IGNORE);
    mpi_halo_seconds += MPI_Wtime() - start;
    if (source != MPI_PROC_NULL)
        check_cuda(cudaMemcpy(u + to * b.width + 1, recv.data(), bytes,
                              cudaMemcpyHostToDevice), "write row");
}

void exchange_edges(const Block& b, double* u, Field& send, Field& recv) {
    if (b.left != MPI_PROC_NULL || b.right != MPI_PROC_NULL) {
        exchange_column(b, u, send, 1, b.nx + 1, b.left, b.right);
        exchange_column(b, u, send, b.nx, 0, b.right, b.left);
    }
    if (b.bottom != MPI_PROC_NULL || b.top != MPI_PROC_NULL) {
        exchange_row(b, u, send, recv, 1, b.ny + 1, b.bottom, b.top, 2);
        exchange_row(b, u, send, recv, b.ny, 0, b.top, b.bottom, 3);
    }
}

void select_gpu(int rank) {
    MPI_Comm local;
    p8::begin();
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local);
    p8::split = p8::elapsed();
    int local_rank, local_size, count;
    p8::begin();
    MPI_Comm_rank(local, &local_rank);
    MPI_Comm_size(local, &local_size);
    p8::local_query = p8::elapsed();
    check_cuda(cudaGetDeviceCount(&count), "cudaGetDeviceCount");

    // Если процесс видит только свою GPU, она имеет локальный номер 0.
    const int device = count == 1 ? 0 : local_rank;
    if (device >= count) {
        std::fprintf(stderr, "rank=%d local_rank=%d visible GPUs=%d\n", rank, local_rank, count);
        MPI_Abort(MPI_COMM_WORLD, 2);
    }
    check_cuda(cudaSetDevice(device), "cudaSetDevice");

    // Номера видимых GPU могут отличаться у процессов одного узла.
    char bus[32] = {};
    check_cuda(cudaDeviceGetPCIBusId(bus, sizeof(bus), device), "cudaDeviceGetPCIBusId");
    std::vector<char> buses(local_size * sizeof(bus));
    p8::begin();
    MPI_Allgather(bus, sizeof(bus), MPI_CHAR, buses.data(), sizeof(bus), MPI_CHAR, local);
    p8::gather = p8::elapsed();
    for (int i = 0; i < local_size; ++i) {
        if (i != local_rank && std::strcmp(bus, buses.data() + i * sizeof(bus)) == 0) {
            std::fprintf(stderr, "Local ranks %d and %d share GPU %s\n", local_rank, i, bus);
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }
    std::printf("rank=%d local_rank=%d visible=%d GPU=%d PCI=%s\n",
                rank, local_rank, count, device, bus);
    p8::begin();
    MPI_Comm_free(&local);
    p8::local_free = p8::elapsed();
}

__device__ double device_A(double cx, double cy, double q, const double* u, int k, int width) {
    return (2 * cx + 2 * cy + q) * u[k]
           - cx * (u[k - 1] + u[k + 1])
           - cy * (u[k - width] + u[k + width]);
}

__global__ void apply_A(int nx, int ny, double cx, double cy,
                        const double* q, const double* p, double* ap) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int width = nx + 2;
    const int k = j * width + i;
    ap[k] = device_A(cx, cy, q[k], p, k, width);
}

__global__ void restore_residual(int nx, int ny, double cx, double cy, const double* q,
                                 const double* rhs, const double* w, double* r) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int k = j * (nx + 2) + i;
    r[k] = rhs[k] - device_A(cx, cy, q[k], w, k, nx + 2);
}

__global__ void precondition(int nx, int ny, double cx, double cy,
                             const double* q, const double* r, double* z) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int k = j * (nx + 2) + i;
    z[k] = r[k] / (2 * cx + 2 * cy + q[k]);
}

__global__ void update_direction(int nx, int ny, const double* z, double beta, double* p) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int k = j * (nx + 2) + i;
    p[k] = beta == 0 ? z[k] : z[k] + beta * p[k];
}

__global__ void update_solution(int nx, int ny, double alpha, const double* p, const double* ap,
                                const double* w, double* new_w, double* r) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int k = j * (nx + 2) + i;
    new_w[k] = w[k] + alpha * p[k];
    r[k] -= alpha * ap[k];
}

__global__ void compute_step(int n, const double* new_w, const double* w, double* step) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < n) step[k] = new_w[k] - w[k];
}

__device__ void write_warp_sum(double value, int t, int n, double* sums) {
    // Все 32 нити участвуют в обмене, даже если данных в варпе меньше.
    for (int d = 16; d > 0; d /= 2)
        value += __shfl_down_sync(0xffffffffu, value, d);
    if (t % 32 == 0 && t < n) sums[t / 32] = value;
}

__global__ void sum_products(int nx, int n, const double* u, const double* v, double* sums) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    double value = 0;
    if (t < n) {
        // Нумеруем только собственные узлы, пропуская рамку.
        const int i = t % nx + 1, j = t / nx + 1;
        const int k = j * (nx + 2) + i;
        value = u[k] * v[k];
    }
    write_warp_sum(value, t, n, sums);
}

__global__ void energy_terms(int nx, int n, double cx, double cy, const double* q,
                             const double* rhs, const double* w, const double* step,
                             const double* r, double* sums) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    double norm2 = 0, change = 0;
    if (t < n) {
        const int width = nx + 2;
        const int k = (t / nx + 1) * width + t % nx + 1;
        const double aw = device_A(cx, cy, q[k], w, k, width);
        const double as = device_A(cx, cy, q[k], step, k, width);
        norm2 = step[k] * step[k];
        // Изменение J считаем по шагу, без вычитания близких значений J.
        change = step[k] * (aw - rhs[k] + 0.5 * as);
        // Неконечную невязку должны заметить все процессы до принятия шага.
        if (!isfinite(r[k])) change = r[k];
    }
    write_warp_sum(norm2, t, n, sums);
    write_warp_sum(change, t, n, sums + (n + 31) / 32);
}

__global__ void sum_partials(int n, const double* partials, double* sums) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    // Каждой сумме соответствует свой ряд блоков.
    const int row = blockIdx.y;
    const double value = t < n ? partials[row * n + t] : 0.0;
    write_warp_sum(value, t, n, sums + row * ((n + 31) / 32));
}

void finish_sums(int n, int count, double* sums, double* result) {
    double* next = sums + count * n;
    while (n > 1) {
        const dim3 blocks((n + 255) / 256, count);
        sum_partials<<<blocks, 256>>>(n, sums, next);
        check_cuda(cudaGetLastError(), "sum_partials");
        std::swap(sums, next);
        n = (n + 31) / 32;
    }
    check_cuda(cudaMemcpy(result, sums, count * sizeof(double), cudaMemcpyDeviceToHost), "read sums");
}

double global_product(const Grid& g, const Block& b, int blocks,
                      const double* u, const double* v, double* sums) {
    const int n = b.nx * b.ny;
    sum_products<<<blocks, 256>>>(b.nx, n, u, v, sums);
    check_cuda(cudaGetLastError(), "sum_products");
    double local, total;
    finish_sums((n + 31) / 32, 1, sums, &local);
    const double start = MPI_Wtime();
    MPI_Allreduce(&local, &total, 1, MPI_DOUBLE, MPI_SUM, b.comm);
    mpi_allreduce_seconds += MPI_Wtime() - start;
    return g.cell_area * total;
}

double energy_change(const Grid& g, const Block& b, int blocks,
                     const double* q, const double* rhs, const double* w,
                     const double* step, const double* r, double* sums, double& norm) {
    const int n = b.nx * b.ny;
    energy_terms<<<blocks, 256>>>(b.nx, n, g.cx, g.cy, q, rhs, w, step, r, sums);
    check_cuda(cudaGetLastError(), "energy_terms");
    double local[2], total[2];
    finish_sums((n + 31) / 32, 2, sums, local);
    const double start = MPI_Wtime();
    MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, b.comm);
    mpi_allreduce_seconds += MPI_Wtime() - start;
    norm = std::sqrt(g.cell_area * total[0]);
    return g.cell_area * total[1];
}

Result solve(const Grid& g, const Block& b, const double* q, const double* rhs, double*& w) {
    const size_t bytes = b.node_count * sizeof(double);
    const int partials = (b.nx * b.ny + 31) / 32;
    Field send(std::max(b.nx, b.ny)), recv(b.nx);
    double *r, *z, *p, *ap, *new_w, *step, *sums;
    check_cuda(cudaMalloc((void**)&r, bytes), "cudaMalloc r");
    check_cuda(cudaMalloc((void**)&z, bytes), "cudaMalloc z");
    check_cuda(cudaMalloc((void**)&p, bytes), "cudaMalloc p");
    check_cuda(cudaMalloc((void**)&ap, bytes), "cudaMalloc Ap");
    check_cuda(cudaMalloc((void**)&new_w, bytes), "cudaMalloc new_w");
    check_cuda(cudaMalloc((void**)&step, bytes), "cudaMalloc step");
    // Две суммы (норма и изменение J), для каждой нужны два буфера.
    check_cuda(cudaMalloc((void**)&sums, 4 * partials * sizeof(double)), "cudaMalloc sums");
    check_cuda(cudaMemcpy(r, rhs, bytes, cudaMemcpyDeviceToDevice), "initial r");
    check_cuda(cudaMemset(p, 0, bytes), "zero p");
    check_cuda(cudaMemset(new_w, 0, bytes), "zero new_w");

    const dim3 threads(32, 8);
    const dim3 blocks((b.nx + 31) / 32, (b.ny + 7) / 8);
    const int sum_blocks = (b.nx * b.ny + 255) / 256;
    const int step_blocks = (b.node_count + 255) / 256;
    Result result = {};
    double previous_rho = 0;
    while (result.attempts < g.unknowns && result.iterations < fixed_steps) {
        ++result.attempts;
        precondition<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, r, z);
        check_cuda(cudaGetLastError(), "precondition");
        const double rho = global_product(g, b, sum_blocks, r, z, sums);
        if (!(rho > 0) || !std::isfinite(rho)) break;

        const double beta = previous_rho == 0 ? 0 : rho / previous_rho;
        if (previous_rho != 0 && (!(beta > 0) || !std::isfinite(beta))) break;
        update_direction<<<blocks, threads>>>(b.nx, b.ny, z, beta, p);
        check_cuda(cudaGetLastError(), "update_direction");
        exchange_edges(b, p, send, recv);

        apply_A<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, p, ap);
        check_cuda(cudaGetLastError(), "apply_A");
        const double pAp = global_product(g, b, sum_blocks, ap, p, sums);
        if (!(pAp > 0) || !std::isfinite(pAp)) break;
        const double alpha = rho / pAp;
        if (!(alpha > 0) || !std::isfinite(alpha)) break;

        update_solution<<<blocks, threads>>>(b.nx, b.ny, alpha, p, ap, w, new_w, r);
        check_cuda(cudaGetLastError(), "update_solution");
        // Для As нужны значения шага и в теневых узлах.
        exchange_edges(b, new_w, send, recv);
        compute_step<<<step_blocks, 256>>>(b.node_count, new_w, w, step);
        check_cuda(cudaGetLastError(), "compute_step");

        double norm;
        const double dJ = energy_change(g, b, sum_blocks, q, rhs, w, step, r, sums, norm);
        if (norm == 0 || !std::isfinite(norm) || !std::isfinite(dJ)) break;
        if (dJ > 0) {
            // Отклоняем шаг. В w осталось принятое решение вместе с рамкой.
            restore_residual<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, rhs, w, r);
            check_cuda(cudaGetLastError(), "restore_residual");
            previous_rho = 0;
            ++result.restarts;
            continue;
        }
        std::swap(w, new_w);
        ++result.iterations;
        result.step_norm = norm;
        if (norm < delta) break;
        previous_rho = rho;
    }

    // После перестановок w указывает на решение, а new_w можно освободить.
    check_cuda(cudaFree(new_w), "cudaFree new_w");
    check_cuda(cudaFree(step), "cudaFree step");
    check_cuda(cudaFree(sums), "cudaFree sums");
    check_cuda(cudaFree(ap), "cudaFree Ap");
    check_cuda(cudaFree(p), "cudaFree p");
    check_cuda(cudaFree(z), "cudaFree z");
    check_cuda(cudaFree(r), "cudaFree r");
    return result;
}

int report_solution(const Grid& g, const Block& b, const Field& q, const Field& rhs,
                    const Field& w, const Result& result, int rank, int processes) {
    // Пересчитываем B - Aw и J на CPU по последнему принятому w.
    p8::begin();
    double local[3] = {}, total[3];
    for (int j = 1; j <= b.ny; ++j)
        for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
            const double aw = A_at_node(g, q[k], w, k, b.width);
            const double r = rhs[k] - aw;
            local[0] += r * r;
            local[1] += (0.5 * aw - rhs[k]) * w[k];
            if (r != 0) local[2] = 1;
        }
    p8::check = p8::elapsed();
    p8::begin();
    MPI_Allreduce(local, total, 3, MPI_DOUBLE, MPI_SUM, b.comm);
    p8::final_reduce = p8::elapsed();
    const double residual = std::sqrt(g.cell_area * total[0]);
    const double J = g.cell_area * total[1];
    const bool finite = std::isfinite(residual) && std::isfinite(J);
    const bool exact = finite && total[2] == 0;
    const bool small = finite && result.step_norm > 0 && result.step_norm < delta;
    const char* status = "stagnation";
    const bool complete = finite && result.iterations == fixed_steps;
    if (complete) status = "fixed_steps";
    else if (exact) status = "exact_residual";
    else if (small) status = "early_stop";
    else if (finite && result.iterations + result.restarts == g.unknowns) status = "iteration_limit";

    if (rank == 0)
        std::printf("M=%d\nN=%d\nprocesses=%d\nstatus=%s\niterations=%d\nattempts=%d\nrestarts=%d\n"
                    "step_norm=%.17g\ntrue_residual=%.17g\nJ_true=%.17g\n",
                    g.M, g.N, processes, status, result.iterations, result.attempts, result.restarts,
                    result.step_norm, residual, J);
    return complete ? 0 : 2;
}

void write_csv(const Grid& g, const Field& w, const char* path) {
    std::ofstream file(path);
    file << std::setprecision(17) << "i,j,x,y,u,in_D\n";
    for (int j = 0; j <= g.N; ++j)
        for (int i = 0; i <= g.M; ++i) {
            const double x = i == g.M ? x_max : x_min + i * g.hx;
            const double y = j == g.N ? y_max : y_min + j * g.hy;
            const bool frame = i == 0 || i == g.M || j == 0 || j == g.N;
            const bool in_D = y > 0 && y < 2 - 2 * std::abs(x) && x * x + (y - 2) * (y - 2) > 1;
            file << i << ',' << j << ',' << x << ',' << y << ','
                 << (frame ? std::sin(x + y) : w[j * g.width + i]) << ',' << in_D << '\n';
        }
    file.close();
    if (!file) {
        std::cerr << "Cannot write solution CSV: " << path << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void save_field(const Grid& g, const Block& b, const Field& w, int rank, int processes, const char* path) {
    int box[4] = {b.x_offset, b.y_offset, b.nx, b.ny};
    if (rank != 0) {
        MPI_Send(box, 4, MPI_INT, 0, 0, b.comm);
        MPI_Send(w.data(), b.node_count, MPI_DOUBLE, 0, 1, b.comm);
        return;
    }
    Field field(g.node_count), block = w;
    for (int owner = 0; owner < processes; ++owner) {
        if (owner != 0) {
            MPI_Recv(box, 4, MPI_INT, owner, 0, b.comm, MPI_STATUS_IGNORE);
            block.resize((box[2] + 2) * (box[3] + 2));
            MPI_Recv(block.data(), static_cast<int>(block.size()), MPI_DOUBLE, owner, 1, b.comm, MPI_STATUS_IGNORE);
        }
        // Копируем только собственные строки без теневых узлов.
        for (int j = 1; j <= box[3]; ++j)
            std::copy_n(&block[j * (box[2] + 2) + 1], box[2],
                        &field[(box[1] + j) * g.width + box[0] + 1]);
    }
    write_csv(g, field, path);
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    const auto program_start = Clock::now();
    p8::begin();
    MPI_Init(&argc, &argv);
    p8::init = p8::elapsed();
    int rank, processes;
    p8::begin();
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &processes);
    p8::world_query = p8::elapsed();
    if (argc != 3 && argc != 4) {
        if (rank == 0) std::cerr << "Usage: solver_cuda M N [solution.csv]\n";
        MPI_Finalize();
        return 1;
    }
    const Grid g = make_grid(std::atoi(argv[1]), std::atoi(argv[2]));
    Block b;
    if (!make_block(g, rank, processes, b)) {
        if (rank == 0) std::fprintf(stderr, "No suitable process grid\n");
        MPI_Finalize();
        return 1;
    }
    select_gpu(rank);
    Field q(b.node_count), rhs(b.node_count), w(b.node_count);
    const double build_start = MPI_Wtime();
    build_system(g, b, q, rhs);
    const double build_seconds = MPI_Wtime() - build_start;
    p8::build = build_seconds;

    const size_t bytes = b.node_count * sizeof(double);
    double *d_q, *d_rhs, *d_w;
    check_cuda(cudaMalloc((void**)&d_q, bytes), "cudaMalloc q");
    check_cuda(cudaMalloc((void**)&d_rhs, bytes), "cudaMalloc rhs");
    check_cuda(cudaMalloc((void**)&d_w, bytes), "cudaMalloc w");
    check_cuda(cudaMemcpy(d_q, q.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy q");
    check_cuda(cudaMemcpy(d_rhs, rhs.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy rhs");
    check_cuda(cudaMemset(d_w, 0, bytes), "cudaMemset w");

    check_cuda(cudaDeviceSynchronize(), "before solve");
    p8::begin();
    MPI_Barrier(b.comm);
    p8::barrier = p8::elapsed();
    const double init_seconds = std::chrono::duration<double>(Clock::now() - program_start).count();
    const double solve_start = MPI_Wtime();
    const Result result = solve(g, b, d_q, d_rhs, d_w);
    check_cuda(cudaDeviceSynchronize(), "after solve");
    const double solve_end = MPI_Wtime();

    check_cuda(cudaMemcpy(w.data(), d_w, bytes, cudaMemcpyDeviceToHost), "read solution");
    check_cuda(cudaFree(d_w), "cudaFree w");
    check_cuda(cudaFree(d_rhs), "cudaFree rhs");
    check_cuda(cudaFree(d_q), "cudaFree q");

    const int exit_code = report_solution(g, b, q, rhs, w, result, rank, processes);
    const double finish_seconds = MPI_Wtime() - solve_end;
    const double local[6] = {init_seconds, solve_end - solve_start, finish_seconds,
                             mpi_halo_seconds, mpi_allreduce_seconds, build_seconds};
    double times[6];
    p8::begin();
    MPI_Reduce(local, times, 6, MPI_DOUBLE, MPI_MAX, 0, b.comm);
    p8::reduce = p8::elapsed();
    if (rank == 0)
        std::printf("init_seconds=%.17g\nsolve_seconds=%.17g\nfinish_seconds=%.17g\n"
                    "mpi_halo_seconds=%.17g\nmpi_allreduce_seconds=%.17g\nbuild_seconds=%.17g\n",
                    times[0], times[1], times[2], times[3], times[4], times[5]);

    if (argc == 4) save_field(g, b, w, rank, processes, argv[3]);
    p8::begin();
    MPI_Comm_free(&b.comm);
    p8::comm_free = p8::elapsed();
    p8::begin();
    MPI_Finalize();
    p8::finalize = p8::elapsed();
    // После MPI_Finalize максимум по процессам выбирает скрипт запуска.
    const double total = std::chrono::duration<double>(Clock::now() - program_start).count();
    std::printf("rank_%d_total_seconds=%.17g\n", rank, total);
    p8::print(rank, mpi_halo_seconds, mpi_allreduce_seconds);
    return exit_code;
}
