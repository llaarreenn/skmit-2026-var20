// Задание 1. Ларионов Никита Сергеевич, группа 614, вариант 20. MPI+CUDA.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

#include <mpi.h>
#include <cuda_runtime.h>

using Field = std::vector<double>;

const double x_min = -1.1, x_max = 1.1, y_min = -0.1, y_max = 1.2;
const double x_join = 1.0 / std::sqrt(5.0);

const double delta = 1e-9;

struct Grid {
    int M, N, width, node_count, unknowns;
    double hx, hy, cell_area, cx, cy, penalty;
};

struct Block {
    MPI_Comm comm;
    int x_offset, y_offset, nx, ny, width, node_count;
    int left, right, bottom, top;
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
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, 0, &b.comm);
    int coords[2];
    MPI_Cart_coords(b.comm, rank, 2, coords);
    MPI_Cart_shift(b.comm, 0, 1, &b.left, &b.right);
    MPI_Cart_shift(b.comm, 1, 1, &b.bottom, &b.top);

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
    MPI_Sendrecv_replace(column.data(), b.ny, MPI_DOUBLE, dest, 0, source, 0,
                         b.comm, MPI_STATUS_IGNORE);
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
    MPI_Sendrecv(send.data(), b.nx, MPI_DOUBLE, dest, tag,
                 recv.data(), b.nx, MPI_DOUBLE, source, tag, b.comm, MPI_STATUS_IGNORE);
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
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local);
    int local_rank, local_size, count;
    MPI_Comm_rank(local, &local_rank);
    MPI_Comm_size(local, &local_size);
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
    MPI_Allgather(bus, sizeof(bus), MPI_CHAR, buses.data(), sizeof(bus), MPI_CHAR, local);
    for (int i = 0; i < local_size; ++i) {
        if (i != local_rank && std::strcmp(bus, buses.data() + i * sizeof(bus)) == 0) {
            std::fprintf(stderr, "Local ranks %d and %d share GPU %s\n", local_rank, i, bus);
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }
    std::printf("rank=%d local_rank=%d visible=%d GPU=%d PCI=%s\n",
                rank, local_rank, count, device, bus);
    MPI_Comm_free(&local);
}

void check_copy(const double* device, const Field& expected, const char* name, int rank) {
    Field copy(expected.size());
    const size_t bytes = expected.size() * sizeof(double);
    check_cuda(cudaMemcpy(copy.data(), device, bytes, cudaMemcpyDeviceToHost), "cudaMemcpy D2H");
    if (std::memcmp(copy.data(), expected.data(), bytes) != 0) {
        std::fprintf(stderr, "rank=%d mismatch in %s\n", rank, name);
        MPI_Abort(MPI_COMM_WORLD, 3);
    }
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
                                const double* w, const double* r, double* new_w, double* new_r) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (i > nx || j > ny) return;

    const int k = j * (nx + 2) + i;
    new_w[k] = w[k] + alpha * p[k];
    new_r[k] = r[k] - alpha * ap[k];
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
        change = step[k] * (aw - rhs[k] + 0.5 * as);
        // Ошибку обновления r должны увидеть все процессы до принятия шага.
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

double local_product(const Block& b, const double* u, const double* v, double* sums) {
    const int n = b.nx * b.ny;
    sum_products<<<(n + 255) / 256, 256>>>(b.nx, n, u, v, sums);
    check_cuda(cudaGetLastError(), "sum_products");
    double result;
    finish_sums((n + 31) / 32, 1, sums, &result);
    return result;
}

double energy_change(const Grid& g, const Block& b, const double* q, const double* rhs,
                     const double* w, const double* step, const double* r,
                     double* sums, double& norm) {
    const int n = b.nx * b.ny;
    energy_terms<<<(n + 255) / 256, 256>>>(b.nx, n, g.cx, g.cy, q, rhs, w, step, r, sums);
    check_cuda(cudaGetLastError(), "energy_terms");
    double local[2], total[2];
    finish_sums((n + 31) / 32, 2, sums, local);
    MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, b.comm);
    norm = std::sqrt(g.cell_area * total[0]);
    return g.cell_area * total[1];
}

double global_product(const Grid& g, const Block& b, double local_sum) {
    double sum;
    MPI_Allreduce(&local_sum, &sum, 1, MPI_DOUBLE, MPI_SUM, b.comm);
    return g.cell_area * sum;
}

void check_product(const Grid& g, const Block& b, const char* name, const Field& u,
                   const Field& v, double local, int rank) {
    double cpu[2] = {};
    for (int j = 1; j <= b.ny; ++j)
        for (int i = 1; i <= b.nx; ++i) {
            const int k = j * b.width + i;
            const double term = u[k] * v[k];
            cpu[0] += term;
            cpu[1] += std::abs(term);
        }

    // Порядок сложения на CPU и GPU различается. Масштаб ошибки задаёт сумма модулей.
    const double eps = std::numeric_limits<double>::epsilon();
    const double local_error = std::abs(local - cpu[0]);
    if (!std::isfinite(local_error) || local_error > 2 * eps * b.nx * b.ny * cpu[1]) {
        std::fprintf(stderr, "rank=%d %s local GPU=%.17g CPU=%.17g\n", rank, name, local, cpu[0]);
        MPI_Abort(MPI_COMM_WORLD, 5);
    }

    const double product = global_product(g, b, local);
    double total[2];
    MPI_Reduce(cpu, total, 2, MPI_DOUBLE, MPI_SUM, 0, b.comm);
    if (rank == 0) {
        const double reference = g.cell_area * total[0];
        const double scale = g.cell_area * total[1];
        const double error = std::abs(product - reference);
        const double scaled = scale > 0 ? error / scale : error;
        std::printf("%s GPU=%.17g CPU=%.17g abs=%.6e scaled=%.6e\n",
                    name, product, reference, error, scaled);
        if (!std::isfinite(error) || error > 2 * eps * (g.unknowns + 1) * scale) {
            std::fprintf(stderr, "%s global product mismatch\n", name);
            MPI_Abort(MPI_COMM_WORLD, 5);
        }
    }
}

void compare_stencil(const Grid& g, const Block& b, const Field& q,
                     const Field& p, const Field& r, const Field& ap, const Field& z, int rank) {
    double max_ap = 0, max_z = 0, scaled_ap = 0, scaled_z = 0;
    for (int j = 0; j <= b.ny + 1; ++j) {
        for (int i = 0; i <= b.nx + 1; ++i) {
            const int k = j * b.width + i;
            if (i == 0 || i == b.nx + 1 || j == 0 || j == b.ny + 1) {
                if (ap[k] != 0 || z[k] != 0) {
                    std::fprintf(stderr, "rank=%d output frame changed at k=%d\n", rank, k);
                    MPI_Abort(MPI_COMM_WORLD, 4);
                }
                continue;
            }

            const double ap_cpu = A_at_node(g, q[k], p, k, b.width);
            const double z_cpu = r[k] / diagonal(g, q[k]);
            const double err_ap = std::abs(ap[k] - ap_cpu);
            const double err_z = std::abs(z[k] - z_cpu);
            // В Ap близкие по величине слагаемые могут почти сократиться.
            const double scale = diagonal(g, q[k]) * std::abs(p[k])
                + g.cx * (std::abs(p[k - 1]) + std::abs(p[k + 1]))
                + g.cy * (std::abs(p[k - b.width]) + std::abs(p[k + b.width]));
            const double rel_ap = err_ap / scale;
            const double rel_z = err_z / std::abs(z_cpu);
            if (!std::isfinite(rel_ap) || !std::isfinite(rel_z)) {
                std::fprintf(stderr, "rank=%d non-finite result at (%d,%d)\n",
                             rank, b.x_offset + i, b.y_offset + j);
                MPI_Abort(MPI_COMM_WORLD, 4);
            }
            max_ap = std::max(max_ap, err_ap);
            max_z = std::max(max_z, err_z);
            scaled_ap = std::max(scaled_ap, rel_ap);
            scaled_z = std::max(scaled_z, rel_z);
        }
    }
    const double tolerance = 16 * std::numeric_limits<double>::epsilon();
    std::printf("rank=%d checked=%d Ap_abs=%.6e Ap_scaled=%.6e z_abs=%.6e z_scaled=%.6e\n",
                rank, b.nx * b.ny, max_ap, scaled_ap, max_z, scaled_z);
    if (scaled_ap > tolerance || scaled_z > tolerance) {
        std::fprintf(stderr, "rank=%d scaled error exceeds %.6e\n", rank, tolerance);
        MPI_Abort(MPI_COMM_WORLD, 4);
    }
}

void check_halo(const Grid& g, const Block& b, Field& p, double* d_p, int rank) {
    Field send(std::max(b.nx, b.ny)), recv(b.nx);
    exchange_edges(b, d_p, send, recv);

    // Для проверки читаем только рамку, включая внешние границы и углы.
    const size_t pitch = b.width * sizeof(double);
    for (int side = 0; side < 2; ++side) {
        const int row = side * (b.ny + 1) * b.width;
        const int col = b.width + side * (b.nx + 1);
        check_cuda(cudaMemcpy(p.data() + row, d_p + row, pitch,
                              cudaMemcpyDeviceToHost), "check row");
        check_cuda(cudaMemcpy2D(p.data() + col, pitch, d_p + col, pitch,
                                sizeof(double), b.ny, cudaMemcpyDeviceToHost), "check column");
    }

    int ghosts = 0;
    for (int j = 0; j <= b.ny + 1; ++j) {
        for (int i = 0; i <= b.nx + 1; ++i) {
            const bool column = i == 0 || i == b.nx + 1;
            const bool row = j == 0 || j == b.ny + 1;
            if (!column && !row) continue;
            const int x = b.x_offset + i, y = b.y_offset + j;
            const int k = j * b.width + i;
            const double received = p[k];
            // Для эталонного Ap на CPU восстанавливаем рамку по глобальным индексам.
            p[k] = 0.0;
            if (!(column && row) && x > 0 && x < g.M && y > 0 && y < g.N) {
                const double label = y * g.width + x;
                p[k] = label * label;
                ++ghosts;
            }
            if (received != p[k]) {
                std::fprintf(stderr, "rank=%d halo (%d,%d) got=%.17g expected=%.17g\n",
                             rank, x, y, received, p[k]);
                MPI_Abort(MPI_COMM_WORLD, 6);
            }
        }
    }
    std::printf("rank=%d ghosts=%d frame=%d OK\n", rank, ghosts, 2 * (b.nx + b.ny) + 4);
}

void check_stencil(const Grid& g, const Block& b, const Field& q, const double* d_q,
                   int rank, bool reduce, bool halo) {
    Field p(b.node_count), r(b.node_count), ap(b.node_count), z(b.node_count);
    for (int lj = 0; lj <= b.ny + 1; ++lj) {
        for (int li = 0; li <= b.nx + 1; ++li) {
            const int i = b.x_offset + li, j = b.y_offset + lj;
            if (i == 0 || i == g.M || j == 0 || j == g.N) continue;
            const int k = lj * b.width + li;
            const bool column = li == 0 || li == b.nx + 1;
            const bool row = lj == 0 || lj == b.ny + 1;
            if (halo) {
                if (column && row) continue;  // Углы не входят в пятиточечный шаблон.
                const double label = j * g.width + i;
                // Из соседнего домена должно прийти положительное значение.
                p[k] = (column || row) ? -1.0 : label * label;
            } else {
                p[k] = 2.0 + std::sin(i) + 0.5 * std::cos(2.0 * j);
            }
            if (column || row) continue;
            r[k] = 2.0 + std::cos(2.0 * i - j);
            // Пропущенный ядром узел останется NaN.
            ap[k] = z[k] = std::numeric_limits<double>::quiet_NaN();
        }
    }

    const size_t bytes = b.node_count * sizeof(double);
    double *d_p, *d_r, *d_ap, *d_z;
    check_cuda(cudaMalloc((void**)&d_p, bytes), "cudaMalloc p");
    check_cuda(cudaMalloc((void**)&d_r, bytes), "cudaMalloc r");
    check_cuda(cudaMalloc((void**)&d_ap, bytes), "cudaMalloc Ap");
    check_cuda(cudaMalloc((void**)&d_z, bytes), "cudaMalloc z");
    check_cuda(cudaMemcpy(d_p, p.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy p");
    check_cuda(cudaMemcpy(d_r, r.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy r");
    check_cuda(cudaMemcpy(d_ap, ap.data(), bytes, cudaMemcpyHostToDevice), "init Ap");
    check_cuda(cudaMemcpy(d_z, z.data(), bytes, cudaMemcpyHostToDevice), "init z");

    if (halo) check_halo(g, b, p, d_p, rank);
    const dim3 threads(32, 8);
    const dim3 blocks((b.nx + threads.x - 1) / threads.x, (b.ny + threads.y - 1) / threads.y);
    apply_A<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, d_q, d_p, d_ap);
    check_cuda(cudaGetLastError(), "apply_A");
    check_cuda(cudaMemcpy(ap.data(), d_ap, bytes, cudaMemcpyDeviceToHost), "read Ap");
    precondition<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, d_q, d_r, d_z);
    check_cuda(cudaGetLastError(), "precondition");
    check_cuda(cudaMemcpy(z.data(), d_z, bytes, cudaMemcpyDeviceToHost), "read z");

    compare_stencil(g, b, q, p, r, ap, z, rank);
    if (reduce) {
        const int partials = (b.nx * b.ny + 31) / 32;
        double* work;
        check_cuda(cudaMalloc((void**)&work, 2 * partials * sizeof(double)), "cudaMalloc sums");
        check_product(g, b, "rz", r, z, local_product(b, d_r, d_z, work), rank);
        check_product(g, b, "pAp", ap, p, local_product(b, d_ap, d_p, work), rank);
        // У p есть ненулевые теневые узлы. В (p,p) они не должны учитываться.
        check_product(g, b, "pp", p, p, local_product(b, d_p, d_p, work), rank);
        check_cuda(cudaFree(work), "cudaFree sums");
    }

    check_cuda(cudaFree(d_z), "cudaFree z");
    check_cuda(cudaFree(d_ap), "cudaFree Ap");
    check_cuda(cudaFree(d_r), "cudaFree r");
    check_cuda(cudaFree(d_p), "cudaFree p");
}

const int pcg_steps = 5;  // Длина проверки --pcg.

struct PcgScalars {
    double rho, beta, pAp, alpha, norm;
};

void check_positive(double value, const char* name, int it) {
    if (value > 0 && std::isfinite(value)) return;
    std::fprintf(stderr, "PCG iter=%d invalid %s=%.17g\n", it + 1, name, value);
    MPI_Abort(MPI_COMM_WORLD, 7);
}

void compare_scalar(int it, const char* name, double gpu, double cpu, double tol, int rank) {
    const double error = std::abs(gpu - cpu);
    if (rank == 0)
        std::printf("iter=%d %s GPU=%.17g CPU=%.17g abs=%.6e\n", it + 1, name, gpu, cpu, error);
    if (!std::isfinite(error) || error > tol * std::abs(cpu)) {
        std::fprintf(stderr, "PCG iter=%d %s mismatch GPU=%.17g CPU=%.17g\n", it + 1, name, gpu, cpu);
        MPI_Abort(MPI_COMM_WORLD, 7);
    }
}

void compare_pcg(const Grid& g, const Block& b, const PcgScalars* values,
                 const Field& history, int rank) {
    // Эталон на всей контрольной сетке не зависит от обменов между процессами.
    Block full = {};
    full.nx = g.M - 1;
    full.ny = g.N - 1;
    full.width = g.width;
    Field q(g.node_count), r(g.node_count), w(g.node_count);
    Field z(g.node_count), p(g.node_count), ap(g.node_count);
    build_system(g, full, q, r);

    double previous_rho = 0;
    for (int it = 0; it < pcg_steps; ++it) {
        double rz = 0;
        for (int k = 0; k < g.node_count; ++k) {
            z[k] = r[k] / diagonal(g, q[k]);
            rz += r[k] * z[k];
        }
        const double rho = g.cell_area * rz;
        check_positive(rho, "CPU rho", it);
        const double beta = it == 0 ? 0 : rho / previous_rho;
        for (int k = 0; k < g.node_count; ++k) p[k] = z[k] + beta * p[k];

        double ap_p = 0, max_ap = 0;
        for (int j = 1; j < g.N; ++j)
            for (int k = j * g.width + 1; k < j * g.width + g.M; ++k) {
                ap[k] = A_at_node(g, q[k], p, k, g.width);
                ap_p += ap[k] * p[k];
                max_ap = std::max(max_ap, std::abs(ap[k]));
            }
        const double pAp = g.cell_area * ap_p;
        check_positive(pAp, "CPU pAp", it);
        const double alpha = rho / pAp;
        double norm2 = 0, max_w = 0, max_r = 0;
        for (int j = 1; j < g.N; ++j)
            for (int k = j * g.width + 1; k < j * g.width + g.M; ++k) {
                const double old = w[k];
                w[k] += alpha * p[k];
                r[k] -= alpha * ap[k];
                const double step = w[k] - old;
                norm2 += step * step;
                max_w = std::max(max_w, std::abs(w[k]));
                max_r = std::max(max_r, std::abs(r[k]));
            }
        previous_rho = rho;

        // Учитываем разный порядок суммирования и накопление ошибок за несколько шагов.
        const double tol = 8 * std::numeric_limits<double>::epsilon() * (g.unknowns + 1) * (it + 1);
        const PcgScalars& s = values[it];
        compare_scalar(it, "rho", s.rho, rho, tol, rank);
        compare_scalar(it, "beta", s.beta, beta, tol, rank);
        compare_scalar(it, "pAp", s.pAp, pAp, tol, rank);
        compare_scalar(it, "alpha", s.alpha, alpha, tol, rank);
        compare_scalar(it, "step_norm", s.norm, std::sqrt(g.cell_area * norm2), tol, rank);

        const double* gpu_w = history.data() + 2 * it * size_t(b.node_count);
        const double* gpu_r = gpu_w + b.node_count;
        double local[2] = {}, error[2];
        for (int j = 0; j <= b.ny + 1; ++j)
            for (int i = 0; i <= b.nx + 1; ++i) {
                const int k = j * b.width + i;
                const int x = b.x_offset + i, y = b.y_offset + j;
                const int global = y * g.width + x;
                const bool column = i == 0 || i == b.nx + 1;
                const bool row = j == 0 || j == b.ny + 1;
                const bool outer = x == 0 || x == g.M || y == 0 || y == g.N;
                // У w обновлены теневые узлы, у r вся рамка нулевая.
                const bool zero_w = outer || (column && row);
                const double dw = std::abs(gpu_w[k] - (zero_w ? 0 : w[global]));
                const double dr = std::abs(gpu_r[k] - (column || row ? 0 : r[global]));
                if (!std::isfinite(dw) || !std::isfinite(dr) ||
                    (zero_w && dw != 0) || ((column || row) && dr != 0)) {
                    std::fprintf(stderr, "PCG rank=%d iter=%d invalid field at (%d,%d)\n",
                                 rank, it + 1, x, y);
                    MPI_Abort(MPI_COMM_WORLD, 7);
                }
                local[0] = std::max(local[0], dw);
                local[1] = std::max(local[1], dr);
            }
        MPI_Allreduce(local, error, 2, MPI_DOUBLE, MPI_MAX, b.comm);
        // В r - αAp даже малая разница в α умножается на Ap.
        const double r_limit = tol * max_r + std::abs(s.alpha - alpha) * max_ap;
        if (rank == 0)
            std::printf("iter=%d w_abs=%.6e r_abs=%.6e w_limit=%.6e r_limit=%.6e\n",
                        it + 1, error[0], error[1], tol * max_w, r_limit);
        if (error[0] > tol * max_w || error[1] > r_limit) {
            std::fprintf(stderr, "PCG iter=%d field mismatch\n", it + 1);
            MPI_Abort(MPI_COMM_WORLD, 7);
        }
    }
}

struct PcgWork {
    double *z, *p, *ap, *step, *sums;
    Field send, recv;
};

bool pcg_step(const Grid& g, const Block& b, const double* q, const double* w, const double* r,
              double* new_w, double* new_r, double previous_rho, PcgWork& work, PcgScalars& s) {
    const dim3 threads(32, 8);
    const dim3 blocks((b.nx + 31) / 32, (b.ny + 7) / 8);
    precondition<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, r, work.z);
    check_cuda(cudaGetLastError(), "precondition");
    s.rho = global_product(g, b, local_product(b, r, work.z, work.sums));
    if (!(s.rho > 0) || !std::isfinite(s.rho)) return false;

    s.beta = previous_rho == 0 ? 0 : s.rho / previous_rho;
    if (previous_rho != 0 && (!(s.beta > 0) || !std::isfinite(s.beta))) return false;
    update_direction<<<blocks, threads>>>(b.nx, b.ny, work.z, s.beta, work.p);
    check_cuda(cudaGetLastError(), "update_direction");
    exchange_edges(b, work.p, work.send, work.recv);

    apply_A<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, work.p, work.ap);
    check_cuda(cudaGetLastError(), "apply_A");
    s.pAp = global_product(g, b, local_product(b, work.ap, work.p, work.sums));
    if (!(s.pAp > 0) || !std::isfinite(s.pAp)) return false;
    s.alpha = s.rho / s.pAp;
    if (!(s.alpha > 0) || !std::isfinite(s.alpha)) return false;

    update_solution<<<blocks, threads>>>(b.nx, b.ny, s.alpha, work.p, work.ap, w, r, new_w, new_r);
    check_cuda(cudaGetLastError(), "update_solution");
    exchange_edges(b, new_w, work.send, work.recv);
    // В As участвуют и теневые значения шага.
    compute_step<<<(b.node_count + 255) / 256, 256>>>(b.node_count, new_w, w, work.step);
    check_cuda(cudaGetLastError(), "compute_step");
    return true;
}

void check_pcg(const Grid& g, const Block& b, const double* d_q, const double* d_rhs,
               const double* d_w, PcgWork& work, int rank) {
    const size_t n = b.node_count;
    PcgScalars values[pcg_steps];

    // Только для диагностики сохраняем пары (w, r) и читаем их за один раз после цикла.
    Field history(2 * pcg_steps * n);
    const size_t history_bytes = history.size() * sizeof(double);
    double* d_history;
    check_cuda(cudaMalloc((void**)&d_history, history_bytes), "cudaMalloc history");
    check_cuda(cudaMemset(d_history, 0, history_bytes), "zero frames");

    const double* d_r = d_rhs;
    double previous_rho = 0;
    for (int it = 0; it < pcg_steps; ++it) {
        PcgScalars& s = values[it];
        double* d_new_w = d_history + 2 * it * n;
        double* d_new_r = d_new_w + n;
        if (!pcg_step(g, b, d_q, d_w, d_r, d_new_w, d_new_r, previous_rho, work, s)) {
            std::fprintf(stderr, "PCG iter=%d invalid coefficient\n", it + 1);
            MPI_Abort(MPI_COMM_WORLD, 7);
        }
        s.norm = std::sqrt(global_product(g, b, local_product(b, work.step, work.step, work.sums)));
        check_positive(s.norm, "step_norm", it);
        d_w = d_new_w;
        d_r = d_new_r;
        previous_rho = s.rho;
    }

    check_cuda(cudaMemcpy(history.data(), d_history, history_bytes, cudaMemcpyDeviceToHost), "read PCG");
    check_cuda(cudaFree(d_history), "cudaFree history");
    compare_pcg(g, b, values, history, rank);
}

struct Result {
    int attempts, iterations, restarts;
    double step_norm;
    bool stalled;
};

Result solve(const Grid& g, const Block& b, const double* q, const double* rhs,
             double*& w, PcgWork& work) {
    const size_t bytes = b.node_count * sizeof(double);
    double *r, *new_w;
    check_cuda(cudaMalloc((void**)&r, bytes), "cudaMalloc r");
    check_cuda(cudaMalloc((void**)&new_w, bytes), "cudaMalloc new_w");
    check_cuda(cudaMemcpy(r, rhs, bytes, cudaMemcpyDeviceToDevice), "initial r");
    check_cuda(cudaMemset(new_w, 0, bytes), "zero new_w");

    Result result = {};
    double previous_rho = 0;
    while (result.attempts < g.unknowns) {
        ++result.attempts;
        PcgScalars s;
        // Каждый поток обновляет только свой элемент r.
        if (!pcg_step(g, b, q, w, r, new_w, r, previous_rho, work, s)) {
            result.stalled = true;
            break;
        }
        const double dJ = energy_change(g, b, q, rhs, w, work.step, r, work.sums, s.norm);
        if (s.norm == 0 || !std::isfinite(s.norm) || !std::isfinite(dJ)) {
            result.stalled = true;
            break;
        }
        if (dJ > 0) {
            // В w остались принятое решение и его рамка. Восстанавливаем r = B - Aw.
            const dim3 threads(32, 8);
            const dim3 blocks((b.nx + 31) / 32, (b.ny + 7) / 8);
            restore_residual<<<blocks, threads>>>(b.nx, b.ny, g.cx, g.cy, q, rhs, w, r);
            check_cuda(cudaGetLastError(), "restore_residual");
            previous_rho = 0;
            ++result.restarts;
            continue;
        }
        std::swap(w, new_w);
        ++result.iterations;
        result.step_norm = s.norm;
        if (s.norm < delta) break;
        previous_rho = s.rho;
    }
    check_cuda(cudaFree(new_w), "cudaFree new_w");
    check_cuda(cudaFree(r), "cudaFree r");
    return result;
}

int report_solution(const Grid& g, const Block& b, const Field& q, const Field& rhs,
                    const Field& w, const Result& result, int rank) {
    // Пересчитываем B - Aw и J на CPU по последнему принятому w.
    double local[3] = {}, total[3];
    for (int j = 1; j <= b.ny; ++j)
        for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
            const double aw = A_at_node(g, q[k], w, k, b.width);
            const double r = rhs[k] - aw;
            local[0] += r * r;
            local[1] += (0.5 * aw - rhs[k]) * w[k];
            if (r != 0) local[2] = 1;
        }
    MPI_Allreduce(local, total, 3, MPI_DOUBLE, MPI_SUM, b.comm);
    const double residual = std::sqrt(g.cell_area * total[0]);
    const double J = g.cell_area * total[1];
    const bool finite = std::isfinite(residual) && std::isfinite(J);
    const bool exact = finite && total[2] == 0;
    const bool small = finite && result.step_norm > 0 && result.step_norm < delta;
    const char* status = "iteration_limit";
    if (exact) status = "exact_residual";
    else if (small) status = "converged_step";
    else if (result.stalled || !finite) status = "stagnation";

    if (rank == 0)
        std::printf("M=%d\nN=%d\nstatus=%s\nattempts=%d\niterations=%d\nrestarts=%d\n"
                    "step_norm=%.17g\ntrue_residual=%.17g\nJ_true=%.17g\n",
                    g.M, g.N, status, result.attempts, result.iterations, result.restarts,
                    result.step_norm, residual, J);
    return exact || small ? 0 : 2;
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
    MPI_Init(&argc, &argv);
    int rank, processes;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &processes);
    const bool stencil = argc == 4 && std::strcmp(argv[3], "--stencil") == 0;
    const bool reduce = argc == 4 && std::strcmp(argv[3], "--reduce") == 0;
    const bool halo = argc == 4 && std::strcmp(argv[3], "--halo") == 0;
    const bool pcg = argc == 4 && std::strcmp(argv[3], "--pcg") == 0;
    const bool full = (argc == 4 || argc == 5) && std::strcmp(argv[3], "--solve") == 0;
    if (argc != 3 && !stencil && !reduce && !halo && !pcg && !full) {
        if (rank == 0) std::fprintf(stderr, "Usage: solver_cuda M N [--stencil | --reduce | --halo | --pcg | --solve [solution.csv]]\n");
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
    build_system(g, b, q, rhs);

    const size_t bytes = b.node_count * sizeof(double);
    double *d_q, *d_rhs, *d_w;
    check_cuda(cudaMalloc((void**)&d_q, bytes), "cudaMalloc q");
    check_cuda(cudaMalloc((void**)&d_rhs, bytes), "cudaMalloc rhs");
    check_cuda(cudaMalloc((void**)&d_w, bytes), "cudaMalloc w");
    check_cuda(cudaMemcpy(d_q, q.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy q");
    check_cuda(cudaMemcpy(d_rhs, rhs.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy rhs");
    check_cuda(cudaMemset(d_w, 0, bytes), "cudaMemset w");

    if (!full) {
        check_copy(d_q, q, "q", rank);
        check_copy(d_rhs, rhs, "rhs", rank);
        check_copy(d_w, w, "w", rank);
        std::printf("rank=%d nx=%d ny=%d nodes=%d q,rhs,w OK\n", rank, b.nx, b.ny, b.node_count);
    }

    int exit_code = 0;
    if (pcg || full) {
        PcgWork work;
        work.send.resize(std::max(b.nx, b.ny));
        work.recv.resize(b.nx);
        const int partials = (b.nx * b.ny + 31) / 32;
        check_cuda(cudaMalloc((void**)&work.z, bytes), "cudaMalloc z");
        check_cuda(cudaMalloc((void**)&work.p, bytes), "cudaMalloc p");
        check_cuda(cudaMalloc((void**)&work.ap, bytes), "cudaMalloc Ap");
        check_cuda(cudaMalloc((void**)&work.step, bytes), "cudaMalloc step");
        check_cuda(cudaMalloc((void**)&work.sums, 4 * partials * sizeof(double)), "cudaMalloc sums");
        check_cuda(cudaMemset(work.p, 0, bytes), "zero p");

        if (pcg) check_pcg(g, b, d_q, d_rhs, d_w, work, rank);
        else {
            const Result result = solve(g, b, d_q, d_rhs, d_w, work);
            check_cuda(cudaMemcpy(w.data(), d_w, bytes, cudaMemcpyDeviceToHost), "read solution");
            if (rank == 0) std::printf("processes=%d\n", processes);
            exit_code = report_solution(g, b, q, rhs, w, result, rank);
            if (argc == 5) save_field(g, b, w, rank, processes, argv[4]);
        }
        check_cuda(cudaFree(work.sums), "cudaFree sums");
        check_cuda(cudaFree(work.step), "cudaFree step");
        check_cuda(cudaFree(work.ap), "cudaFree Ap");
        check_cuda(cudaFree(work.p), "cudaFree p");
        check_cuda(cudaFree(work.z), "cudaFree z");
    }
    check_cuda(cudaFree(d_w), "cudaFree w");
    check_cuda(cudaFree(d_rhs), "cudaFree rhs");
    if (stencil || reduce || halo) check_stencil(g, b, q, d_q, rank, reduce, halo);
    check_cuda(cudaFree(d_q), "cudaFree q");
    MPI_Barrier(b.comm);
    if (!full && rank == 0) {
        const char* mode = "INIT";
        if (stencil) mode = "STENCIL";
        if (reduce) mode = "REDUCE";
        if (halo) mode = "HALO";
        if (pcg) mode = "PCG";
        std::printf("%s PASS M=%d N=%d processes=%d\n", mode, g.M, g.N, processes);
    }
    MPI_Comm_free(&b.comm);
    MPI_Finalize();
    return exit_code;
}
