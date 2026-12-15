// Задание 1. Ларионов Никита Сергеевич, группа 614, вариант 20. MPI+CUDA.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include <mpi.h>
#include <cuda_runtime.h>

using Field = std::vector<double>;

const double x_min = -1.1, x_max = 1.1, y_min = -0.1, y_max = 1.2;
const double x_join = 1.0 / std::sqrt(5.0);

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

void check_cuda(cudaError_t error, const char* operation) {
    if (error == cudaSuccess) return;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "rank=%d %s: %s\n", rank, operation, cudaGetErrorString(error));
    MPI_Abort(MPI_COMM_WORLD, 1);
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

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, processes;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &processes);
    if (argc != 3) {
        if (rank == 0) std::fprintf(stderr, "Usage: solver_cuda M N\n");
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

    check_copy(d_q, q, "q", rank);
    check_copy(d_rhs, rhs, "rhs", rank);
    check_copy(d_w, w, "w", rank);
    std::printf("rank=%d nx=%d ny=%d nodes=%d q,rhs,w OK\n", rank, b.nx, b.ny, b.node_count);

    check_cuda(cudaFree(d_w), "cudaFree w");
    check_cuda(cudaFree(d_rhs), "cudaFree rhs");
    check_cuda(cudaFree(d_q), "cudaFree q");
    MPI_Barrier(b.comm);
    if (rank == 0)
        std::printf("INIT PASS M=%d N=%d processes=%d\n", g.M, g.N, processes);
    MPI_Comm_free(&b.comm);
    MPI_Finalize();
    return 0;
}
