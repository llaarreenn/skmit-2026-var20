// Задание 1. Ларионов Никита Сергеевич, группа 614, вариант 20. MPI + OpenMP.
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include <mpi.h>
#include "detail.h"
#include "affinity.h"

using Field = std::vector<double>;

const double x_min = -1.1, x_max = 1.1, y_min = -0.1, y_max = 1.2;
const double x_join = 1.0 / std::sqrt(5.0);
const double delta = 1e-9;
const int fixed_steps = FIXED_STEPS;  // Считаем только принятые шаги PCG.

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
    double precondition_rz, direction, apply_pap, update, step, restore;
};

// Время внутри MPI-вызовов PCG не включает упаковку столбцов и локальные суммы.
double mpi_halo_seconds = 0, mpi_allreduce_seconds = 0;
double energy_seconds = 0;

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

void exchange_column(const Block& b, Field& u, int from, int to, int dest, int source) {
    Field column(b.ny);
    for (int j = 1; j <= b.ny; ++j) column[j - 1] = u[j * b.width + from];
    const double start = MPI_Wtime();
    MPI_Sendrecv_replace(column.data(), b.ny, MPI_DOUBLE, dest, 0, source, 0, b.comm, MPI_STATUS_IGNORE);
    mpi_halo_seconds += MPI_Wtime() - start;
    if (source != MPI_PROC_NULL)
        for (int j = 1; j <= b.ny; ++j) u[j * b.width + to] = column[j - 1];
}

void exchange_edges(const Block& b, Field& u) {
    exchange_column(b, u, 1, b.nx + 1, b.left, b.right);
    exchange_column(b, u, b.nx, 0, b.right, b.left);
    // Строки уже лежат подряд, поэтому принимаем прямо в рамку.
    const double start = MPI_Wtime();
    MPI_Sendrecv(&u[b.width + 1], b.nx, MPI_DOUBLE, b.bottom, 2,
                 &u[(b.ny + 1) * b.width + 1], b.nx, MPI_DOUBLE, b.top, 2,
                 b.comm, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&u[b.ny * b.width + 1], b.nx, MPI_DOUBLE, b.top, 3,
                 &u[1], b.nx, MPI_DOUBLE, b.bottom, 3,
                 b.comm, MPI_STATUS_IGNORE);
    mpi_halo_seconds += MPI_Wtime() - start;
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

double global_product(const Grid& g, const Block& b, double local_sum) {
    double sum;
    const double start = MPI_Wtime();
    MPI_Allreduce(&local_sum, &sum, 1, MPI_DOUBLE, MPI_SUM, b.comm);
    mpi_allreduce_seconds += MPI_Wtime() - start;
    return g.cell_area * sum;
}

// J(w + s) - J(w) = (s, Aw - B) + (s, As) / 2.
double energy_change(const Grid& g, const Block& b, const Field& q,
                     const Field& rhs, const Field& w,
                     const Field& step, double& step_norm) {
    const double start = MPI_Wtime();
    double step_sum = 0, energy_sum = 0;
    #pragma omp parallel for reduction(+:step_sum,energy_sum)
    for (int j = 1; j <= b.ny; ++j)
        for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
            const double aw_minus_rhs = A_at_node(g, q[k], w, k, b.width) - rhs[k];
            const double a_step = A_at_node(g, q[k], step, k, b.width);
            step_sum += step[k] * step[k];
            energy_sum += step[k] * (aw_minus_rhs + 0.5 * a_step);
        }
    double local[2] = {step_sum, energy_sum}, global[2];
    energy_seconds += MPI_Wtime() - start;
    const double reduce_start = MPI_Wtime();
    MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_SUM, b.comm);
    mpi_allreduce_seconds += MPI_Wtime() - reduce_start;
    step_norm = std::sqrt(g.cell_area * global[0]);
    return g.cell_area * global[1];
}

Result solve(const Grid& g, const Block& b, const Field& q, const Field& rhs, Field& w) {
    Field r = rhs, z(b.node_count), p(b.node_count), ap(b.node_count);
    Field new_w(b.node_count), step(b.node_count);
    Result result = {};
    double previous_rho = 0;
    while (result.attempts < g.unknowns && result.iterations < fixed_steps) {
        ++result.attempts;
        double start = MPI_Wtime();
        double rz = 0;
        // Рамка r и z всегда нулевая и не даёт вклада в (r,z).
        #pragma omp parallel for reduction(+:rz)
        for (int k = 0; k < b.node_count; ++k) {
            z[k] = r[k] / diagonal(g, q[k]);
            rz += r[k] * z[k];
        }
        result.precondition_rz += MPI_Wtime() - start;
        const double rho = global_product(g, b, rz);
        if (!(rho > 0)) break;
        start = MPI_Wtime();
        if (previous_rho == 0) p = z;
        else {
            const double beta = rho / previous_rho;
            #pragma omp parallel for
            for (int k = 0; k < b.node_count; ++k) p[k] = z[k] + beta * p[k];
        }
        result.direction += MPI_Wtime() - start;
        exchange_edges(b, p);
        start = MPI_Wtime();
        double ap_p = 0;
        #pragma omp parallel for reduction(+:ap_p)
        for (int j = 1; j <= b.ny; ++j)
            for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
                ap[k] = A_at_node(g, q[k], p, k, b.width);
                ap_p += ap[k] * p[k];
            }
        result.apply_pap += MPI_Wtime() - start;
        const double pAp = global_product(g, b, ap_p);
        if (!(pAp > 0)) break;
        const double alpha = rho / pAp;
        start = MPI_Wtime();
        #pragma omp parallel for
        for (int j = 1; j <= b.ny; ++j)
            for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
                new_w[k] = w[k] + alpha * p[k];
                r[k] -= alpha * ap[k];
            }
        result.update += MPI_Wtime() - start;
        exchange_edges(b, new_w);
        start = MPI_Wtime();
        #pragma omp parallel for
        for (int k = 0; k < b.node_count; ++k) step[k] = new_w[k] - w[k];
        result.step += MPI_Wtime() - start;
        double norm;
        const double dJ = energy_change(g, b, q, rhs, w, step, norm);
        if (norm == 0 || !std::isfinite(norm) || !std::isfinite(dJ)) break;
        if (dJ > 0) {
            start = MPI_Wtime();
            #pragma omp parallel for
            for (int j = 1; j <= b.ny; ++j)
                for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k)
                    r[k] = rhs[k] - A_at_node(g, q[k], w, k, b.width);
            result.restore += MPI_Wtime() - start;
            previous_rho = 0;
            ++result.restarts;
            continue;
        }
        w.swap(new_w);
        ++result.iterations;
        result.step_norm = norm;
        if (norm < delta) break;
        previous_rho = rho;
    }
    return result;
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
    int provided;
    p8::begin();
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    p8::init = p8::elapsed();
    int rank, processes;
    p8::begin();
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &processes);
    p8::world_query = p8::elapsed();
    if (provided < MPI_THREAD_FUNNELED) {
        std::cerr << "MPI_THREAD_FUNNELED is required\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    if (argc != 3 && argc != 4) {
        if (rank == 0) std::cerr << "Usage: solver_hybrid M N [solution.csv]\n";
        MPI_Finalize();
        return 1;
    }
    const Grid g = make_grid(std::atoi(argv[1]), std::atoi(argv[2]));
    Block b;
    if (!make_block(g, rank, processes, b)) {
        if (rank == 0) std::cerr << "No suitable process grid\n";
        MPI_Finalize();
        return 1;
    }
    Field q(b.node_count), rhs(b.node_count), w(b.node_count);
    p8::begin();
    build_system(g, b, q, rhs);
    p8::build = p8::elapsed();
    p8::begin();
    MPI_Barrier(b.comm);
    p8::barrier = p8::elapsed();
    const double init_seconds = std::chrono::duration<double>(Clock::now() - program_start).count();
    const double start = MPI_Wtime();
    const Result result = solve(g, b, q, rhs, w);
    const double end = MPI_Wtime();

    // Истинная невязка и J считаются по принятому w после остановки таймера.
    p8::begin();
    double local[3] = {}, total[3];
    for (int j = 1; j <= b.ny; ++j)
        for (int k = j * b.width + 1; k <= j * b.width + b.nx; ++k) {
            const double aw = A_at_node(g, q[k], w, k, b.width);
            const double r = rhs[k] - aw;
            local[0] += r * r;
            local[1] += (0.5 * aw - rhs[k]) * w[k];
            if (r != 0) local[2] = 1;  // Есть ненулевая компонента истинной невязки.
        }
    p8::check = p8::elapsed();
    p8::begin();
    MPI_Allreduce(local, total, 3, MPI_DOUBLE, MPI_SUM, b.comm);
    p8::final_reduce = p8::elapsed();
    const double residual = std::sqrt(g.cell_area * total[0]);
    const double J_true = g.cell_area * total[1];
    const bool complete = result.iterations == fixed_steps
                          && std::isfinite(residual) && std::isfinite(J_true);
    const double finish_seconds = MPI_Wtime() - end;
    const double times[] = {init_seconds, end - start, finish_seconds, mpi_halo_seconds,
                            mpi_allreduce_seconds, result.precondition_rz, result.direction,
                            result.apply_pap, result.update, result.step, energy_seconds, result.restore};
    double longest[12];
    p8::begin();
    MPI_Reduce(times, longest, 12, MPI_DOUBLE, MPI_MAX, 0, b.comm);
    p8::reduce = p8::elapsed();
    if (argc == 4) save_field(g, b, w, rank, processes, argv[3]);
    if (rank == 0)
        std::cout << std::setprecision(17)
                  << "M=" << g.M << "\nN=" << g.N << "\nprocesses=" << processes
                  << "\nstatus=" << (complete ? "fixed_steps" : "incomplete")
                  << "\niterations=" << result.iterations << "\nattempts=" << result.attempts
                  << "\nrestarts=" << result.restarts
                  << "\nstep_norm=" << result.step_norm
                  << "\ntrue_residual=" << residual << "\nJ_true=" << J_true
                  << "\ninit_seconds=" << longest[0] << "\nsolve_seconds=" << longest[1]
                  << "\nfinish_seconds=" << longest[2] << "\nmpi_halo_seconds=" << longest[3]
                  << "\nmpi_allreduce_seconds=" << longest[4] << "\nprecondition_rz_seconds=" << longest[5]
                  << "\ndirection_seconds=" << longest[6] << "\napply_pap_seconds=" << longest[7]
                  << "\nupdate_seconds=" << longest[8] << "\nstep_seconds=" << longest[9]
                  << "\nenergy_seconds=" << longest[10] << "\nrestore_seconds=" << longest[11] << '\n';
    p8::begin();
    MPI_Comm_free(&b.comm);
    p8::comm_free = p8::elapsed();
    p8::begin();
    MPI_Finalize();
    p8::finalize = p8::elapsed();
    const double seconds = std::chrono::duration<double>(Clock::now() - program_start).count();
    std::printf("rank_%d_total_seconds=%.17g\n", rank, seconds);
    p8::print(rank, mpi_halo_seconds, mpi_allreduce_seconds);
    check_affinity(rank);
    return complete ? 0 : 2;
}
