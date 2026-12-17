// Задание 1. Ларионов Никита Сергеевич, группа 614, вариант 20. OpenMP.
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "affinity.h"

const double x_min = -1.1, x_max = 1.1, y_min = -0.1, y_max = 1.2;
const double x_join = 1.0 / std::sqrt(5.0);
const double delta = 1e-9;
const int fixed_steps = 20;  // Считаем только принятые шаги PCG.

struct Grid {
    int M, N, width, node_count, unknowns;
    double hx, hy, cell_area, cx, cy, penalty;
};

struct Result {
    int iterations, attempts, restarts;
    double step_norm;
    bool small_step;
    double precondition, rz, direction, apply, pap, update, energy, restore;
};

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

int read_size(const char* text) {
    std::istringstream input(text);
    int size;
    char extra;
    if (!(input >> size) || input.get(extra) || size < 2 || size == INT_MAX)
        throw std::runtime_error("M and N must be integers in [2, INT_MAX)");
    return size;
}

Grid make_grid(int M, int N) {
    const int width = M + 1;
    if (width > INT_MAX / (N + 1))
        throw std::runtime_error("Too many grid nodes for int indices");
    const double hx = (x_max - x_min) / M, hy = (y_max - y_min) / N;
    const double h = std::max(hx, hy);
    const double epsilon = h * h;
    return {M, N, width, width * (N + 1), (M - 1) * (N - 1),
            hx, hy, hx * hy, 1.0 / (hx * hx), 1.0 / (hy * hy),
            1.0 / (epsilon * epsilon)};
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

void build_system(const Grid& g, std::vector<double>& q, std::vector<double>& rhs) {
    for (int j = 1; j < g.N; ++j) {
        const double y = y_min + j * g.hy;
        for (int i = 1; i < g.M; ++i) {
            const double x = x_min + i * g.hx;
            const int k = j * g.width + i;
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

double A_at_node(const Grid& g, double q, const std::vector<double>& u, int k) {
    return diagonal(g, q) * u[k]
           - g.cx * (u[k - 1] + u[k + 1])
           - g.cy * (u[k - g.width] + u[k + g.width]);
}

void apply_A(const Grid& g, const std::vector<double>& q,
             const std::vector<double>& u, std::vector<double>& au) {
    #pragma omp parallel for collapse(2)
    for (int j = 1; j < g.N; ++j)
        for (int i = 1; i < g.M; ++i) {
            const int k = j * g.width + i;
            au[k] = A_at_node(g, q[k], u, k);
        }
}

double dot(const Grid& g, const std::vector<double>& u, const std::vector<double>& v) {
    double sum = 0;
    #pragma omp parallel for collapse(2) reduction(+:sum)
    for (int j = 1; j < g.N; ++j)
        for (int i = 1; i < g.M; ++i) {
            const int k = j * g.width + i;
            sum += u[k] * v[k];
        }
    return g.cell_area * sum;
}

void precondition(const Grid& g, const std::vector<double>& q,
                  const std::vector<double>& r, std::vector<double>& z) {
    #pragma omp parallel for collapse(2)
    for (int j = 1; j < g.N; ++j)
        for (int i = 1; i < g.M; ++i) {
            const int k = j * g.width + i;
            z[k] = r[k] / diagonal(g, q[k]);
        }
}

// J(w + s) - J(w) = (s, Aw - B) + (s, As) / 2.
double energy_change(const Grid& g, const std::vector<double>& q,
                     const std::vector<double>& rhs, const std::vector<double>& w,
                     const std::vector<double>& step) {
    double sum = 0;
    #pragma omp parallel for collapse(2) reduction(+:sum)
    for (int j = 1; j < g.N; ++j)
        for (int i = 1; i < g.M; ++i) {
            const int k = j * g.width + i;
            const double aw_minus_rhs = A_at_node(g, q[k], w, k) - rhs[k];
            const double a_step = A_at_node(g, q[k], step, k);
            sum += step[k] * (aw_minus_rhs + 0.5 * a_step);
        }
    const double delta_J = g.cell_area * sum;
    if (!std::isfinite(delta_J)) throw std::runtime_error("Nonfinite change of J");
    return delta_J;
}

// w начинается с нуля. Рабочие векторы хранят нули на рамке.
Result solve(const Grid& g, const std::vector<double>& q, const std::vector<double>& rhs,
             std::vector<double>& w) {
    std::vector<double> r = rhs;
    std::vector<double> z(g.node_count), p(g.node_count), ap(g.node_count), new_w(g.node_count), step(g.node_count);
    Result result = {};
    double previous_rho = 0;
    while (result.attempts < g.unknowns && result.iterations < fixed_steps) {
        ++result.attempts;
        auto start = Clock::now();
        precondition(g, q, r, z);
        result.precondition += elapsed(start);
        start = Clock::now();
        const double rho = dot(g, r, z);
        result.rz += elapsed(start);
        if (rho == 0) break;
        if (rho < 0 || !std::isfinite(rho))
            throw std::runtime_error("Invalid (r, z)");

        start = Clock::now();
        if (previous_rho == 0) {
            p = z;
        } else {
            const double beta = rho / previous_rho;
            if (!std::isfinite(beta)) throw std::runtime_error("Invalid PCG beta");
            #pragma omp parallel for collapse(2)
            for (int j = 1; j < g.N; ++j)
                for (int i = 1; i < g.M; ++i) {
                    const int k = j * g.width + i;
                    p[k] = z[k] + beta * p[k];
                }
        }

        result.direction += elapsed(start);
        start = Clock::now();
        apply_A(g, q, p, ap);
        result.apply += elapsed(start);
        start = Clock::now();
        const double pAp = dot(g, ap, p);
        result.pap += elapsed(start);
        if (!(pAp > 0) || !std::isfinite(pAp))
            throw std::runtime_error("Invalid (Ap, p)");
        const double alpha = rho / pAp;
        if (!(alpha > 0) || !std::isfinite(alpha))
            throw std::runtime_error("Invalid PCG alpha");

        start = Clock::now();
        double step_sum = 0;
        #pragma omp parallel for collapse(2) reduction(+:step_sum)
        for (int j = 1; j < g.N; ++j)
            for (int i = 1; i < g.M; ++i) {
                const int k = j * g.width + i;
                new_w[k] = w[k] + alpha * p[k];
                r[k] -= alpha * ap[k];
                step[k] = new_w[k] - w[k];
                step_sum += step[k] * step[k];
            }
        result.update += elapsed(start);
        const double step_norm = std::sqrt(g.cell_area * step_sum);
        if (!std::isfinite(step_norm)) throw std::runtime_error("Nonfinite step norm");
        if (step_norm == 0) break;

        start = Clock::now();
        const double dJ = energy_change(g, q, rhs, w, step);
        result.energy += elapsed(start);
        if (dJ > 0) {
            start = Clock::now();
            // Сохраняем w и возвращаемся к направлению p = z.
            apply_A(g, q, w, r);
            for (int k = 0; k < g.node_count; ++k) r[k] = rhs[k] - r[k];
            result.restore += elapsed(start);
            previous_rho = 0;
            ++result.restarts;
            continue;
        }
        w.swap(new_w);
        ++result.iterations;
        result.step_norm = step_norm;
        result.small_step = step_norm < delta;
        if (result.small_step) break;
        previous_rho = rho;
    }
    return result;
}

void write_csv(const Grid& g, const std::vector<double>& w, const char* path) {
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
    if (!file) throw std::runtime_error("Cannot write solution CSV");
}

int main(int argc, char** argv) {
    const auto program_start = Clock::now();
    if (argc != 3 && argc != 4) {
        std::cerr << "Usage: solver_omp M N [solution.csv]\n";
        return 1;
    }
    try {
        const Grid g = make_grid(read_size(argv[1]), read_size(argv[2]));
        std::vector<double> q(g.node_count), rhs(g.node_count), w(g.node_count);
        build_system(g, q, rhs);
        const auto start = Clock::now();
        const Result result = solve(g, q, rhs, w);
        const auto end = Clock::now();
        const double init_seconds = std::chrono::duration<double>(start - program_start).count();
        const double solve_seconds = std::chrono::duration<double>(end - start).count();
        std::vector<double> aw(g.node_count);
        const auto final_apply = Clock::now();
        apply_A(g, q, w, aw);
        const auto final_dots = Clock::now();
        const double J_true = 0.5 * dot(g, aw, w) - dot(g, rhs, w);
        const double final_dots_seconds = elapsed(final_dots);
        double residual2 = 0;
        bool exact = true;
        for (int k = 0; k < g.node_count; ++k) {
            const double residual = rhs[k] - aw[k];
            residual2 += residual * residual;
            if (residual != 0) exact = false;
        }
        const double residual = std::sqrt(g.cell_area * residual2);
        if (!std::isfinite(residual) || !std::isfinite(J_true))
            throw std::runtime_error("Nonfinite final diagnostics");
        const bool complete = result.iterations == fixed_steps;
        const char* status;
        if (complete) status = "fixed_steps";
        else if (result.small_step) status = "early_stop";
        else if (exact) status = "exact_residual";
        else if (result.iterations + result.restarts == g.unknowns) status = "iteration_limit";
        else status = "stagnation";
        const double finish_seconds = elapsed(end);
        if (argc == 4) write_csv(g, w, argv[3]);
        std::cout << std::setprecision(17)
                  << "M=" << g.M << "\nN=" << g.N << "\nstatus=" << status
                  << "\niterations=" << result.iterations << "\nattempts=" << result.attempts
                  << "\nrestarts=" << result.restarts
                  << "\nstep_norm=" << result.step_norm << "\ntrue_residual=" << residual
                  << "\nJ_true=" << J_true << "\nsolve_seconds=" << solve_seconds << '\n';
        std::cout << "init_seconds=" << init_seconds << "\nfinish_seconds=" << finish_seconds
                  << "\nprecondition_seconds=" << result.precondition << "\nrz_seconds=" << result.rz
                  << "\ndirection_seconds=" << result.direction << "\napply_seconds=" << result.apply
                  << "\npap_seconds=" << result.pap << "\nupdate_seconds=" << result.update
                  << "\nenergy_seconds=" << result.energy << "\nrestore_seconds=" << result.restore
                  << "\nfinal_apply_seconds=" << std::chrono::duration<double>(final_dots - final_apply).count()
                  << "\nfinal_dots_seconds=" << final_dots_seconds << '\n';
        std::cout << "total_seconds=" << elapsed(program_start) << '\n';
        check_affinity(0);
        return complete ? 0 : 2;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
