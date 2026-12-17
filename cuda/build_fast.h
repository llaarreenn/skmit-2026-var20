void build_system(const Grid& g, const Block& b,
                  Field& q, Field& rhs) {
    Field height(b.nx + 1);
    for (int li = 1; li <= b.nx; ++li)
        height[li] = boundary_height(x_min + (b.x_offset + li) * g.hx);

    for (int lj = 1; lj <= b.ny; ++lj) {
        const int j = b.y_offset + lj;
        const double y = y_min + j * g.hy;
        const double bottom = y - g.hy / 2, top = y + g.hy / 2;
        for (int li = 1; li <= b.nx; ++li) {
            const int i = b.x_offset + li;
            const double x = x_min + i * g.hx;
            const int k = lj * b.width + li;
            // Наклон границы по модулю не больше 2. У границы считаем площадь как обычно.
            double outside;
            if (bottom >= 0 && top < height[li] - 2 * g.hx)
                outside = 0;
            else if (top <= 0 || bottom > height[li] + 2 * g.hx)
                outside = 1;
            else
                outside = outside_fraction(x - g.hx / 2, x + g.hx / 2, bottom, top);
            q[k] = outside * g.penalty;
            rhs[k] = outside == 0 ? 1.0 : (1.0 - outside) + q[k] * std::sin(x + y);
            // Значения на внешней рамке переносим в правую часть.
            if (i == 1) rhs[k] += g.cx * std::sin(x_min + y);
            if (i == g.M - 1) rhs[k] += g.cx * std::sin(x_max + y);
            if (j == 1) rhs[k] += g.cy * std::sin(x + y_min);
            if (j == g.N - 1) rhs[k] += g.cy * std::sin(x + y_max);
        }
    }
}
