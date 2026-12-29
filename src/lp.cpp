#include "lp.hpp"

#include <cstddef>

namespace kiro {

std::vector<double> maximize(const std::vector<Column>& columns, std::vector<double> b) {
    const std::size_t m = b.size(), n = columns.size(), width = n + m;
    std::vector<double> tableau(m * width, 0), reduced(width, 0);
    std::vector<std::size_t> basis(m);
    for (std::size_t j = 0; j < n; ++j) {
        reduced[j] = columns[j].objective;
        for (const auto& [row, value] : columns[j].entries) tableau[row * width + j] = value;
    }
    for (std::size_t i = 0; i < m; ++i) {
        tableau[i * width + n + i] = 1;
        basis[i] = n + i;
        b[i] += 1e-7 * static_cast<double>(i + 1);  // perturbation contre la dégénérescence
    }

    std::vector<std::size_t> nonzero;
    for (std::size_t pivot = 0; pivot < 20 * m + 1000; ++pivot) {
        std::size_t enter = width;
        double best = 1e-7;
        for (std::size_t j = 0; j < width; ++j)
            if (reduced[j] > best) best = reduced[j], enter = j;
        if (enter == width) break;

        std::size_t leave = m;
        double ratio = 0;
        for (std::size_t i = 0; i < m; ++i) {
            const double a = tableau[i * width + enter];
            if (a > 1e-9 && (leave == m || b[i] / a < ratio)) leave = i, ratio = b[i] / a;
        }
        if (leave == m) break;  // non borné : impossible pour nos problèmes

        double* row = &tableau[leave * width];
        const double scale = 1 / row[enter];
        nonzero.clear();
        for (std::size_t j = 0; j < width; ++j)
            if (row[j] != 0) row[j] *= scale, nonzero.push_back(j);
        b[leave] *= scale;
        for (std::size_t i = 0; i < m; ++i) {
            const double factor = tableau[i * width + enter];
            if (i == leave || factor == 0) continue;
            for (std::size_t j : nonzero) tableau[i * width + j] -= factor * row[j];
            b[i] -= factor * b[leave];
        }
        const double factor = reduced[enter];
        for (std::size_t j : nonzero) reduced[j] -= factor * row[j];
        basis[leave] = enter;
    }

    std::vector<double> v(n, 0);
    for (std::size_t i = 0; i < m; ++i)
        if (basis[i] < n) v[basis[i]] = b[i];
    return v;
}

}  // namespace kiro
