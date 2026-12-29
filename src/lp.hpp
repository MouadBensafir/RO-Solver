#pragma once
// Petit simplexe dense : max c.v sous A v <= b, v >= 0, avec b >= 0.
#include <vector>

namespace kiro {

// Les colonnes de A sont données creuses : (ligne, coefficient).
struct Column {
    double objective = 0;
    std::vector<std::pair<int, double>> entries;
};

// Renvoie v (optimale, ou la meilleure atteinte à la limite de pivots).
std::vector<double> maximize(const std::vector<Column>& columns, std::vector<double> b);

}  // namespace kiro
