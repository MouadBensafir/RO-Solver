#pragma once
// Choix des réutilisations y pour une répartition x donnée.
#include "solution.hpp"

namespace kiro {

// exact = false : glouton seul (rapide). exact = true : programme linéaire, arrondi,
// puis glouton pour compléter.
std::vector<Reuse> optimize_reuse(const Instance& I, const std::vector<i64>& x, bool exact = true);

}  // namespace kiro
