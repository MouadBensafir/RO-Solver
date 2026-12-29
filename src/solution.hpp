#pragma once
// Solution (x, y) et son format JSON officiel.
#include "instance.hpp"

namespace kiro {

struct Reuse {
    int from = 0, to = 0;
    i64 n = 0;
};

struct Solution {
    std::vector<i64> x;  // un entier par route
    std::vector<Reuse> y;
};

// Lecture stricte : entiers > 0, identifiants valides, aucun doublon.
Solution parse_solution(const Instance& I, const nlohmann::json& j);
Solution load_solution(const Instance& I, const std::string& path);
nlohmann::json to_json(const Solution& sol);
void save_solution(const Solution& sol, const std::string& path);

}  // namespace kiro
