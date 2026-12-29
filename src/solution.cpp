#include "solution.hpp"

#include <fstream>
#include <set>
#include <stdexcept>

namespace kiro {

using nlohmann::json;

namespace {

constexpr i64 kMaxValue = 1'000'000'000;  // évite tout débordement dans les sommes

i64 integer_field(const json& entry, const char* key, i64 lo, i64 hi) {
    const json& v = entry.at(key);
    if (!v.is_number_integer()) throw std::runtime_error(std::string("champ non entier : ") + key);
    const i64 value = v.get<i64>();
    if (value < lo || value > hi)
        throw std::runtime_error(std::string("valeur hors bornes pour ") + key + " : " + std::to_string(value));
    return value;
}

}  // namespace

Solution parse_solution(const Instance& I, const json& j) {
    const i64 last = static_cast<i64>(I.routes.size()) - 1;
    Solution sol;
    sol.x.assign(I.routes.size(), 0);
    std::set<int> routes_seen;
    for (const json& e : j.at("x")) {
        const int r = static_cast<int>(integer_field(e, "route", 0, last));
        if (!routes_seen.insert(r).second) throw std::runtime_error("route répétée dans x : " + std::to_string(r));
        sol.x[r] = integer_field(e, "n", 1, kMaxValue);
    }
    std::set<std::pair<int, int>> pairs_seen;
    for (const json& e : j.at("y")) {
        const int from = static_cast<int>(integer_field(e, "from", 0, last));
        const int to = static_cast<int>(integer_field(e, "to", 0, last));
        if (!pairs_seen.insert({from, to}).second)
            throw std::runtime_error("couple répété dans y : " + std::to_string(from) + " -> " + std::to_string(to));
        sol.y.push_back({from, to, integer_field(e, "n", 1, kMaxValue)});
    }
    return sol;
}

Solution load_solution(const Instance& I, const std::string& path) { return parse_solution(I, read_json_file(path)); }

json to_json(const Solution& sol) {
    json x = json::array();
    for (std::size_t r = 0; r < sol.x.size(); ++r)
        if (sol.x[r] != 0) x.push_back({{"route", r}, {"n", sol.x[r]}});
    json y = json::array();
    for (const Reuse& u : sol.y)
        if (u.n != 0) y.push_back({{"from", u.from}, {"to", u.to}, {"n", u.n}});
    return {{"x", x}, {"y", y}};
}

void save_solution(const Solution& sol, const std::string& path) {
    std::ofstream out(path);
    out << to_json(sol).dump(1) << '\n';
    if (!out) throw std::runtime_error("impossible d'écrire " + path);
}

}  // namespace kiro
