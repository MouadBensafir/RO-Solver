#include "reuse.hpp"

#include <algorithm>
#include <cmath>

#include "checker.hpp"
#include "lp.hpp"

namespace kiro {

namespace {

struct Arc {
    int from, to, site;
    i64 gain, n = 0;
    std::vector<char> alive;  // par scénario
};

struct Problem {
    std::vector<Arc> arcs;
    std::vector<double> cost;  // coût de chaque scénario sans réutilisation
    std::vector<i64> supply, demand, room;
};

constexpr i64 kChunk = 4;
constexpr double kTemperature = 5e4;  // USD : étale l'attention sur les scénarios proches du pire

Problem build(const Instance& I, const std::vector<i64>& x) {
    const std::size_t S = I.scenarios.size();
    Problem p;
    for (const ScenarioCost& c : check(I, {x, {}}).costs) p.cost.push_back(static_cast<double>(c.total()));
    std::vector<int> used;
    for (std::size_t r = 0; r < x.size(); ++r)
        if (x[r] > 0) used.push_back(static_cast<int>(r));
    for (int a : used) {
        const int site = I.flows[I.routes[a].flow].t_arr;
        if (I.sites[site].reutil == 0) continue;
        for (int b : used) {
            if (!I.compatible(a, b)) continue;
            Arc arc{a, b, site, I.routes[a].b + I.routes[b].a, 0, std::vector<char>(S)};
            for (std::size_t s = 0; s < S; ++s)
                arc.alive[s] = !I.scenarios[s].down[a] && !I.scenarios[s].down[b];
            p.arcs.push_back(std::move(arc));
        }
    }
    p.supply = x;
    p.demand = x;
    for (const Site& t : I.sites) p.room.push_back(t.reutil);
    return p;
}

void allocate(Problem& p, Arc& arc, i64 n) {
    arc.n += n;
    p.supply[arc.from] -= n;
    p.demand[arc.to] -= n;
    p.room[arc.site] -= n;
    for (std::size_t s = 0; s < p.cost.size(); ++s)
        if (arc.alive[s]) p.cost[s] -= static_cast<double>(arc.gain * n);
}

// Complète par petits lots, en favorisant les réutilisations qui survivent aux pires scénarios.
void greedy(Problem& p) {
    const std::size_t S = p.cost.size();
    std::vector<double> weight(S);
    while (true) {
        const double worst = *std::max_element(p.cost.begin(), p.cost.end());
        for (std::size_t s = 0; s < S; ++s) weight[s] = std::exp((p.cost[s] - worst) / kTemperature);
        Arc* best = nullptr;
        double best_value = 0;
        for (Arc& arc : p.arcs) {
            if (p.supply[arc.from] == 0 || p.demand[arc.to] == 0 || p.room[arc.site] == 0) continue;
            double covered = 0;
            for (std::size_t s = 0; s < S; ++s)
                if (arc.alive[s]) covered += weight[s] + 1e-3;  // départage hors pires scénarios
            const double value = covered * static_cast<double>(arc.gain);
            if (value > best_value) best_value = value, best = &arc;
        }
        if (!best) break;
        allocate(p, *best, std::min({kChunk, p.supply[best->from], p.demand[best->to], p.room[best->site]}));
    }
}

// Relaxation exacte : maximiser la baisse du pire coût, puis arrondir vers le bas.
void solve_lp(Problem& p) {
    const std::size_t S = p.cost.size();
    const double worst = *std::max_element(p.cost.begin(), p.cost.end());
    std::vector<double> b;
    for (std::size_t s = 0; s < S; ++s) b.push_back((worst - p.cost[s]) / 1000);  // en milliers d'USD

    std::vector<int> supply_row(p.supply.size(), -1), demand_row(p.demand.size(), -1), site_row(p.room.size(), -1);
    auto row = [&](std::vector<int>& index, int key, i64 capacity) {
        if (index[key] < 0) {
            index[key] = static_cast<int>(b.size());
            b.push_back(static_cast<double>(capacity));
        }
        return index[key];
    };

    std::vector<Column> columns(p.arcs.size() + 1);
    for (std::size_t j = 0; j < p.arcs.size(); ++j) {
        const Arc& arc = p.arcs[j];
        Column& c = columns[j];
        const double gain = static_cast<double>(arc.gain) / 1000;
        c.entries = {{row(supply_row, arc.from, p.supply[arc.from]), 1.0},
                     {row(demand_row, arc.to, p.demand[arc.to]), 1.0},
                     {row(site_row, arc.site, p.room[arc.site]), 1.0}};
        int alive = 0;
        for (std::size_t s = 0; s < S; ++s)
            if (arc.alive[s]) c.entries.push_back({static_cast<int>(s), -gain}), ++alive;
        c.objective = 1e-4 * gain * alive / static_cast<double>(S);  // départage
    }
    Column& z = columns.back();  // baisse du pire coût
    z.objective = 1;
    for (std::size_t s = 0; s < S; ++s) z.entries.push_back({static_cast<int>(s), 1.0});

    const std::vector<double> v = maximize(columns, b);
    for (std::size_t j = 0; j < p.arcs.size(); ++j) {
        Arc& arc = p.arcs[j];
        const i64 n = std::min({static_cast<i64>(std::floor(v[j] + 1e-5)), p.supply[arc.from], p.demand[arc.to],
                                p.room[arc.site]});
        if (n > 0) allocate(p, arc, n);
    }
}

}  // namespace

std::vector<Reuse> optimize_reuse(const Instance& I, const std::vector<i64>& x, bool exact) {
    Problem p = build(I, x);
    if (exact && !p.arcs.empty()) solve_lp(p);
    greedy(p);
    std::vector<Reuse> y;
    for (const Arc& arc : p.arcs)
        if (arc.n > 0) y.push_back({arc.from, arc.to, arc.n});
    return y;
}

}  // namespace kiro
