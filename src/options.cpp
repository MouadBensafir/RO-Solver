#include "options.hpp"

#include <algorithm>
#include <fstream>
#include <stdexcept>

namespace kiro {

Options build_options(const Instance& I, std::uint64_t banned, const std::vector<char>& open) {
    const std::size_t S = I.scenarios.size();
    if (S > 64) throw std::runtime_error("plus de 64 scénarios : non géré");
    Options o;
    o.down.assign(I.routes.size(), 0);
    for (std::size_t s = 0; s < S; ++s) {
        for (int r : I.scenarios[s].routes) o.down[r] |= std::uint64_t{1} << s;
        if (I.scenarios[s].routes.empty()) o.nominal = static_cast<int>(s);
    }

    for (const Flow& f : I.flows) {
        std::vector<int> routes;
        for (int r : f.routes) {
            const int m = I.routes[r].carrier;
            const std::size_t T = I.sites.size();
            if (m != I.spot_carrier) {
                if (m < 64 && ((banned >> m) & 1)) continue;
                if (!open.empty() && !(open[m * T + f.t_dep] && open[m * T + f.t_arr])) continue;
            }
            routes.push_back(r);
        }
        std::sort(routes.begin(), routes.end(),
                  [&](int a, int b) { return I.routes[a].kappa < I.routes[b].kappa; });

        // Coût moyen par conteneur quand presque tout est mis sur la route la moins chère.
        std::vector<std::pair<i64, Pair>> ranked;
        for (std::size_t i = 0; i < routes.size(); ++i) {
            const int a = routes[i];
            if (o.safe(a, -1)) ranked.push_back({I.routes[a].kappa * static_cast<i64>(S), {a, -1}});
            if (f.n < 2) continue;
            for (std::size_t j = i + 1; j < routes.size(); ++j) {
                const int b = routes[j];
                if (!o.safe(a, b)) continue;
                const i64 failed = __builtin_popcountll(o.down[a]);
                ranked.push_back(
                    {I.routes[a].kappa * (static_cast<i64>(S) - failed) + I.routes[b].kappa * failed, {a, b}});
            }
        }
        std::stable_sort(ranked.begin(), ranked.end(),
                         [](const auto& l, const auto& r) { return l.first < r.first; });
        std::vector<Pair> pairs;
        for (const auto& p : ranked) pairs.push_back(p.second);
        o.by_kappa.push_back(std::move(routes));
        o.pairs.push_back(std::move(pairs));
    }
    return o;
}

std::vector<char> load_open(const Instance& I, const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("impossible d'ouvrir " + path);
    std::vector<char> open(I.carriers.size() * I.sites.size(), 0);
    int m = 0, t = 0;
    double value = 0;
    while (in >> m >> t >> value)
        if (t >= 0 && value > 0.5 && m >= 0 && m < static_cast<int>(I.carriers.size()) &&
            t < static_cast<int>(I.sites.size()))
            open[m * I.sites.size() + t] = 1;
    return open;
}

}  // namespace kiro
