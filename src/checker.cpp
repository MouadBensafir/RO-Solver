#include "checker.hpp"

#include <stdexcept>

namespace kiro {

namespace {

using std::to_string;

// Contraintes C1 à C11 sur un couple (x, y) donné.
void check_state(const Instance& I, const std::vector<i64>& x, const std::vector<Reuse>& y, int s,
                 std::vector<Violation>& out) {
    auto fail = [&](const char* code, const std::string& detail) { out.push_back({code, s, detail}); };

    for (std::size_t r = 0; r < x.size(); ++r)
        if (x[r] < 0) fail("C1", "x négatif, route " + to_string(r));
    for (const Reuse& u : y)
        if (u.n < 0) fail("C1", "y négatif, " + to_string(u.from) + " -> " + to_string(u.to));

    for (std::size_t f = 0; f < I.flows.size(); ++f) {
        i64 sum = 0;
        int used = 0;
        for (int r : I.flows[f].routes) {
            sum += x[r];
            used += x[r] > 0;
        }
        if (sum != I.flows[f].n)
            fail("C2", "flux " + to_string(f) + " : " + to_string(sum) + " au lieu de " + to_string(I.flows[f].n));
        if (used > 2) fail("C3", "flux " + to_string(f) + " : " + to_string(used) + " routes");
    }

    std::vector<i64> supplied(I.routes.size(), 0), received(I.routes.size(), 0), reused(I.sites.size(), 0);
    for (const Reuse& u : y) {
        if (u.n == 0) continue;
        supplied[u.from] += u.n;
        received[u.to] += u.n;
        reused[I.flows[I.routes[u.from].flow].t_arr] += u.n;
        if (!I.compatible(u.from, u.to))
            fail("C6", "réutilisation incompatible " + to_string(u.from) + " -> " + to_string(u.to));
    }
    for (std::size_t r = 0; r < x.size(); ++r) {
        if (supplied[r] > x[r])
            fail("C4", "route " + to_string(r) + " fournit " + to_string(supplied[r]) + " > " + to_string(x[r]));
        if (received[r] > x[r])
            fail("C5", "route " + to_string(r) + " reçoit " + to_string(received[r]) + " > " + to_string(x[r]));
    }
    for (std::size_t t = 0; t < I.sites.size(); ++t)
        if (reused[t] > I.sites[t].reutil)
            fail("C7", "site " + to_string(t) + " : " + to_string(reused[t]) + " > " + to_string(I.sites[t].reutil));

    std::vector<i64> handled(I.ports.size(), 0), load(I.carriers.size(), 0);
    for (std::size_t r = 0; r < x.size(); ++r) {
        handled[I.routes[r].p_dep] += x[r];
        handled[I.routes[r].p_arr] += x[r];  // compte double si même port aux deux bouts
        load[I.routes[r].carrier] += x[r];
    }
    for (std::size_t p = 0; p < I.ports.size(); ++p)
        if (handled[p] > I.ports[p].manut)
            fail("C8", "port " + to_string(p) + " : " + to_string(handled[p]) + " > " + to_string(I.ports[p].manut));
    for (std::size_t m = 0; m < I.carriers.size(); ++m) {
        const Carrier& c = I.carriers[m];
        if (load[m] > c.trans)
            fail("C9", "compagnie " + to_string(m) + " : " + to_string(load[m]) + " > " + to_string(c.trans));
        if (load[m] > 0 && load[m] < c.min_load)
            fail("C11", "compagnie " + to_string(m) + " : " + to_string(load[m]) + " < " + to_string(c.min_load));
    }
}

// e[m][t] = 1 si la compagnie m échange des conteneurs avec le site t.
std::vector<std::vector<char>> exchanges(const Instance& I, const std::vector<i64>& x) {
    std::vector<std::vector<char>> e(I.carriers.size(), std::vector<char>(I.sites.size(), 0));
    for (std::size_t r = 0; r < x.size(); ++r) {
        if (x[r] <= 0) continue;
        const Flow& f = I.flows[I.routes[r].flow];
        e[I.routes[r].carrier][f.t_dep] = 1;
        e[I.routes[r].carrier][f.t_arr] = 1;
    }
    return e;
}

// Reroutage automatique (section 3 de la formalisation).
std::vector<i64> reroute(const Instance& I, const std::vector<i64>& x, const Scenario& sc, int s,
                         std::vector<Violation>& out) {
    std::vector<i64> xs = x;
    for (std::size_t f = 0; f < I.flows.size(); ++f) {
        std::vector<int> used, alive;
        for (int r : I.flows[f].routes) {
            if (x[r] <= 0) continue;
            used.push_back(r);
            if (!sc.down[r]) alive.push_back(r);
        }
        if (alive.size() == used.size()) continue;
        for (int r : used)
            if (sc.down[r]) xs[r] = 0;
        if (alive.empty())
            out.push_back({"REROUTE", s, "flux " + to_string(f) + " : toutes ses routes tombent"});
        else if (used.size() == 2)
            xs[alive[0]] = I.flows[f].n;
    }
    return xs;
}

}  // namespace

Report check(const Instance& I, const Solution& sol) {
    if (sol.x.size() != I.routes.size()) throw std::invalid_argument("x : une valeur par route attendue");
    Report report;
    check_state(I, sol.x, sol.y, -1, report.violations);

    for (std::size_t s = 0; s < I.scenarios.size(); ++s) {
        const Scenario& sc = I.scenarios[s];
        const int id = static_cast<int>(s);
        const std::vector<i64> xs = reroute(I, sol.x, sc, id, report.violations);
        std::vector<Reuse> ys;
        for (const Reuse& u : sol.y)
            if (!sc.down[u.from] && !sc.down[u.to]) ys.push_back(u);
        check_state(I, xs, ys, id, report.violations);

        ScenarioCost cost;
        for (std::size_t r = 0; r < xs.size(); ++r) cost.transport += I.routes[r].kappa * xs[r];
        for (const Reuse& u : ys) cost.savings += (I.routes[u.from].b + I.routes[u.to].a) * u.n;

        const auto e = exchanges(I, xs);
        for (std::size_t m = 0; m < I.carriers.size(); ++m) {
            int count = 0;
            for (char used : e[m]) count += used;
            cost.fixed += I.carriers[m].fixed_cost * count;
            if (count > I.carriers[m].max_sites)
                report.violations.push_back({"C10", id,
                                             "compagnie " + to_string(m) + " : " + to_string(count) + " sites > " +
                                                 to_string(I.carriers[m].max_sites)});
        }
        report.costs.push_back(cost);
        if (cost.total() > report.costs[report.worst].total()) report.worst = id;
    }
    return report;
}

}  // namespace kiro
