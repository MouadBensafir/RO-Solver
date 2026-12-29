#pragma once
// Vérificateur de référence : applique le sujet à la lettre, scénario par scénario,
// sans aucune simplification ni état incrémental. Il sert à contrôler tout le reste.
#include "solution.hpp"

namespace kiro {

struct Violation {
    std::string code;  // "C1".."C11" (formalisation, section 5) ou "REROUTE"
    int scenario;      // -1 pour la solution nominale avant reroutage
    std::string detail;
};

struct ScenarioCost {
    i64 transport = 0, savings = 0, fixed = 0;
    i64 total() const { return transport - savings + fixed; }
};

struct Report {
    std::vector<Violation> violations;
    std::vector<ScenarioCost> costs;  // un par scénario
    int worst = 0;                    // scénario de coût maximal

    bool feasible() const { return violations.empty(); }
    i64 objective() const { return costs[worst].total(); }
};

// sol.x doit contenir exactement un entier par route de l'instance.
Report check(const Instance& I, const Solution& sol);

}  // namespace kiro
