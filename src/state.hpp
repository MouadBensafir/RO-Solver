#pragma once
// État incrémental : charges, coûts et dépassements de chaque scénario.
// La réutilisation est estimée : par site et compagnie, min(arrivées, départs) survivants.
#include "options.hpp"

namespace kiro {

struct Weights {  // pénalités par unité de dépassement
    double port = 2000, cap = 2000, min = 1000, sites = 200000;
    double reuse = 1.0;  // part retenue des économies estimées
    double scale = 1.0;  // durcit toutes les pénalités en fin de recherche
    const double* offset = nullptr;  // correction par scénario de l'estimation (USD)
};

struct Totals {
    i64 transport = 0, fixed = 0, reuse = 0;
    i64 over_port = 0, over_cap = 0, under_min = 0, over_sites = 0;
};

class State {
public:
    State(const Instance& I, const Options& o, bool by_value = false);

    // sign = +1 ajoute le flux avec ce choix, -1 le retire.
    void apply(int flow, const Choice& c, int sign);

    // (1 - lambda) * pire coût + lambda * moyenne + pénalités de tous les scénarios.
    double score(const Weights& w, double lambda) const;
    bool feasible() const;
    double worst_cost(const Weights& w) const;  // max sur les scénarios, sans pénalités
    const std::vector<Totals>& totals() const { return totals_; }

    bool active_nominal(int carrier, int site) const {
        return uses_[(nominal_ * carriers_ + carrier) * sites_ + site] > 0;
    }

private:
    void add(int s, int route, i64 n, int sign);
    void add_nominal(int route, i64 n);  // pour l'estimation de la réutilisation
    void match(int s, int hub, int carrier, int side, i64 delta);
    void match_value(int s, int hub, int carrier, int side, i64 delta, i64 unit);

    const Instance& I_;
    const Options& o_;
    int ports_, carriers_, sites_, nominal_;
    std::vector<Totals> totals_;
    std::vector<i64> port_;    // [s][p]
    std::vector<i64> load_;    // [s][m]
    std::vector<int> nsites_;  // [s][m]
    std::vector<int> uses_;    // [s][m][t]
    std::vector<int> hub_;     // indice des sites où reutil > 0, -1 sinon
    std::vector<i64> hub_cap_, hub_gain_;
    std::vector<i64> flow_io_;  // [s][hub][m][arrivées, départs]
    std::vector<i64> matched_;  // [s][hub]
    bool by_value_;
    std::vector<i64> worth_io_;                  // [s][hub][m][arrivées, départs] : camion cumulé
    std::vector<i64> worth_m_, worth_, saved_;   // valeur appariée par compagnie, par site ; économie retenue
};

}  // namespace kiro
