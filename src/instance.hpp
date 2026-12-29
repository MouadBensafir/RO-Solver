#pragma once
// Données d'une instance KIRO 2026 (notations : kiro-2026-formalisation.md).
#include <nlohmann/json.hpp>
#include <string>
#include <vector>

namespace kiro {

using i64 = long long;

struct Port {
    std::string code;
    i64 manut = 0;
};

struct Site {
    i64 reutil = 0;
    std::vector<i64> truck;  // coût camion par port, -1 si inaccessible
};

struct Carrier {
    std::string name;
    i64 fixed_cost = 0;
    i64 trans = 0;
    int max_sites = 0;
    i64 min_load = 0;  // plafond de alpha * trans, 0 pour SPOT
};

struct Flow {
    int t_dep = 0, t_arr = 0;
    i64 n = 0;
    std::vector<int> routes;
};

struct Route {
    int flow = 0, carrier = 0, p_dep = 0, p_arr = 0;
    i64 cost = 0;       // coût maritime c_r
    i64 a = 0, b = 0;   // camion côté départ / côté arrivée
    i64 kappa = 0;      // 2a + c_r + 2b
};

struct Scenario {
    std::vector<int> routes;
    std::vector<char> down;  // down[r] != 0 si la route r est indisponible
};

struct Instance {
    std::string name;
    double alpha = 0;
    std::vector<Port> ports;
    std::vector<Site> sites;
    std::vector<Carrier> carriers;
    std::vector<Flow> flows;
    std::vector<Route> routes;
    std::vector<Scenario> scenarios;
    int spot_carrier = -1, spot_port = -1;

    // r1 -> r2 : même site (arrivée de r1, départ de r2) et même compagnie.
    bool compatible(int r1, int r2) const;
    // Route SPOT du flux f.
    int spot_route(int f) const;
};

// Lève std::runtime_error si les données sont incohérentes.
Instance parse_instance(const nlohmann::json& j);
Instance load_instance(const std::string& path);
nlohmann::json read_json_file(const std::string& path);

}  // namespace kiro
