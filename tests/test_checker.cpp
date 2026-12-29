// Tests du vérificateur sur une instance minuscule dont les coûts sont calculés à la main.
#include <functional>
#include <iostream>
#include <set>
#include <stdexcept>

#include "checker.hpp"

using namespace kiro;
using nlohmann::json;

namespace {

int failures = 0;

#define CHECK(cond)                                                              \
    do {                                                                         \
        if (!(cond)) {                                                           \
            std::cerr << "échec ligne " << __LINE__ << " : " #cond << '\n';      \
            ++failures;                                                          \
        }                                                                        \
    } while (0)

// Deux sites, deux flux opposés, compagnies C (0), D (1) et SPOT (2).
const char* kInstance = R"({
 "meta": {"name": "test", "alpha": 0.1},
 "ports": [{"id":0,"code":"A","manut":100}, {"id":1,"code":"B","manut":100}, {"id":2,"code":"SPOT","manut":200}],
 "sites": [{"id":0,"reutil":50,"ports":[{"port":0,"cost":10},{"port":2,"cost":20}]},
           {"id":1,"reutil":50,"ports":[{"port":1,"cost":30},{"port":2,"cost":40}]}],
 "carriers": [{"id":0,"name":"C","fixed_cost":1000,"trans":100,"sites":2},
              {"id":1,"name":"D","fixed_cost":500,"trans":100,"sites":2},
              {"id":2,"name":"SPOT","fixed_cost":0,"trans":1000,"sites":2}],
 "flows": [{"id":0,"t_dep":0,"t_arr":1,"n":20,"routes":[0,1,2]},
           {"id":1,"t_dep":1,"t_arr":0,"n":30,"routes":[3,4,5]}],
 "routes": [{"id":0,"flow":0,"carrier":0,"p_dep":0,"p_arr":1,"cost":100},
            {"id":1,"flow":0,"carrier":1,"p_dep":0,"p_arr":1,"cost":200},
            {"id":2,"flow":0,"carrier":2,"p_dep":2,"p_arr":2,"cost":1000},
            {"id":3,"flow":1,"carrier":0,"p_dep":1,"p_arr":0,"cost":100},
            {"id":4,"flow":1,"carrier":1,"p_dep":1,"p_arr":0,"cost":300},
            {"id":5,"flow":1,"carrier":2,"p_dep":2,"p_arr":2,"cost":1000}],
 "scenarios": [{"id":0,"routes":[]}, {"id":1,"routes":[0]}, {"id":2,"routes":[4]}]
})";

const char* kSolution = R"({
 "x": [{"route":0,"n":10}, {"route":1,"n":10}, {"route":3,"n":20}, {"route":4,"n":10}],
 "y": [{"from":0,"to":3,"n":5}, {"from":1,"to":4,"n":2}, {"from":3,"to":0,"n":3}]
})";

std::set<std::string> codes(const json& instance, const json& solution) {
    const Instance I = parse_instance(instance);
    std::set<std::string> out;
    for (const Violation& v : check(I, parse_solution(I, solution)).violations) out.insert(v.code);
    return out;
}

// Modifie l'instance ou la solution de base et renvoie les codes de violation.
std::set<std::string> mutated(const std::function<void(json&, json&)>& edit) {
    json instance = json::parse(kInstance), solution = json::parse(kSolution);
    edit(instance, solution);
    return codes(instance, solution);
}

// Référence : tout sur SPOT, sans réutilisation.
Solution all_spot(const Instance& I) {
    Solution sol;
    sol.x.assign(I.routes.size(), 0);
    for (std::size_t f = 0; f < I.flows.size(); ++f) sol.x[I.spot_route(static_cast<int>(f))] = I.flows[f].n;
    return sol;
}

bool rejected(const char* solution) {
    const Instance I = parse_instance(json::parse(kInstance));
    try {
        parse_solution(I, json::parse(solution));
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

}  // namespace

int main() {
    const Instance I = parse_instance(json::parse(kInstance));
    const Solution sol = parse_solution(I, json::parse(kSolution));

    const Report report = check(I, sol);
    CHECK(report.feasible());
    CHECK(report.costs.size() == 3);
    CHECK(report.costs[0].total() == 14520);
    CHECK(report.costs[1].total() == 15880);
    CHECK(report.costs[2].total() == 12640);
    CHECK(report.worst == 1);
    CHECK(report.objective() == 15880);

    // Aller-retour par le format JSON.
    CHECK(check(I, parse_solution(I, to_json(sol))).objective() == 15880);

    // Tout sur SPOT : 20 * 1120 + 30 * 1120, aucun coût fixe.
    const Report spot = check(I, all_spot(I));
    CHECK(spot.feasible());
    CHECK(spot.objective() == 56000);

    using Codes = std::set<std::string>;
    CHECK(mutated([](json&, json& s) { s["x"][0]["n"] = 11; }).count("C2"));
    CHECK(mutated([](json&, json& s) { s["x"].push_back({{"route", 2}, {"n", 1}}); }).count("C3"));
    // Flux 0 sur la seule route 0, qui tombe dans le scénario 1.
    CHECK(mutated([](json&, json& s) {
              s["x"][0]["n"] = 20;
              s["x"].erase(1);
              s["y"].erase(1);
          }).count("REROUTE"));
    CHECK(mutated([](json&, json& s) { s["y"][0]["n"] = 11; }).count("C4"));
    CHECK(mutated([](json&, json& s) { s["y"][2]["n"] = 11; }) == Codes{"C5"});
    CHECK(mutated([](json&, json& s) { s["y"][0]["to"] = 4; }).count("C6"));
    CHECK(mutated([](json& i, json&) { i["sites"][1]["reutil"] = 6; }) == Codes{"C7"});
    CHECK(mutated([](json& i, json&) { i["ports"][0]["manut"] = 49; }) == Codes{"C8"});
    // Dépassement seulement après reroutage (scénario 2 : 40 conteneurs chez C).
    CHECK(mutated([](json& i, json&) { i["carriers"][0]["trans"] = 35; }) == Codes{"C9"});
    CHECK(mutated([](json& i, json&) { i["carriers"][0]["sites"] = 1; }) == Codes{"C10"});
    // Minimum alpha violé seulement dans le scénario 2 (D ne garde que 10).
    CHECK(mutated([](json& i, json&) { i["meta"]["alpha"] = 0.11; }) == Codes{"C11"});

    CHECK(rejected(R"({"x":[{"route":0,"n":1},{"route":0,"n":2}],"y":[]})"));
    CHECK(rejected(R"({"x":[{"route":0,"n":0}],"y":[]})"));
    CHECK(rejected(R"({"x":[{"route":0,"n":1.5}],"y":[]})"));
    CHECK(rejected(R"({"x":[{"route":6,"n":1}],"y":[]})"));
    CHECK(rejected(R"({"x":[],"y":[{"from":0,"to":3,"n":1},{"from":0,"to":3,"n":1}]})"));
    CHECK(rejected(R"({"x":[]})"));

    std::cout << (failures == 0 ? "tous les tests passent\n" : "des tests échouent\n");
    return failures == 0 ? 0 : 1;
}
