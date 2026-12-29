#include "instance.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>

namespace kiro {

using nlohmann::json;

namespace {

void require(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error("instance invalide : " + what);
}

// Les identifiants doivent valoir 0, 1, 2... dans l'ordre de la liste.
const json& list_with_ids(const json& j, const char* key) {
    const json& list = j.at(key);
    for (std::size_t i = 0; i < list.size(); ++i)
        require(list[i].at("id").get<std::size_t>() == i, std::string("id non consécutif dans ") + key);
    return list;
}

int index_in(const json& v, std::size_t size, const char* what) {
    const int i = v.get<int>();
    require(i >= 0 && static_cast<std::size_t>(i) < size, std::string("indice hors bornes : ") + what);
    return i;
}

}  // namespace

bool Instance::compatible(int r1, int r2) const {
    const Route& from = routes[r1];
    const Route& to = routes[r2];
    return from.carrier == to.carrier && flows[from.flow].t_arr == flows[to.flow].t_dep;
}

int Instance::spot_route(int f) const {
    for (int r : flows[f].routes)
        if (routes[r].carrier == spot_carrier) return r;
    return -1;
}

Instance parse_instance(const json& j) {
    Instance I;
    I.name = j.at("meta").at("name").get<std::string>();
    I.alpha = j.at("meta").at("alpha").get<double>();

    for (const json& p : list_with_ids(j, "ports")) {
        I.ports.push_back({p.at("code").get<std::string>(), p.at("manut").get<i64>()});
        if (I.ports.back().code == "SPOT") I.spot_port = static_cast<int>(I.ports.size()) - 1;
    }
    for (const json& t : list_with_ids(j, "sites")) {
        Site site;
        site.reutil = t.at("reutil").get<i64>();
        site.truck.assign(I.ports.size(), -1);
        for (const json& e : t.at("ports"))
            site.truck[index_in(e.at("port"), I.ports.size(), "port d'un site")] = e.at("cost").get<i64>();
        I.sites.push_back(std::move(site));
    }
    for (const json& m : list_with_ids(j, "carriers")) {
        Carrier c;
        c.name = m.at("name").get<std::string>();
        c.fixed_cost = m.at("fixed_cost").get<i64>();
        c.trans = m.at("trans").get<i64>();
        c.max_sites = m.at("sites").get<int>();
        if (c.name == "SPOT")
            I.spot_carrier = static_cast<int>(I.carriers.size());
        else
            c.min_load = static_cast<i64>(std::ceil(I.alpha * static_cast<double>(c.trans)));
        I.carriers.push_back(std::move(c));
    }
    require(I.spot_port >= 0 && I.spot_carrier >= 0, "SPOT introuvable");

    const json& flows = list_with_ids(j, "flows");
    const json& routes = list_with_ids(j, "routes");
    for (const json& f : flows) {
        Flow flow;
        flow.t_dep = index_in(f.at("t_dep"), I.sites.size(), "t_dep");
        flow.t_arr = index_in(f.at("t_arr"), I.sites.size(), "t_arr");
        flow.n = f.at("n").get<i64>();
        for (const json& r : f.at("routes")) flow.routes.push_back(index_in(r, routes.size(), "route d'un flux"));
        I.flows.push_back(std::move(flow));
    }
    for (const json& r : routes) {
        Route route;
        route.flow = index_in(r.at("flow"), I.flows.size(), "flux d'une route");
        route.carrier = index_in(r.at("carrier"), I.carriers.size(), "compagnie");
        route.p_dep = index_in(r.at("p_dep"), I.ports.size(), "p_dep");
        route.p_arr = index_in(r.at("p_arr"), I.ports.size(), "p_arr");
        route.cost = r.at("cost").get<i64>();
        const Flow& flow = I.flows[route.flow];
        route.a = I.sites[flow.t_dep].truck[route.p_dep];
        route.b = I.sites[flow.t_arr].truck[route.p_arr];
        require(route.a >= 0 && route.b >= 0, "port inaccessible en camion");
        route.kappa = 2 * route.a + route.cost + 2 * route.b;
        I.routes.push_back(route);
    }
    // R(f) et routes.flow doivent décrire la même partition.
    std::vector<int> seen(I.routes.size(), 0);
    for (std::size_t f = 0; f < I.flows.size(); ++f) {
        for (int r : I.flows[f].routes) {
            require(I.routes[r].flow == static_cast<int>(f), "flows.routes incohérent avec routes.flow");
            ++seen[r];
        }
        require(I.spot_route(static_cast<int>(f)) >= 0, "flux sans route SPOT");
    }
    for (int count : seen) require(count == 1, "route absente ou répétée dans flows.routes");

    bool nominal = false;
    for (const json& s : list_with_ids(j, "scenarios")) {
        Scenario scenario;
        scenario.down.assign(I.routes.size(), 0);
        for (const json& r : s.at("routes")) {
            const int id = index_in(r, I.routes.size(), "route d'un scénario");
            scenario.routes.push_back(id);
            scenario.down[id] = 1;
        }
        nominal = nominal || scenario.routes.empty();
        I.scenarios.push_back(std::move(scenario));
    }
    require(nominal, "aucun scénario nominal");
    return I;
}

json read_json_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("impossible d'ouvrir " + path);
    return json::parse(in);
}

Instance load_instance(const std::string& path) { return parse_instance(read_json_file(path)); }

}  // namespace kiro
