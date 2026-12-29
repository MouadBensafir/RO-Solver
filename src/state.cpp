#include "state.hpp"

#include <algorithm>
#include <cmath>

namespace kiro {

State::State(const Instance& I, const Options& o, bool by_value)
    : I_(I),
      o_(o),
      ports_(static_cast<int>(I.ports.size())),
      carriers_(static_cast<int>(I.carriers.size())),
      sites_(static_cast<int>(I.sites.size())),
      nominal_(o.nominal),
      totals_(I.scenarios.size()),
      port_(I.scenarios.size() * ports_, 0),
      load_(I.scenarios.size() * carriers_, 0),
      nsites_(I.scenarios.size() * carriers_, 0),
      uses_(I.scenarios.size() * carriers_ * sites_, 0),
      hub_(sites_, -1),
      by_value_(by_value) {
    for (int t = 0; t < sites_; ++t) {
        if (I.sites[t].reutil == 0) continue;
        hub_[t] = static_cast<int>(hub_cap_.size());
        hub_cap_.push_back(I.sites[t].reutil);
        // Gain moyen par conteneur : camion des routes peu chères, pondéré par les volumes.
        double in = 0, in_weight = 0, out = 0, out_weight = 0;
        for (std::size_t f = 0; f < I.flows.size(); ++f) {
            const Flow& flow = I.flows[f];
            const std::size_t top = std::min<std::size_t>(5, o.by_kappa[f].size());
            for (std::size_t k = 0; k < top; ++k) {
                const Route& r = I.routes[o.by_kappa[f][k]];
                const double n = static_cast<double>(flow.n);
                if (flow.t_arr == t) in += n * r.b, in_weight += n;
                if (flow.t_dep == t) out += n * r.a, out_weight += n;
            }
        }
        hub_gain_.push_back(static_cast<i64>(in / std::max(in_weight, 1.0) + out / std::max(out_weight, 1.0)));
    }
    flow_io_.assign(I.scenarios.size() * hub_cap_.size() * carriers_ * 2, 0);
    matched_.assign(I.scenarios.size() * hub_cap_.size(), 0);
    if (!by_value_) return;
    worth_io_.assign(flow_io_.size(), 0);
    worth_m_.assign(matched_.size() * carriers_, 0);
    worth_.assign(matched_.size(), 0);
    saved_.assign(matched_.size(), 0);
}

// unit : coût camion (b à l'arrivée, a au départ) de la route ajoutée ou retirée.
void State::match_value(int s, int hub, int carrier, int side, i64 delta, i64 unit) {
    const std::size_t sh = s * hub_cap_.size() + hub, shm = sh * carriers_ + carrier;
    i64* io = &flow_io_[shm * 2];
    i64* w = &worth_io_[shm * 2];
    const i64 before = std::min(io[0], io[1]);
    io[side] += delta;
    w[side] += delta * unit;
    const i64 after = std::min(io[0], io[1]);
    i64 value = 0;
    if (after > 0)
        value = static_cast<i64>(static_cast<double>(after) *
                                 (static_cast<double>(w[0]) / io[0] + static_cast<double>(w[1]) / io[1]));
    if (after == before && value == worth_m_[shm]) return;
    matched_[sh] += after - before;
    worth_[sh] += value - worth_m_[shm];
    worth_m_[shm] = value;
    i64 saved = worth_[sh];
    if (matched_[sh] > hub_cap_[hub])
        saved = static_cast<i64>(static_cast<double>(saved) * hub_cap_[hub] / matched_[sh]);
    totals_[s].reuse += saved - saved_[sh];
    saved_[sh] = saved;
}

void State::match(int s, int hub, int carrier, int side, i64 delta) {
    const std::size_t sh = s * hub_cap_.size() + hub;
    i64* io = &flow_io_[(sh * carriers_ + carrier) * 2];
    const i64 before = std::min(io[0], io[1]);
    io[side] += delta;
    const i64 diff = std::min(io[0], io[1]) - before;
    if (diff == 0) return;
    i64& total = matched_[sh];
    totals_[s].reuse -= std::min(total, hub_cap_[hub]) * hub_gain_[hub];
    total += diff;
    totals_[s].reuse += std::min(total, hub_cap_[hub]) * hub_gain_[hub];
}

void State::add_nominal(int route, i64 n) {
    const Route& r = I_.routes[route];
    const Flow& f = I_.flows[r.flow];
    const int in = hub_[f.t_arr], out = hub_[f.t_dep];
    if (in < 0 && out < 0) return;
    const int S = static_cast<int>(totals_.size());
    for (int s = 0; s < S; ++s) {
        if ((o_.down[route] >> s) & 1) continue;  // y ne survit que si la route survit
        if (by_value_) {
            if (in >= 0) match_value(s, in, r.carrier, 0, n, r.b);
            if (out >= 0) match_value(s, out, r.carrier, 1, n, r.a);
        } else {
            if (in >= 0) match(s, in, r.carrier, 0, n);
            if (out >= 0) match(s, out, r.carrier, 1, n);
        }
    }
}

void State::add(int s, int route, i64 n, int sign) {
    const Route& r = I_.routes[route];
    const Flow& f = I_.flows[r.flow];
    const Carrier& c = I_.carriers[r.carrier];
    Totals& t = totals_[s];
    const i64 delta = sign * n;
    t.transport += r.kappa * delta;

    for (int p : {r.p_dep, r.p_arr}) {
        i64& load = port_[s * ports_ + p];
        const i64 cap = I_.ports[p].manut;
        t.over_port -= std::max<i64>(0, load - cap);
        load += delta;
        t.over_port += std::max<i64>(0, load - cap);
    }

    const int sm = s * carriers_ + r.carrier;
    i64& load = load_[sm];
    auto gap = [&](i64 l) { return l > 0 && l < c.min_load ? c.min_load - l : 0; };
    t.over_cap -= std::max<i64>(0, load - c.trans);
    t.under_min -= gap(load);
    load += delta;
    t.over_cap += std::max<i64>(0, load - c.trans);
    t.under_min += gap(load);

    for (int site : {f.t_dep, f.t_arr}) {
        int& uses = uses_[sm * sites_ + site];
        if (sign > 0 && uses++ == 0) {
            t.fixed += c.fixed_cost;
            if (++nsites_[sm] > c.max_sites) ++t.over_sites;
        } else if (sign < 0 && --uses == 0) {
            t.fixed -= c.fixed_cost;
            if (nsites_[sm]-- > c.max_sites) --t.over_sites;
        }
    }
}

void State::apply(int flow, const Choice& c, int sign) {
    const i64 n = I_.flows[flow].n;
    const std::uint64_t d1 = o_.down[c.r1];
    const std::uint64_t d2 = c.r2 >= 0 ? o_.down[c.r2] : 0;
    const int S = static_cast<int>(totals_.size());
    add_nominal(c.r1, sign * (c.r2 < 0 ? n : c.q));
    if (c.r2 >= 0) add_nominal(c.r2, sign * (n - c.q));
    for (int s = 0; s < S; ++s) {
        if (c.r2 < 0) {
            add(s, c.r1, n, sign);
        } else if ((d1 >> s) & 1) {
            add(s, c.r2, n, sign);
        } else if ((d2 >> s) & 1) {
            add(s, c.r1, n, sign);
        } else {
            add(s, c.r1, c.q, sign);
            add(s, c.r2, n - c.q, sign);
        }
    }
}

// Les pénalités sont sommées à part : un dépassement doit coûter même dans un
// scénario qui n'est pas le pire.
double State::score(const Weights& w, double lambda) const {
    double cost[64];  // au plus 64 scénarios (vérifié par build_options)
    double worst = 0, sum = 0, penalty = 0;
    const std::size_t S = totals_.size();
    for (std::size_t s = 0; s < S; ++s) {
        const Totals& t = totals_[s];
        cost[s] = static_cast<double>(t.transport + t.fixed) - w.reuse * t.reuse + (w.offset ? w.offset[s] : 0);
        worst = std::max(worst, cost[s]);
        sum += cost[s];
        penalty += w.port * t.over_port + w.cap * t.over_cap + w.min * t.under_min + w.sites * t.over_sites;
    }
    return (1 - lambda) * worst + lambda * sum / static_cast<double>(S) + w.scale * penalty;
}

bool State::feasible() const {
    for (const Totals& t : totals_)
        if (t.over_port || t.over_cap || t.under_min || t.over_sites) return false;
    return true;
}

double State::worst_cost(const Weights& w) const {
    double worst = 0;
    for (std::size_t s = 0; s < totals_.size(); ++s) {
        const Totals& t = totals_[s];
        const double cost = static_cast<double>(t.transport + t.fixed) - w.reuse * t.reuse;
        worst = std::max(worst, cost + (w.offset ? w.offset[s] : 0));
    }
    return worst;
}

}  // namespace kiro
