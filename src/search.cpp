#include "search.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>

namespace kiro {

namespace {


class Annealer {
public:
    Annealer(const Instance& I, const Options& o, const SearchParams& p, const std::vector<Choice>& start)
        : I_(I), o_(o), p_(p), state_(I, o, p.estimate != 0), rng_(p.seed), flows_at_(I.sites.size()) {
        i64 volume = 0;
        w_.reuse = p.reuse;
        w_.scale = p.penalty;
        if (p_.offset.size() == I.scenarios.size()) w_.offset = p_.offset.data();
        lambda_ = p.lambda;
        for (int f = 0; f < static_cast<int>(I.flows.size()); ++f) {
            const Flow& flow = I.flows[f];
            current_.push_back(start.empty() ? Choice{I.spot_route(f), -1, flow.n} : start[f]);
            state_.apply(f, current_.back(), +1);
            volume += flow.n;
            cumulative_.push_back(volume);
            flows_at_[flow.t_dep].push_back(f);
            if (flow.t_arr != flow.t_dep) flows_at_[flow.t_arr].push_back(f);
        }
    }

    std::vector<Choice> run() {
        std::vector<Choice> best = current_;
        // Un départ irréalisable (arrondi à réparer) est remplacé dès la première solution réalisable.
        double best_cost = state_.feasible() ? state_.worst_cost(w_) : std::numeric_limits<double>::infinity();
        double score = state_.score(w_, lambda_);
        double temperature = p_.t_start;
        const double ratio = p_.t_end / p_.t_start;

        for (long long it = 0; it < p_.iterations; ++it) {
            if (it % 256 == 0) {
                const double done = static_cast<double>(it) / p_.iterations;
                temperature = p_.t_start * std::pow(ratio, done);
                w_.scale = p_.penalty * (1 + p_.harden * std::pow(done, 6));
                if (p_.lambda_end >= 0) lambda_ = p_.lambda + (p_.lambda_end - p_.lambda) * done;
                score = state_.score(w_, lambda_);
            }
            if (it % 2000 == 1999) {
                adapt_weights();
                score = state_.score(w_, lambda_);
            }
            undo_.clear();
            if (it % p_.compound_period == p_.compound_period - 1)
                compound_move();
            else
                simple_move();
            if (undo_.empty()) continue;

            const double next = state_.score(w_, lambda_);
            if (next <= score || uniform() < std::exp((score - next) / temperature)) {
                score = next;
                if (state_.worst_cost(w_) < best_cost && state_.feasible()) {
                    best_cost = state_.worst_cost(w_);
                    best = current_;
                }
            } else {
                rollback();
            }
        }
        return best;
    }

private:
    double uniform() { return std::uniform_real_distribution<double>(0, 1)(rng_); }
    std::size_t below(std::size_t n) { return std::uniform_int_distribution<std::size_t>(0, n - 1)(rng_); }

    // Moitié uniforme, moitié proportionnelle au volume.
    int pick_flow() {
        if (rng_() & 1) return static_cast<int>(below(I_.flows.size()));
        const i64 u = static_cast<i64>(below(static_cast<std::size_t>(cumulative_.back())));
        return static_cast<int>(std::upper_bound(cumulative_.begin(), cumulative_.end(), u) - cumulative_.begin());
    }

    i64 random_split(i64 n) {
        switch (below(5)) {
            case 0:
            case 1: return n - 1;
            case 2: return 1;
            case 3: return (n + 1) / 2;
            default: return 1 + static_cast<i64>(below(static_cast<std::size_t>(n - 1)));
        }
    }

    Choice make(int flow, int r1, int r2) {
        const i64 n = I_.flows[flow].n;
        if (r2 < 0) return {r1, -1, n};
        if (I_.routes[r2].kappa < I_.routes[r1].kappa) std::swap(r1, r2);
        return {r1, r2, random_split(n)};
    }

    void change(int flow, const Choice& c) {
        undo_.push_back({flow, current_[flow]});
        state_.apply(flow, current_[flow], -1);
        current_[flow] = c;
        state_.apply(flow, c, +1);
    }

    void rollback() {
        for (auto it = undo_.rbegin(); it != undo_.rend(); ++it) {
            state_.apply(it->first, current_[it->first], -1);
            current_[it->first] = it->second;
            state_.apply(it->first, it->second, +1);
        }
        undo_.clear();
    }

    // Une route tirée en favorisant les moins chères.
    int cheap_route(int flow) {
        const std::vector<int>& routes = o_.by_kappa[flow];
        const double u = uniform();
        return routes[static_cast<std::size_t>(u * u * static_cast<double>(routes.size()))];
    }

    // Remplace une des deux routes (ou en ajoute une à une route seule).
    void replace_leg(int flow, int route) {
        const Choice c = current_[flow];
        const bool keep_first = c.r2 < 0 || (rng_() & 1);
        const int keep = keep_first ? c.r1 : c.r2;
        if (I_.flows[flow].n >= 2 && o_.safe(keep, route))
            change(flow, make(flow, keep, route));
        else if (o_.safe(route, -1))
            change(flow, make(flow, route, -1));
    }

    void new_pair(int flow) {
        const std::vector<Pair>& pairs = o_.pairs[flow];
        const double u = uniform();
        const Pair& p = pairs[static_cast<std::size_t>(u * u * u * static_cast<double>(pairs.size()))];
        change(flow, make(flow, p.r1, p.r2));
    }

    void new_split(int flow) {
        Choice c = current_[flow];
        if (c.r2 < 0) return;
        const i64 n = I_.flows[flow].n;
        if (rng_() & 1) {
            c.q = random_split(n);
        } else {
            const i64 step = 1 + static_cast<i64>(below(static_cast<std::size_t>(n / 8 + 1)));
            c.q = std::clamp<i64>(c.q + ((rng_() & 1) ? step : -step), 1, n - 1);
        }
        change(flow, c);
    }

    // Route d'une compagnie déjà présente sur les deux sites : pas de nouveau coût fixe.
    void present_carrier(int flow) {
        const Flow& f = I_.flows[flow];
        for (int attempt = 0; attempt < 12; ++attempt) {
            const int r = f.routes[below(f.routes.size())];
            const int m = I_.routes[r].carrier;
            if (state_.active_nominal(m, f.t_dep) && state_.active_nominal(m, f.t_arr)) {
                replace_leg(flow, r);
                return;
            }
        }
    }

    void single_flow_move() {
        const int flow = pick_flow();
        const std::size_t kind = below(100);
        if (kind < 35)
            replace_leg(flow, cheap_route(flow));
        else if (kind < 55)
            new_pair(flow);
        else if (kind < 70)
            new_split(flow);
        else
            present_carrier(flow);
    }

    void simple_move() {
        single_flow_move();
        if (below(100) < 15) single_flow_move();  // double mouvement : échanges de capacité
    }

    bool uses_carrier(const Pair& p, int m) const {
        return I_.routes[p.r1].carrier == m || (p.r2 >= 0 && I_.routes[p.r2].carrier == m);
    }

    // Paires formées des routes les moins chères et de la meilleure route de chaque
    // compagnie déjà présente sur les deux sites du flux.
    std::vector<Pair> nearby_pairs(int flow) {
        const Flow& f = I_.flows[flow];
        std::vector<int> routes;
        int seen[64] = {};  // routes déjà retenues par compagnie
        const std::vector<int>& sorted = o_.by_kappa[flow];
        for (std::size_t i = 0; i < sorted.size(); ++i) {
            const int m = I_.routes[sorted[i]].carrier;
            const bool present = state_.active_nominal(m, f.t_dep) && state_.active_nominal(m, f.t_arr);
            const bool first = present && seen[m % 64] < p_.per_carrier;
            if (first) ++seen[m % 64];
            if (i < 5 || first || m == I_.spot_carrier) routes.push_back(sorted[i]);
        }
        std::vector<Pair> pairs;
        for (std::size_t i = 0; i < routes.size(); ++i) {
            if (o_.safe(routes[i], -1)) pairs.push_back({routes[i], -1});
            if (f.n < 2) continue;
            for (std::size_t j = i + 1; j < routes.size(); ++j)
                if (o_.safe(routes[i], routes[j])) pairs.push_back({routes[i], routes[j]});
        }
        return pairs;
    }

    // La compagnie abandonne un site et en reprend un autre, en un seul mouvement.
    void swap_sites() {
        const int g = pick_flow();
        const Flow& f = I_.flows[g];
        const int left = (rng_() & 1) ? f.t_dep : f.t_arr;
        const int m = I_.routes[current_[g].r1].carrier;
        if (m == I_.spot_carrier) return;
        for (int attempt = 0; attempt < 20; ++attempt) {
            const int other = pick_flow();
            const int r = cheap_route(other);
            if (I_.routes[r].carrier != m) continue;
            const Flow& h = I_.flows[other];
            const int joined = state_.active_nominal(m, h.t_dep) ? h.t_arr : h.t_dep;
            if (state_.active_nominal(m, joined) || joined == left) continue;
            std::vector<int> leaving = flows_at_[left], arriving = flows_at_[joined];
            std::shuffle(leaving.begin(), leaving.end(), rng_);
            std::shuffle(arriving.begin(), arriving.end(), rng_);
            int moved = 0;
            for (int k : leaving) {
                if (!uses_carrier({current_[k].r1, current_[k].r2}, m)) continue;
                reinsert(k, m, false);
                if (++moved == p_.move_cap) break;
            }
            reinsert(other, m, true);
            if (arriving.size() > 6) arriving.resize(6);
            for (int k : arriving)
                if (k != other) reinsert(k, m, true);
            return;
        }
    }

    // Replace le flux au mieux ; carrier >= 0 impose (want) ou interdit (!want) une compagnie.
    // D'abord la paire (presque tout sur la moins chère), puis la répartition.
    void reinsert(int flow, int carrier, bool want) {
        const std::vector<Pair>& pairs = o_.pairs[flow];
        state_.apply(flow, current_[flow], -1);
        Choice best = current_[flow];
        double best_score = -1;
        const i64 n = I_.flows[flow].n;
        auto evaluate = [&](const Choice& c) {
            state_.apply(flow, c, +1);
            const double s = state_.score(w_, lambda_);
            state_.apply(flow, c, -1);
            if (best_score < 0 || s < best_score) {
                best_score = s;
                best = c;
            }
        };
        auto consider = [&](const Pair& p) {
            if (carrier >= 0 && uses_carrier(p, carrier) != want) return;
            evaluate({p.r1, p.r2, p.r2 < 0 ? n : n - 1});
        };
        const std::size_t top = static_cast<std::size_t>(p_.insert_top);
        if (p_.dynamic) {
            for (const Pair& pair : nearby_pairs(flow)) consider(pair);
        }
        for (std::size_t i = 0; i < pairs.size() && i < top; ++i) consider(pairs[i]);
        if (pairs.size() > top)
            for (std::size_t i = 0; i < top / 2; ++i) consider(pairs[below(pairs.size())]);
        if (best_score >= 0 && best.r2 >= 0) {
            const Choice chosen = best;
            for (i64 q : {i64{1}, (n + 1) / 2, random_split(n)}) evaluate({chosen.r1, chosen.r2, q});
        }
        undo_.push_back({flow, current_[flow]});
        current_[flow] = best;
        state_.apply(flow, best, +1);
    }

    // Retire une compagnie d'un site, l'y attire, ou réinsère quelques flux du site.
    void compound_move() {
        if (p_.swap && below(3) == 0) {
            swap_sites();
            return;
        }
        const int seed_flow = pick_flow();
        const Flow& f = I_.flows[seed_flow];
        const int site = (rng_() & 1) ? f.t_dep : f.t_arr;
        std::vector<int> flows = flows_at_[site];
        std::shuffle(flows.begin(), flows.end(), rng_);

        const std::size_t kind = below(3);
        if (kind == 0) {
            const int m = I_.routes[current_[seed_flow].r1].carrier;
            int moved = 0;
            for (int g : flows) {
                if (!uses_carrier({current_[g].r1, current_[g].r2}, m)) continue;
                reinsert(g, m, false);
                if (++moved == p_.move_cap) break;
            }
        } else if (kind == 1) {
            const int m = I_.routes[cheap_route(seed_flow)].carrier;
            if (flows.size() > 8) flows.resize(8);
            for (int g : flows) reinsert(g, m, true);
        } else {
            if (flows.size() > 5) flows.resize(5);
            for (int g : flows) reinsert(g, -1, false);
        }
    }

    // Renforce les pénalités encore violées, relâche les autres.
    void adapt_weights() {
        Totals sum;
        for (const Totals& t : state_.totals()) {
            sum.over_port += t.over_port;
            sum.over_cap += t.over_cap;
            sum.under_min += t.under_min;
            sum.over_sites += t.over_sites;
        }
        const Weights base;
        auto update = [](double& w, double floor, i64 violation) {
            w = violation > 0 ? std::min(w * 1.3, floor * 100) : std::max(w / 1.15, floor / 4);
        };
        update(w_.port, base.port, sum.over_port);
        update(w_.cap, base.cap, sum.over_cap);
        update(w_.min, base.min, sum.under_min);
        update(w_.sites, base.sites, sum.over_sites);
    }

    const Instance& I_;
    const Options& o_;
    const SearchParams p_;
    State state_;
    std::mt19937_64 rng_;
    Weights w_;
    double lambda_ = 0;
    std::vector<Choice> current_;
    std::vector<std::pair<int, Choice>> undo_;
    std::vector<i64> cumulative_;
    std::vector<std::vector<int>> flows_at_;
};

}  // namespace

std::vector<Choice> anneal(const Instance& I, const Options& o, const SearchParams& p,
                           const std::vector<Choice>& start) {
    return Annealer(I, o, p, start).run();
}

std::vector<i64> to_x(const Instance& I, const std::vector<Choice>& choices) {
    std::vector<i64> x(I.routes.size(), 0);
    for (std::size_t f = 0; f < choices.size(); ++f) {
        const Choice& c = choices[f];
        if (c.r2 < 0) {
            x[c.r1] = I.flows[f].n;
        } else {
            x[c.r1] = c.q;
            x[c.r2] = I.flows[f].n - c.q;
        }
    }
    return x;
}

}  // namespace kiro
