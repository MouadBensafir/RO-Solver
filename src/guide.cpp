// Relaxation linéaire par génération de colonnes (HiGHS).
// Colonne = (flux, paire de routes, répartition extrême) ; variables de structure :
// e[m][t] (compagnie m ouverte sur le site t) et w[m] (compagnie sollicitée).
// Sorties : la valeur de la relaxation (borne) et les e[m][t] fractionnaires.
#include <Highs.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>

#include "options.hpp"
#include "solution.hpp"

namespace {

using namespace kiro;

constexpr double kUnit = 1000.0;  // les coûts sont exprimés en milliers d'USD

struct Settings {
    bool valid = false;  // true : seules les simplifications qui gardent une borne sûre
    int rounds = 60;     // itérations de génération de colonnes au plus
    int per_flow = 4;    // colonnes ajoutées au plus par flux et par itération
    int dive = 0;        // > 0 : couples fixés par pas de plongeon
};

struct Entry {
    std::vector<HighsInt> index;
    std::vector<double> value;
    void add(HighsInt row, double v) {
        if (row >= 0 && v != 0) index.push_back(row), value.push_back(v);
    }
};

struct Column {
    int flow;
    Choice choice;
};

class Master {
public:
    Master(const Instance& I, const Options& o, const Settings& settings)
        : I_(I), o_(o), settings_(settings),
          S_(static_cast<int>(I.scenarios.size())),
          P_(static_cast<int>(I.ports.size())),
          M_(static_cast<int>(I.carriers.size())),
          T_(static_cast<int>(I.sites.size())) {
        highs_.setOptionValue("output_flag", false);
        highs_.setOptionValue("threads", 1);  // pour que deux exécutions donnent le même résultat
        highs_.setOptionValue("parallel", "off");
        build_rows();
    }

    int row(double lower, double upper) {
        highs_.addRow(lower, upper, 0, nullptr, nullptr);
        return static_cast<int>(highs_.getNumRow()) - 1;
    }

    int column(double cost, double lower, double upper, const Entry& e) {
        highs_.addCol(cost, lower, upper, static_cast<HighsInt>(e.index.size()), e.index.data(), e.value.data());
        return static_cast<int>(highs_.getNumCol()) - 1;
    }

    bool add(int f, Choice c) {
        if (c.r2 >= 0 && I_.routes[c.r2].kappa < I_.routes[c.r1].kappa) c = {c.r2, c.r1, I_.flows[f].n - c.q};
        if (!seen_.insert({f, c.r1, c.r2, c.q}).second) return false;
        Entry e;
        e.add(convex_[f], 1);
        const Flow& flow = I_.flows[f];
        std::vector<double> transport(S_, 0);
        std::vector<std::vector<double>> load(S_, std::vector<double>(M_, 0));
        std::vector<std::vector<double>> handled(S_, std::vector<double>(P_, 0));
        for (int s = 0; s < S_; ++s)
            for (const auto& [r, n] : after_reroute(f, c, s)) {
                transport[s] += static_cast<double>(I_.routes[r].kappa) * n;
                load[s][I_.routes[r].carrier] += n;
                handled[s][I_.routes[r].p_dep] += n;
                handled[s][I_.routes[r].p_arr] += n;
            }
        for (int s = 0; s < S_; ++s) {
            for (int q = 0; q < P_; ++q)
                if (handled[s][q] != 0) e.add(port_row_[s * P_ + q], handled[s][q]);
            e.add(cost_row_[s], -transport[s] / kUnit);
            for (int m = 0; m < M_; ++m) {
                if (load[s][m] == 0) continue;
                e.add(cap_row_[s * M_ + m], load[s][m]);
                e.add(min_row_[s * M_ + m], load[s][m]);
            }
        }
        // Réutilisation : volumes nominaux des routes survivantes sur les sites équipés.
        std::vector<std::pair<int, double>> reuse;
        for (const auto& [r, n] : nominal(f, c)) {
            const int m = I_.routes[r].carrier;
            if (hub_[flow.t_arr] >= 0) reuse.push_back({plan_in_[hub_[flow.t_arr] * M_ + m], n});
            if (hub_[flow.t_dep] >= 0) reuse.push_back({plan_out_[hub_[flow.t_dep] * M_ + m], n});
            for (int s = 0; s < S_; ++s) {
                if ((o_.down[r] >> s) & 1) continue;
                if (hub_[flow.t_arr] >= 0) reuse.push_back({in_row_[key(hub_[flow.t_arr], m, s)], n});
                if (hub_[flow.t_dep] >= 0) reuse.push_back({out_row_[key(hub_[flow.t_dep], m, s)], n});
            }
        }
        std::sort(reuse.begin(), reuse.end());
        for (std::size_t i = 0; i < reuse.size(); ++i) {
            double total = reuse[i].second;
            while (i + 1 < reuse.size() && reuse[i + 1].first == reuse[i].first) total += reuse[++i].second;
            e.add(reuse[i].first, total);
        }
        for (const auto& [m, t] : slots(f, c)) {
            int& link = link_row_[(f * M_ + m) * 2 + (t == flow.t_dep ? 0 : 1)];
            if (link < 0) {
                link = row(0, kHighsInf);
                highs_.changeCoeff(link, open_[m * T_ + t], 1);
            }
            e.add(link, -1);
        }
        columns_.push_back({f, c});
        column_index_.push_back(column(0, 0, kHighsInf, e));
        return true;
    }

    // Résout, puis ajoute les colonnes de coût réduit négatif.
    // Renvoie (valeur du maître, borne lagrangienne) en USD.
    std::pair<double, double> iterate(int& added) {
        highs_.setOptionValue("solver", "ipm");
        highs_.setOptionValue("run_crossover", "off");
        highs_.run();
        // Les points intérieurs seuls échouent parfois : on se replie alors sur le croisement, puis le simplexe.
        if (highs_.getModelStatus() != HighsModelStatus::kOptimal) {
            highs_.setOptionValue("run_crossover", "on");
            highs_.run();
        }
        if (highs_.getModelStatus() != HighsModelStatus::kOptimal) {
            highs_.setOptionValue("solver", "simplex");
            highs_.run();
        }
        if (highs_.getModelStatus() != HighsModelStatus::kOptimal)
            throw std::runtime_error("relaxation non résolue : " + highs_.modelStatusToString(highs_.getModelStatus()));
        const HighsSolution& solution = highs_.getSolution();
        const double value = highs_.getInfo().objective_function_value;
        const std::vector<double>& y = solution.row_dual;
        added = 0;
        double gap = 0;

        // Valeur duale d'un conteneur sur la route r : après reroutage (scénario s) et en nominal.
        auto dual = [&](int index) { return index < 0 ? 0.0 : y[index]; };
        for (std::size_t f = 0; f < I_.flows.size(); ++f) {
            const Flow& flow = I_.flows[f];
            const std::size_t R = o_.by_kappa[f].size();
            std::vector<double> after(R * S_, 0), total(R, 0), base(R, 0);
            std::vector<int> position(I_.routes.size(), -1);
            for (std::size_t k = 0; k < R; ++k) {
                const int r = o_.by_kappa[f][k];
                position[r] = static_cast<int>(k);
                const int m = I_.routes[r].carrier;
                for (int s = 0; s < S_; ++s) {
                    const double coefficient = -static_cast<double>(I_.routes[r].kappa) / kUnit * dual(cost_row_[s]) +
                                               dual(cap_row_[s * M_ + m]) + dual(min_row_[s * M_ + m]) +
                                               dual(port_row_[s * P_ + I_.routes[r].p_dep]) +
                                               dual(port_row_[s * P_ + I_.routes[r].p_arr]);
                    after[k * S_ + s] = -coefficient;  // contribution au coût réduit
                    total[k] += after[k * S_ + s];
                    if ((o_.down[r] >> s) & 1) continue;
                    if (hub_[flow.t_arr] >= 0) base[k] -= dual(in_row_[key(hub_[flow.t_arr], m, s)]);
                    if (hub_[flow.t_dep] >= 0) base[k] -= dual(out_row_[key(hub_[flow.t_dep], m, s)]);
                }
                {
                    const int m = I_.routes[r].carrier;
                    if (hub_[flow.t_arr] >= 0) base[k] -= dual(plan_in_[hub_[flow.t_arr] * M_ + m]);
                    if (hub_[flow.t_dep] >= 0) base[k] -= dual(plan_out_[hub_[flow.t_dep] * M_ + m]);
                }
            }
            auto slot_cost = [&](int r1, int r2) {
                const int m1 = I_.routes[r1].carrier;
                const int m2 = r2 < 0 ? -1 : I_.routes[r2].carrier;
                double sum = 0;
                for (int side = 0; side < 2; ++side) {
                    sum += dual(link_row_[(f * M_ + m1) * 2 + side]);
                    if (m2 >= 0 && m2 != m1) sum += dual(link_row_[(f * M_ + m2) * 2 + side]);
                }
                return sum;  // coefficient -1 dans la ligne : coût réduit += dual
            };

            std::vector<std::pair<double, Choice>> negative;
            double best = 0;
            const double pi = dual(convex_[f]);
            auto consider = [&](double cost, const Choice& c) {
                const double reduced = cost - pi + slot_cost(c.r1, c.r2);
                best = std::min(best, reduced);
                if (reduced < -1e-3) negative.push_back({reduced, c});
            };
            auto closed = [&](int r) {
                if (r < 0 || I_.routes[r].carrier == I_.spot_carrier) return false;
                const int m = I_.routes[r].carrier;
                return fixed_[m * T_ + flow.t_dep] == 0 || fixed_[m * T_ + flow.t_arr] == 0;
            };
            for (const Pair& p : o_.pairs[f]) {
                if (closed(p.r1) || closed(p.r2)) continue;
                const int a = position[p.r1];
                if (p.r2 < 0) {
                    const double n = static_cast<double>(flow.n);
                    consider(n * (total[a] + base[a]), {p.r1, -1, flow.n});
                    continue;
                }
                const int b = position[p.r2];
                double fail_first = 0, fail_second = 0;  // somme de (autre - elle) sur ses pannes
                for (std::uint64_t d = o_.down[p.r1]; d; d &= d - 1) {
                    const int s = __builtin_ctzll(d);
                    fail_first += after[b * S_ + s] - after[a * S_ + s];
                }
                for (std::uint64_t d = o_.down[p.r2]; d; d &= d - 1) {
                    const int s = __builtin_ctzll(d);
                    fail_second += after[a * S_ + s] - after[b * S_ + s];
                }
                for (const i64 q : {flow.n - 1, i64{1}}) {
                    const double first = static_cast<double>(q), second = static_cast<double>(flow.n - q);
                    consider(first * (total[a] + base[a] + fail_first) + second * (total[b] + base[b] + fail_second),
                             {p.r1, p.r2, q});
                }
            }
            gap += best;
            std::sort(negative.begin(), negative.end(),
                      [](const auto& l, const auto& r) { return l.first < r.first; });
            int count = 0;
            for (const auto& [reduced, c] : negative) {
                if (count == settings_.per_flow) break;
                if (add(static_cast<int>(f), c)) ++count, ++added;
            }
        }
        return {value * kUnit, (value + gap) * kUnit};
    }

    // Écrit les ouvertures (m, t, valeur) et les compagnies (m, -1, valeur).
    void write(const std::string& path) {
        const std::vector<double>& v = highs_.getSolution().col_value;
        std::ofstream out(path);
        for (int m = 0; m < M_; ++m) {
            out << m << " -1 " << v[used_[m]] << '\n';
            for (int t = 0; t < T_; ++t)
                if (v[open_[m * T_ + t]] > 1e-4) out << m << ' ' << t << ' ' << v[open_[m * T_ + t]] << '\n';
        }
        std::cout << "compagnies sollicitées (w) :";
        for (int m = 0; m < M_; ++m) std::cout << ' ' << m << ':' << std::round(100 * v[used_[m]]) / 100;
        std::cout << '\n';
    }

    // Résout et ajoute des colonnes jusqu'à stabilisation ; renvoie la valeur du maître.
    double converge(int limit) {
        double value = 0, previous = 0;
        for (int round = 0; round < limit; ++round) {
            int added = 0;
            value = iterate(added).first;
            if (added == 0 || (round > 0 && previous - value < 3e-4 * value)) break;
            previous = value;
        }
        return value;
    }

    // Fixe un lot de couples (compagnie, site) d'après la solution courante.
    // Renvoie false quand il ne reste plus rien d'utile à décider.
    bool dive(int batch) {
        const std::vector<double> v = highs_.getSolution().col_value;
        std::vector<int> room(M_);
        for (int m = 0; m < M_; ++m) {
            room[m] = I_.carriers[m].max_sites;
            for (int t = 0; t < T_; ++t) room[m] -= fixed_[m * T_ + t] == 1;
        }
        std::vector<std::pair<double, int>> candidates;
        for (int m = 0; m < M_; ++m) {
            if (m == I_.spot_carrier) continue;
            for (int t = 0; t < T_; ++t)
                if (fixed_[m * T_ + t] < 0 && v[open_[m * T_ + t]] > 0.05)
                    candidates.push_back({v[open_[m * T_ + t]], m * T_ + t});
        }
        std::sort(candidates.rbegin(), candidates.rend());
        int chosen = 0;
        for (const auto& [value, k] : candidates) {
            const int m = k / T_;
            if (chosen >= batch && value < 0.98) break;
            if (room[m] == 0) continue;
            fix(k, 1);
            --room[m];
            ++chosen;
        }
        for (int m = 0; m < M_; ++m) {
            if (m == I_.spot_carrier) continue;
            for (int t = 0; t < T_; ++t)
                if (fixed_[m * T_ + t] < 0 && (room[m] == 0 || chosen == 0)) fix(m * T_ + t, 0);
        }
        return chosen > 0;
    }

    int opened() const { return static_cast<int>(std::count(fixed_.begin(), fixed_.end(), 1)); }

    void write_fixed(const std::string& path) const {
        std::ofstream out(path);
        for (int m = 0; m < M_; ++m)
            for (int t = 0; t < T_; ++t)
                if (m != I_.spot_carrier && fixed_[m * T_ + t] == 1) out << m << ' ' << t << " 1\n";
    }

    std::size_t size() const { return columns_.size(); }

private:
    using Amounts = std::vector<std::pair<int, double>>;

    Amounts nominal(int f, const Choice& c) const {
        if (c.r2 < 0) return {{c.r1, static_cast<double>(I_.flows[f].n)}};
        return {{c.r1, static_cast<double>(c.q)}, {c.r2, static_cast<double>(I_.flows[f].n - c.q)}};
    }

    Amounts after_reroute(int f, const Choice& c, int s) const {
        const double n = static_cast<double>(I_.flows[f].n);
        if (c.r2 >= 0 && ((o_.down[c.r1] >> s) & 1)) return {{c.r2, n}};
        if (c.r2 >= 0 && ((o_.down[c.r2] >> s) & 1)) return {{c.r1, n}};
        return nominal(f, c);
    }

    std::vector<std::pair<int, int>> slots(int f, const Choice& c) const {
        std::set<std::pair<int, int>> out;
        for (int r : {c.r1, c.r2}) {
            if (r < 0) continue;
            const int m = I_.routes[r].carrier;
            out.insert({m, I_.flows[f].t_dep});
            out.insert({m, I_.flows[f].t_arr});
        }
        return {out.begin(), out.end()};
    }

    // Dépassement toléré mais très pénalisé (5 000 USD par conteneur), pour que le
    // maître reste soluble quand des flux sont figés ; la recherche répare ensuite.
    void tolerate(int row_index, double sign) {
        Entry slack;
        slack.add(row_index, sign);
        column(5.0, 0, kHighsInf, slack);
    }

    void fix(int k, int value) {
        fixed_[k] = value;
        highs_.changeColBounds(open_[k], value, value);
    }

    int key(int hub, int m, int s) const { return (hub * M_ + m) * S_ + s; }

    void build_rows() {
        const double inf = kHighsInf;
        for (std::size_t f = 0; f < I_.flows.size(); ++f) convex_.push_back(row(1, 1));
        for (int s = 0; s < S_; ++s) cost_row_.push_back(row(0, inf));
        port_row_.assign(S_ * P_, -1);
        for (int s = 0; s < S_; ++s)
            for (int p = 0; p < P_; ++p)
                if (p != I_.spot_port) port_row_[s * P_ + p] = row(-inf, static_cast<double>(I_.ports[p].manut));
        for (int k : port_row_)
            if (k >= 0) tolerate(k, -1);

        // Variables de structure.
        std::vector<char> carrier_down(S_ * M_, 1), slot_hit(S_ * M_ * T_, 0), slot_alive(S_ * M_ * T_, 0);
        for (std::size_t r = 0; r < I_.routes.size(); ++r) {
            const Flow& f = I_.flows[I_.routes[r].flow];
            const int m = I_.routes[r].carrier;
            for (int s = 0; s < S_; ++s) {
                const bool down = (o_.down[r] >> s) & 1;
                if (!down) carrier_down[s * M_ + m] = 0;
                for (int t : {f.t_dep, f.t_arr}) {
                    if (down) slot_hit[(s * M_ + m) * T_ + t] = 1;
                    else slot_alive[(s * M_ + m) * T_ + t] = 1;
                }
            }
        }
        cap_row_.assign(S_ * M_, -1);
        min_row_.assign(S_ * M_, -1);
        std::vector<int> sites_row(M_);
        for (int m = 0; m < M_; ++m) {
            const bool spot = m == I_.spot_carrier;
            Entry e;
            for (int s = 0; s < S_; ++s) {
                cap_row_[s * M_ + m] = row(-inf, 0);
                tolerate(cap_row_[s * M_ + m], -1);
                e.add(cap_row_[s * M_ + m], -static_cast<double>(I_.carriers[m].trans));
                // Minimum alpha : certain en nominal ; ailleurs seulement hors borne sûre.
                const bool required = settings_.valid ? s == o_.nominal : !carrier_down[s * M_ + m];
                if (!spot && required) {
                    min_row_[s * M_ + m] = row(0, inf);
                    e.add(min_row_[s * M_ + m], -static_cast<double>(I_.carriers[m].min_load));
                    tolerate(min_row_[s * M_ + m], 1);
                }
            }
            sites_row[m] = row(-inf, 0);
            e.add(sites_row[m], -static_cast<double>(I_.carriers[m].max_sites));
            used_.push_back(column(0, 0, 1, e));
        }
        open_.assign(M_ * T_, -1);
        for (int m = 0; m < M_; ++m) {
            for (int t = 0; t < T_; ++t) {
                Entry e;
                e.add(sites_row[m], 1);
                for (int s = 0; s < S_; ++s) {
                    // Coût fixe du couple dans le scénario s.
                    const int k = (s * M_ + m) * T_ + t;
                    const bool paid = settings_.valid ? !slot_hit[k] : slot_alive[k];
                    if (paid) e.add(cost_row_[s], -static_cast<double>(I_.carriers[m].fixed_cost) / kUnit);
                }
                const int below = row(-inf, 0);
                e.add(below, 1);
                open_[m * T_ + t] = column(0, 0, 1, e);
                highs_.changeCoeff(below, used_[m], -1);
            }
        }
        link_row_.assign(I_.flows.size() * M_ * 2, -1);
        fixed_.assign(M_ * T_, -1);

        // Réutilisation relâchée : un volume apparié par site, compagnie et scénario.
        hub_.assign(T_, -1);
        std::vector<int> hubs;
        for (int t = 0; t < T_; ++t)
            if (I_.sites[t].reutil > 0) hub_[t] = static_cast<int>(hubs.size()), hubs.push_back(t);
        in_row_.assign(hubs.size() * M_ * S_, -1);
        out_row_ = in_row_;
        plan_in_.assign(hubs.size() * M_, -1);
        plan_out_ = plan_in_;
        for (std::size_t h = 0; h < hubs.size(); ++h) {
            const int t = hubs[h];
            std::vector<int> room(S_);
            const int plan_room = row(-inf, static_cast<double>(I_.sites[t].reutil));
            for (int s = 0; s < S_; ++s) room[s] = row(-inf, static_cast<double>(I_.sites[t].reutil));
            for (int m = 0; m < M_; ++m) {
                const double gain = reuse_gain(t, m);
                // Plan nominal unique : volume réutilisable par (site, compagnie), commun à tous les scénarios.
                const int in_all = row(0, inf), out_all = row(0, inf);
                plan_in_[h * M_ + m] = in_all;
                plan_out_[h * M_ + m] = out_all;
                Entry plan;
                plan.add(in_all, -1);
                plan.add(out_all, -1);
                plan.add(plan_room, 1);
                const int plan_column = column(0, 0, inf, plan);
                for (int s = 0; s < S_; ++s) {
                    const int in = row(0, inf), out = row(0, inf);
                    in_row_[key(static_cast<int>(h), m, s)] = in;
                    out_row_[key(static_cast<int>(h), m, s)] = out;
                    Entry u;
                    u.add(in, -1);
                    u.add(out, -1);
                    u.add(room[s], 1);
                    u.add(cost_row_[s], gain / kUnit);
                    const int within = row(-inf, 0);  // jamais plus que le plan nominal
                    u.add(within, 1);
                    column(0, 0, inf, u);
                    highs_.changeCoeff(within, plan_column, -1);
                }
            }
        }
        // Objectif : le pire coût.
        Entry eta;
        for (int s = 0; s < S_; ++s) eta.add(cost_row_[s], 1);
        column(1, -inf, inf, eta);
    }

    // Gain par conteneur réutilisé : maximum (borne sûre) ou moyenne des routes peu chères.
    double reuse_gain(int site, int carrier) const {
        double in_max = 0, out_max = 0, in_sum = 0, out_sum = 0, in_count = 0, out_count = 0;
        for (std::size_t f = 0; f < I_.flows.size(); ++f) {
            const Flow& flow = I_.flows[f];
            double cheapest_in = -1, cheapest_out = -1;
            for (int r : o_.by_kappa[f]) {
                const Route& route = I_.routes[r];
                if (route.carrier != carrier) continue;
                if (flow.t_arr == site) {
                    in_max = std::max(in_max, static_cast<double>(route.b));
                    if (cheapest_in < 0) cheapest_in = static_cast<double>(route.b);
                }
                if (flow.t_dep == site) {
                    out_max = std::max(out_max, static_cast<double>(route.a));
                    if (cheapest_out < 0) cheapest_out = static_cast<double>(route.a);
                }
            }
            const double n = static_cast<double>(flow.n);
            if (cheapest_in >= 0) in_sum += n * cheapest_in, in_count += n;
            if (cheapest_out >= 0) out_sum += n * cheapest_out, out_count += n;
        }
        if (settings_.valid) return in_max + out_max;
        return in_sum / std::max(in_count, 1.0) + out_sum / std::max(out_count, 1.0);
    }

    const Instance& I_;
    const Options& o_;
    const Settings settings_;
    const int S_, P_, M_, T_;
    Highs highs_;
    std::vector<int> plan_in_, plan_out_;  // [site équipé][compagnie]
    std::vector<int> port_row_, fixed_;  // fixed_ : -1 libre, 0 fermé, 1 ouvert
    std::vector<int> convex_, cost_row_, cap_row_, min_row_, link_row_, in_row_, out_row_, hub_, used_, open_;
    std::vector<Column> columns_;
    std::vector<int> column_index_;
    std::set<std::tuple<int, int, int, i64>> seen_;
};

}  // namespace

int main(int argc, char** argv) {
    try {
        const std::vector<std::string> args(argv + 1, argv + argc);
        if (args.size() < 2) {
            std::cerr << "usage : kiro_lp <instance.json> <ouvertures.txt> [--valid 1] [--rounds N] [--dive lot]\n"
                         "                [--start solution.json]\n";
            return 2;
        }
        const Instance I = load_instance(args[0]);
        const Options o = build_options(I);
        Settings settings;
        std::string start;
        for (std::size_t i = 2; i + 1 < args.size(); i += 2) {
            if (args[i] == "--valid") settings.valid = args[i + 1] != "0";
            else if (args[i] == "--rounds") settings.rounds = std::stoi(args[i + 1]);
            else if (args[i] == "--dive") settings.dive = std::stoi(args[i + 1]);
            else if (args[i] == "--start") start = args[i + 1];
        }
        const auto begin = std::chrono::steady_clock::now();
        auto elapsed = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count(); };

        Master master(I, o, settings);
        for (std::size_t f = 0; f < I.flows.size(); ++f) {
            const Flow& flow = I.flows[f];
            master.add(static_cast<int>(f), {I.spot_route(static_cast<int>(f)), -1, flow.n});
            for (std::size_t k = 0; k < o.pairs[f].size() && k < 8; ++k) {
                const Pair& p = o.pairs[f][k];
                master.add(static_cast<int>(f), {p.r1, p.r2, p.r2 < 0 ? flow.n : flow.n - 1});
            }
        }
        if (!start.empty()) {  // les choix d'une bonne solution amorcent la génération
            const Solution sol = load_solution(I, start);
            for (std::size_t f = 0; f < I.flows.size(); ++f) {
                std::vector<int> used;
                for (int r : I.flows[f].routes)
                    if (sol.x[r] > 0) used.push_back(r);
                const i64 n = I.flows[f].n;
                if (used.size() == 1) {
                    master.add(static_cast<int>(f), {used[0], -1, n});
                } else if (used.size() == 2) {
                    master.add(static_cast<int>(f), {used[0], used[1], n - 1});
                    master.add(static_cast<int>(f), {used[0], used[1], 1});
                }
            }
        }

        double bound = 0;
        for (int round = 0; round < settings.rounds; ++round) {
            int added = 0;
            const auto [value, lagrangian] = master.iterate(added);
            bound = std::max(bound, lagrangian);
            std::cout << "itération " << round << " : maître " << static_cast<i64>(value) << ", borne "
                      << static_cast<i64>(bound) << ", colonnes " << master.size() << " (+" << added << "), "
                      << static_cast<int>(elapsed()) << " s" << std::endl;
            if (added == 0 || value - bound < 2e-3 * value) break;
        }
        master.write(args[1]);
        for (int step = 0; settings.dive > 0; ++step) {
            const bool more = master.dive(settings.dive);
            double value = 0, previous = 0;
            for (int round = 0; round < 4; ++round) {
                int added = 0;
                value = master.iterate(added).first;
                if (added == 0 || (round > 0 && previous - value < 2e-3 * value)) break;
                previous = value;
            }
            std::cout << "plongeon " << step << " : " << master.opened() << " couples ouverts, maître "
                      << static_cast<i64>(value) << ", " << static_cast<int>(elapsed()) << " s" << std::endl;
            master.write_fixed(args[1] + ".fix");
            if (!more) break;
        }
        std::cout << I.name << (settings.valid ? " borne sûre " : " relaxation approchée ") << static_cast<i64>(bound)
                  << " en " << static_cast<int>(elapsed()) << " s\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "erreur : " << e.what() << '\n';
        return 2;
    }
}
