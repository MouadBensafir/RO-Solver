#include <algorithm>
#include <chrono>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <thread>

#include "checker.hpp"
#include "reuse.hpp"
#include "search.hpp"

namespace {

constexpr std::size_t kMaxShown = 20;

int print_report(const kiro::Instance& I, const kiro::Report& report, bool detail) {
    std::cout << "instance : " << I.name << '\n';
    if (detail) {
        std::cout << "scénario  transport  économies  fixes  total\n";
        for (std::size_t s = 0; s < report.costs.size(); ++s) {
            const kiro::ScenarioCost& c = report.costs[s];
            std::cout << s << "  " << c.transport << "  " << c.savings << "  " << c.fixed << "  " << c.total() << '\n';
        }
    }
    if (!report.feasible()) {
        std::cout << "IRRÉALISABLE : " << report.violations.size() << " violation(s)\n";
        for (std::size_t i = 0; i < report.violations.size() && i < kMaxShown; ++i) {
            const kiro::Violation& v = report.violations[i];
            std::cout << "  [" << v.code << "] ";
            if (v.scenario < 0)
                std::cout << "nominal : ";
            else
                std::cout << "scénario " << v.scenario << " : ";
            std::cout << v.detail << '\n';
        }
        return 1;
    }
    std::cout << "réalisable\ncoût du pire scénario : " << report.objective() << " (scénario " << report.worst
              << ")\n";
    return 0;
}

struct Cooperation {
    int rounds = 8;        // nombre de manches ; 1 = recherches indépendantes
    double reheat = 0.2;   // température de départ des manches suivantes, en fraction de t0
    int polish = 0;        // manches supplémentaires où tous les fils repartent du meilleur
    double polish_reheat = 0.05;
    bool calibrate = false;  // recale l'estimation des réutilisations sur les valeurs exactes
};

// Retrouve les choix par flux d'une solution réalisable, pour repartir de celle-ci.
std::vector<kiro::Choice> to_choices(const kiro::Instance& I, const std::vector<kiro::i64>& x) {
    std::vector<kiro::Choice> choices;
    for (const kiro::Flow& f : I.flows) {
        kiro::Choice c;
        for (int r : f.routes) {
            if (x[r] == 0) continue;
            if (c.r1 < 0)
                c.r1 = r, c.q = x[r];
            else
                c.r2 = r;
        }
        if (c.r2 >= 0 && I.routes[c.r2].kappa < I.routes[c.r1].kappa) {
            std::swap(c.r1, c.r2);
            c.q = x[c.r1];
        }
        choices.push_back(c);
    }
    return choices;
}

// Écart, par scénario, entre les économies estimées par la recherche et les économies exactes.
std::vector<double> estimate_error(const kiro::Instance& I, const kiro::Options& o, const kiro::SearchParams& p,
                                   const std::vector<kiro::Choice>& choices, const kiro::Report& report) {
    kiro::State state(I, o, p.estimate != 0);
    for (std::size_t f = 0; f < choices.size(); ++f) state.apply(static_cast<int>(f), choices[f], +1);
    std::vector<double> error;
    for (std::size_t s = 0; s < report.costs.size(); ++s)
        error.push_back(p.reuse * static_cast<double>(state.totals()[s].reuse) -
                        static_cast<double>(report.costs[s].savings));
    return error;
}

struct Worker {
    std::vector<kiro::Choice> choices;
    std::vector<double> offset;  // suit la lignée de la solution
    std::shared_ptr<const kiro::Options> options;  // suit la lignée de la solution
    kiro::Solution solution;
    kiro::Report report;
};

// Recherches parallèles par manches : après chacune, la moitié la moins bonne
// repart de la meilleure solution. Le résultat ne dépend que des paramètres.
int solve(const kiro::Instance& I, const std::string& out, kiro::SearchParams params, unsigned threads,
          const Cooperation& coop, const std::string& init, std::uint64_t banned, const std::string& slots) {
    const auto start = std::chrono::steady_clock::now();
    const kiro::Options options =
        kiro::build_options(I, banned, slots.empty() ? std::vector<char>{} : kiro::load_open(I, slots));
    std::vector<Worker> workers(threads);
    kiro::Solution best;
    kiro::Report best_report;
    bool found = false;
    std::vector<kiro::Choice> best_choices;
    const auto shared = std::make_shared<const kiro::Options>(options);
    for (Worker& w : workers) w.options = shared;
    if (!init.empty()) {
        best = kiro::load_solution(I, init);
        best_report = kiro::check(I, best);
        best_choices = to_choices(I, best.x);
        for (Worker& w : workers) w.choices = best_choices;
        found = best_report.feasible();
        if (coop.calibrate) {
            const std::vector<double> error = estimate_error(I, options, params, best_choices, best_report);
            for (Worker& w : workers) w.offset = error;
        }
    }

    for (int round = 0; round < coop.rounds + coop.polish; ++round) {
        const bool polishing = round >= coop.rounds;
        if (polishing)
            for (Worker& w : workers) {
                w.choices = best_choices, w.options = shared;
                if (coop.calibrate) w.offset = estimate_error(I, options, params, best_choices, best_report);
            }
        std::vector<std::thread> pool;
        for (unsigned k = 0; k < threads; ++k) {
            pool.emplace_back([&, k, round, polishing] {
                const bool warm = round > 0 || !init.empty();
                kiro::SearchParams p = params;
                p.seed = params.seed * 1000 + k + 1000003ULL * round;
                p.iterations = std::max<long long>(1, params.iterations / std::max(coop.rounds, 8));
                if (warm)
                    p.t_start = std::max(p.t_end, params.t_start * (polishing ? coop.polish_reheat : coop.reheat));
                Worker& w = workers[k];
                p.offset = w.offset;
                w.choices = kiro::anneal(I, *w.options, p, w.choices);
                w.solution.x = kiro::to_x(I, w.choices);
                w.solution.y = kiro::optimize_reuse(I, w.solution.x, true);
                w.report = kiro::check(I, w.solution);
                if (coop.calibrate) w.offset = estimate_error(I, *w.options, p, w.choices, w.report);
            });
        }
        for (std::thread& t : pool) t.join();

        std::vector<unsigned> order;
        for (unsigned k = 0; k < threads; ++k)
            if (workers[k].report.feasible()) order.push_back(k);
        if (order.empty()) break;
        std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
            return workers[a].report.objective() < workers[b].report.objective();
        });
        const Worker& leader = workers[order[0]];
        if (!found || leader.report.objective() < best_report.objective()) {
            best = leader.solution;
            best_report = leader.report;
            found = true;
            best_choices = leader.choices;
        }
        const Worker source = leader;
        for (std::size_t i = order.size() / 2; i < order.size(); ++i) {
            workers[order[i]].choices = source.choices;
            workers[order[i]].options = source.options;
            workers[order[i]].offset = source.offset;
        }
    }

    if (!found) {
        std::cerr << "erreur : aucune solution réalisable\n";
        return 1;
    }
    kiro::save_solution(best, out);
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    std::cout << "durée : " << elapsed.count() << " s\n";
    return print_report(I, best_report, false);
}

int usage() {
    std::cerr << "usage :\n"
                 "  kiro check <instance.json> <solution.json>\n"
                 "  kiro solve <instance.json> <solution.json> [options de recipe.txt]\n";
    return 2;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const std::vector<std::string> args(argv + 1, argv + argc);
        if (args.size() < 2) return usage();
        const std::string& command = args[0];
        const kiro::Instance I = kiro::load_instance(args[1]);
        if (args.size() < 3) return usage();
        if (command == "check") {
            const bool detail = args.size() > 3 && args[3] == "--detail";
            return print_report(I, kiro::check(I, kiro::load_solution(I, args[2])), detail);
        }
        if (command == "solve") {
            kiro::SearchParams params;
            unsigned threads = 24;  // fixé pour que le résultat ne dépende pas de la machine
            Cooperation coop;
            std::string init, slots;
            std::uint64_t banned = 0;
            for (std::size_t i = 3; i + 1 < args.size(); i += 2) {
                const std::string &key = args[i], &value = args[i + 1];
                if (key == "--seed") params.seed = std::stoull(value);
                else if (key == "--rounds") coop.rounds = std::stoi(value);
                else if (key == "--polish") coop.polish = std::stoi(value);
                else if (key == "--preheat") coop.polish_reheat = std::stod(value);
                else if (key == "--rho") params.reuse = std::stod(value);
                else if (key == "--compound") params.compound_period = std::stoi(value);
                else if (key == "--swap") params.swap = std::stoi(value);
                else if (key == "--dynamic") params.dynamic = std::stoi(value);
                else if (key == "--calibrate") coop.calibrate = value != "0";
                else if (key == "--slots") slots = value;
                else if (key == "--penalty") params.penalty = std::stod(value);
                else if (key == "--harden") params.harden = std::stod(value);
                else if (key == "--init") init = value;
                else return usage();
            }
            if (threads == 0 || params.iterations < 1 || params.compound_period < 1 || coop.rounds < 0 || coop.rounds + coop.polish < 1) return usage();
            return solve(I, args[2], params, threads, coop, init, banned, slots);
        }
        return usage();
    } catch (const std::exception& e) {
        std::cerr << "erreur : " << e.what() << '\n';
        return 2;
    }
}
