#pragma once
// Recuit simulé sur le choix des routes, avec des mouvements composés par site.
#include "state.hpp"

namespace kiro {

struct SearchParams {
    long long iterations = 600'000;    // par fil, toutes manches confondues
    std::uint64_t seed = 1;
    double t_start = 3e5, t_end = 3e2;  // températures (USD)
    double lambda = 0.4;                // poids de la moyenne des scénarios
    int compound_period = 100;          // un mouvement composé toutes les N itérations
    int insert_top = 60;                // choix essayés à chaque réinsertion
    double reuse = 1.0;                 // poids de l'estimation de la réutilisation
    double lambda_end = 0.02;           // poids de la moyenne en fin de recuit (< 0 : constant)
    int swap = 1;                       // 1 : mouvement d'échange de sites d'une compagnie
    int dynamic = 1;                    // 1 : candidats construits autour des compagnies présentes
    double harden = 200;                // pénalités multipliées par 1 + harden * avancement^6
    double penalty = 0.05;              // facteur sur les pénalités de base
    int per_carrier = 1;                // routes candidates par compagnie présente
    int move_cap = 12;                  // flux déplacés au plus quand une compagnie quitte un site
    std::vector<double> offset;         // écart estimation - réalité de la solution de départ (vide : aucun)
    int estimate = 1;                   // 1 : gains de réutilisation tirés des routes choisies
};

// Part de « start » (vide : tout sur SPOT), qui doit être réalisable.
// Renvoie la meilleure solution réalisable trouvée, au pire « start » lui-même.
std::vector<Choice> anneal(const Instance& I, const Options& o, const SearchParams& p,
                           const std::vector<Choice>& start = {});

std::vector<i64> to_x(const Instance& I, const std::vector<Choice>& choices);

}  // namespace kiro
