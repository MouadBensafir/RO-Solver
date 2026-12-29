#pragma once
// Choix admissibles par flux : paires de routes (ou route seule) qui ne peuvent
// jamais conduire à un flux sans route. La contrainte REROUTE est ainsi acquise.
#include <cstdint>

#include "instance.hpp"

namespace kiro {

struct Pair {
    int r1 = -1, r2 = -1;  // r2 = -1 : route seule
};

struct Choice {
    int r1 = -1, r2 = -1;
    i64 q = 0;  // conteneurs sur r1 en nominal ; le reste va sur r2
};

struct Options {
    std::vector<std::uint64_t> down;          // bit s : route indisponible dans le scénario s
    std::vector<std::vector<int>> by_kappa;   // routes de chaque flux, de la moins chère à la plus chère
    std::vector<std::vector<Pair>> pairs;     // choix sûrs, triés par coût moyen estimé
    int nominal = 0;                          // indice d'un scénario sans panne

    bool safe(int r1, int r2) const {
        if (r2 < 0) return down[r1] == 0;
        return r1 != r2 && (down[r1] & down[r2]) == 0;
    }
};

// banned : bit m = compagnie m écartée d'office (jamais SPOT).
// open : si non vide, open[m * sites + t] != 0 autorise la compagnie m sur le site t.
Options build_options(const Instance& I, std::uint64_t banned = 0, const std::vector<char>& open = {});

// Lit les couples (compagnie, site) autorisés : une ligne « m t valeur », retenue si valeur > 0,5.
std::vector<char> load_open(const Instance& I, const std::string& path);

}  // namespace kiro
