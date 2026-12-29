# Arbitrage de routes maritimes de conteneurs

Solveur développé pendant un hackathon de recherche opérationnelle. Il répartit des flux de conteneurs sur des
routes maritimes et minimise le coût du pire scénario d'incident. Le problème est décrit dans
[PROBLEME.md](PROBLEME.md).

Meilleur total obtenu sur les trois instances, selon le vérificateur du projet : **813 645 136**
(alliances 272 187 177, reliability 280 143 337, strikes 261 314 622).

## Organisation

| Chemin | Rôle |
|---|---|
| `src/search.cpp`, `src/state.cpp` | recuit simulé coopératif et évaluation incrémentale |
| `src/reuse.cpp`, `src/lp.cpp` | choix des réutilisations de conteneurs (simplexe) |
| `src/checker.cpp` | vérification littérale des contraintes et coût par scénario |
| `src/guide.cpp` | relaxation linéaire avec HiGHS : sites desservis par chaque compagnie |
| `tools/` | recherche exacte sur des groupes de flux, croisement, réutilisations (Python) |
| `recipe.txt`, `slots/` | passages successifs du recuit et leurs entrées |

## Installation (Ubuntu ou WSL)

```bash
sudo apt install -y g++ cmake make nlohmann-json3-dev
```

Les instances ne sont pas dans le dépôt : placez les fichiers `.json` dans `instances/` (ignoré par git).

## Compiler et tester

```bash
cmake -S . -B build
cmake --build build -j
ctest --test-dir build --output-on-failure
```

## Recuit simulé

```bash
mkdir -p solutions
./build/kiro solve instances/alliances.json solutions/alliances.json
./build/kiro check instances/alliances.json solutions/alliances.json
```

Repartir d'une solution existante :

```bash
./build/kiro solve instances/alliances.json solutions/alliances.json --init solutions/alliances.json --rounds 0 --polish 48 --preheat 0.15 --calibrate 1
```

Options principales : `--seed`, `--rounds`, `--polish` (manches supplémentaires depuis la meilleure solution),
`--preheat`, `--penalty`, `--harden`, `--slots`. Le nombre de fils (24) est fixé dans `src/main.cpp`.

`bash run.sh instances` rejoue `recipe.txt` sur les trois instances.

## Recherche exacte (Python)

```bash
sudo apt install -y python3-venv
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

```bash
.venv/bin/python tools/lns.py instances/alliances.json solutions/alliances.json solutions/alliances.lns.json 600 1 25
.venv/bin/python tools/merge.py instances/alliances.json solutions/alliances.mix.json 20 solutions/a.json solutions/b.json
.venv/bin/python tools/reuse_lp.py instances/alliances.json solutions/alliances.json solutions/alliances.reuse.json
```

Arguments de `lns.py` : durée en secondes, graine, nombre de flux libérés au départ. Une exécution occupe peu de
cœurs : on en lance plusieurs en parallèle avec des graines différentes, puis on les croise avec `merge.py`.

## Relaxation linéaire (facultatif)

`kiro_lp` n'est compilé que si HiGHS est installé :

```bash
git clone --depth 1 --branch v1.15.1 https://github.com/ERGO-Code/HiGHS ~/HiGHS
cmake -S ~/HiGHS -B ~/HiGHS/build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DZLIB=OFF
cmake --build ~/HiGHS/build -j
sudo cmake --install ~/HiGHS/build
cmake -S . -B build
cmake --build build -j
```

```bash
./build/kiro_lp instances/strikes.json sites.txt --start solutions/strikes.json --rounds 10 --dive 8
./build/kiro solve instances/strikes.json solutions/strikes.json --slots sites.txt.fix --polish 48
```

## Limites

- La recherche exacte est limitée en temps : deux exécutions ne donnent pas forcément le même résultat.
- `recipe.txt` ne rejoue que le recuit, et l'enchaînement complet n'a pas été vérifié. Il n'atteint pas le
  meilleur total ci-dessus, obtenu avec la recherche exacte.
- `slots/strikes.txt` a été produit par une version antérieure de `kiro_lp`.
