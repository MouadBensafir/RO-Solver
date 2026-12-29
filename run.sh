#!/usr/bin/env bash
# Compile, teste, puis rejoue les passages de recipe.txt sur les trois instances (plusieurs minutes).
# Attention : les fichiers <instance>.json du dossier des solutions sont remplacés.
# usage : ./run.sh <dossier des instances> [dossier des solutions]
set -euo pipefail
instances=$(realpath "${1:?usage : ./run.sh <dossier des instances> [dossier des solutions]}")
cd "$(dirname "$0")"
out=${2:-solutions}
mkdir -p "$out"
cmake -S . -B build
cmake --build build -j
ctest --test-dir build --output-on-failure
# recipe.txt : une ligne « instance|options » par passage. Pour chaque instance, le premier
# passage part de zéro, les suivants repartent de la solution précédente (--init).
for name in alliances reliability strikes; do
    rm -f "$out/$name.json"
    while IFS='|' read -r instance options; do
        [ "$instance" = "$name" ] || continue
        if [ -f "$out/$name.json" ]; then
            ./build/kiro solve "$instances/$name.json" "$out/$name.json" --init "$out/$name.json" $options < /dev/null
        else
            ./build/kiro solve "$instances/$name.json" "$out/$name.json" $options < /dev/null
        fi
    done < recipe.txt
    ./build/kiro check "$instances/$name.json" "$out/$name.json"
done
