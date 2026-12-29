"""merge.py — Croisement par PLNE : les flux où toutes les solutions sont d'accord restent fixés,
les autres sont libérés avec comme candidates les routes de toutes les solutions.
Usage : python merge.py instance.json sortie.json secondes_par_PLNE sol1.json sol2.json [...]"""
import random
import sys

import lns

def main():
    inst, out = sys.argv[1:3]
    limit = float(sys.argv[3])
    paths = sys.argv[4:]
    I = lns.Instance(inst)
    sols = []
    for p in paths:
        choice, y = lns.load_solution(I, p)
        errors, costs = lns.evaluate(I, choice, y)
        if errors:
            print(f"{p} : invalide, ignorée")
            continue
        sols.append(((max(costs), sum(costs)), choice, y, p))
        print(f"{p} : {max(costs):,.0f}".replace(",", " "))
    sols.sort(key=lambda s: s[0])
    best, choice, y, _ = sols[0]
    start = best
    def routes(ch, f):
        return frozenset(r for r, _ in ch[f])
    rng = random.Random(1)
    for rnd in range(3):  # quelques passes : la base change quand on améliore
        diff = [f for f in range(len(I.flows)) if any(routes(s[1], f) != routes(choice, f) for s in sols[1:])]
        extra = {f: sorted({r for s in sols for r, _ in s[1][f]}) for f in diff}
        print(f"passe {rnd + 1} : {len(diff)} flux différents", flush=True)
        if not diff:
            break
        rng.shuffle(diff)
        improved = False
        for k in range(0, len(diff), 70):
            free = diff[k:k + 70]
            if len(free) < 70 and len(diff) > 70:  # compléter le dernier paquet
                free = list(dict.fromkeys(free + diff[: 70 - len(free)]))
            res = lns.solve_subproblem(I, choice, y, free, limit, extra=extra)
            if res is None:
                continue
            errors, costs = lns.evaluate(I, *res)
            cand = (max(costs), sum(costs))
            print(f"  paquet de {len(free)} flux : {cand[0]:,.0f}  ({lns.solve_subproblem.status})"
                  .replace(",", " "), flush=True)
            if not errors and cand < best:
                best, (choice, y) = cand, res
                improved = True
                lns.save_solution(I, choice, y, out)
        if not improved:
            break
    lns.save_solution(I, choice, y, out)
    print(f"croisement : {start[0]:,.0f} -> {best[0]:,.0f}".replace(",", " "))

if __name__ == "__main__":
    main()
