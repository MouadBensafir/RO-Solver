"""reuse_lp.py — Réutilisations y optimales (PLNE min-max sur les scénarios) pour des x fixés.
Usage : python reuse_lp.py instance.json solution.json sortie.json"""
import json
import sys
from collections import defaultdict

import highspy
import numpy as np

def main(inst_path, sol_path, out_path, time_limit=60.0):
    I = json.load(open(inst_path))
    sol = json.load(open(sol_path))
    routes, flows, sites, carriers = I["routes"], I["flows"], I["sites"], I["carriers"]
    truck = [{e["port"]: e["cost"] for e in s["ports"]} for s in sites]
    S = len(I["scenarios"])
    down = [set(s["routes"]) for s in I["scenarios"]]
    x = defaultdict(int)
    for e in sol["x"]:
        x[e["route"]] = e["n"]
    def a(r):  # camion côté départ
        R = routes[r]; return truck[flows[R["flow"]]["t_dep"]][R["p_dep"]]
    def b(r):  # camion côté arrivée
        R = routes[r]; return truck[flows[R["flow"]]["t_arr"]][R["p_arr"]]
    kappa = {r: 2 * a(r) + routes[r]["cost"] + 2 * b(r) for r in range(len(routes))}
    # --- coût de chaque scénario sans réutilisation (reroutage compris) ---
    base = np.zeros(S)
    for s in range(S):
        xs = dict(x)
        for f in flows:
            used = [r for r in f["routes"] if x[r] > 0]
            alive = [r for r in used if r not in down[s]]
            if not alive:
                raise SystemExit(f"flux {f['id']} sans route dans le scénario {s}")
            if len(alive) < len(used):
                for r in used:
                    xs[r] = 0 if r in down[s] else f["n"]
        e = set()
        for r, n in xs.items():
            if n > 0:
                f = flows[routes[r]["flow"]]
                e.add((routes[r]["carrier"], f["t_dep"]))
                e.add((routes[r]["carrier"], f["t_arr"]))
        base[s] = sum(kappa[r] * n for r, n in xs.items()) + sum(carriers[m]["fixed_cost"] for m, _ in e)
    # --- arcs de réutilisation possibles entre routes utilisées ---
    used = [r for r in x if x[r] > 0]
    by_key = defaultdict(list)  # (site de départ, compagnie) -> routes qui partent de là
    for r in used:
        by_key[(flows[routes[r]["flow"]]["t_dep"], routes[r]["carrier"])].append(r)
    arcs = []
    for r1 in used:
        t = flows[routes[r1]["flow"]]["t_arr"]
        if sites[t]["reutil"] == 0:
            continue
        for r2 in by_key[(t, routes[r1]["carrier"])]:
            arcs.append((r1, r2, t, b(r1) + a(r2)))
    print(f"{len(used)} routes utilisées, {len(arcs)} arcs de réutilisation possibles")
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", time_limit)
    inf = highspy.kHighsInf
    A = len(arcs)
    for _ in range(A):
        h.addVar(0, inf)
    h.addVar(-inf, inf)
    eta = A
    h.changeColsCost(A + 1, np.arange(A + 1, dtype=np.int32), np.r_[np.zeros(A), 1.0])
    h.changeColsIntegrality(A, np.arange(A, dtype=np.int32), np.full(A, highspy.HighsVarType.kInteger))
    # eta + sum g_a y_a (a vivant dans s) >= base_s
    for s in range(S):
        idx = [k for k, (r1, r2, _, _) in enumerate(arcs) if r1 not in down[s] and r2 not in down[s]]
        h.addRow(base[s], inf, len(idx) + 1, np.array(idx + [eta], dtype=np.int32),
                 np.array([arcs[k][3] for k in idx] + [1.0]))
    out_of, into, at = defaultdict(list), defaultdict(list), defaultdict(list)
    for k, (r1, r2, t, _) in enumerate(arcs):
        out_of[r1].append(k); into[r2].append(k); at[t].append(k)
    for group, cap in [(out_of, lambda r: x[r]), (into, lambda r: x[r]), (at, lambda t: sites[t]["reutil"])]:
        for key, idx in group.items():
            h.addRow(-inf, cap(key), len(idx), np.array(idx, dtype=np.int32), np.ones(len(idx)))
    h.run()
    info = h.getInfo()
    vals = h.getSolution().col_value
    y = [{"from": arcs[k][0], "to": arcs[k][1], "n": int(round(vals[k]))} for k in range(A) if round(vals[k]) > 0]
    print(f"statut : {h.modelStatusToString(h.getModelStatus())}, "
          f"pire scénario = {info.objective_function_value:.0f}, borne = {info.mip_dual_bound:.0f}")
    print(f"sans aucune réutilisation : {base.max():.0f}")
    json.dump({"x": sol["x"], "y": y}, open(out_path, "w"))

if __name__ == "__main__":
    main(*sys.argv[1:4])
