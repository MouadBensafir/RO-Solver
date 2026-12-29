"""lns.py — LNS + PLNE : on libère un groupe de flux, les autres restent fixés, HiGHS résout
exactement le sous-problème ; on garde si le pire scénario (puis la somme) baisse.
Usage : python lns.py instance.json depart.json sortie.json [secondes] [graine] [taille]"""
import json
import math
import threading
import random
import sys
import time
from collections import defaultdict

import highspy
import numpy as np

INF = highspy.kHighsInf
class Instance:
    def __init__(self, path):
        d = json.load(open(path))
        self.name = d["meta"]["name"]
        self.alpha = d["meta"]["alpha"]
        self.ports, self.sites, self.carriers = d["ports"], d["sites"], d["carriers"]
        self.flows, self.routes = d["flows"], d["routes"]
        self.S = len(d["scenarios"])
        self.spot = next(c["id"] for c in self.carriers if c["name"] == "SPOT")
        truck = [{e["port"]: e["cost"] for e in s["ports"]} for s in self.sites]
        for r in self.routes:
            f = self.flows[r["flow"]]
            r["a"] = truck[f["t_dep"]][r["p_dep"]]  # camion côté départ
            r["b"] = truck[f["t_arr"]][r["p_arr"]]  # camion côté arrivée
            r["kappa"] = 2 * r["a"] + r["cost"] + 2 * r["b"]
            r["down"] = 0  # bit s = 1 si la route tombe dans le scénario s
        for s, sc in enumerate(d["scenarios"]):
            for r in sc["routes"]:
                self.routes[r]["down"] |= 1 << s
        # seuil alpha arrondi à l'entier supérieur (la charge est entière)
        self.thr = [0 if c["id"] == self.spot else math.ceil(self.alpha * c["trans"] - 1e-9) for c in self.carriers]
        # pour la réutilisation : routes qui PARTENT de (site, compagnie)
        self.dep_at = defaultdict(list)
        for r in self.routes:
            self.dep_at[(self.flows[r["flow"]]["t_dep"], r["carrier"])].append(r["id"])
        self.by_kappa = [sorted(f["routes"], key=lambda r: self.routes[r]["kappa"]) for f in self.flows]
        self.spot_route = [next(r for r in f["routes"] if self.routes[r]["carrier"] == self.spot) for f in self.flows]
    def is_down(self, r, s):
        return (self.routes[r]["down"] >> s) & 1
    def gain(self, r1, r2):
        return self.routes[r1]["b"] + self.routes[r2]["a"]
# Une solution : choice[f] = liste de (route, n) (1 ou 2 éléments) ; y = {(r1, r2): n}
def load_solution(I, path):
    d = json.load(open(path))
    choice = [[] for _ in I.flows]
    for e in d["x"]:
        if e["n"] > 0:
            choice[I.routes[e["route"]]["flow"]].append((e["route"], e["n"]))
    y = {(e["from"], e["to"]): e["n"] for e in d["y"] if e["n"] > 0}
    return choice, y

def save_solution(I, choice, y, path):
    x = [{"route": r, "n": n} for ch in choice for r, n in ch if n > 0]
    yy = [{"from": a, "to": b, "n": n} for (a, b), n in y.items() if n > 0]
    json.dump({"x": x, "y": yy}, open(path, "w"))

def scenario_x(I, choice, s, flows=None):
    """x^s après reroutage, pour les flux donnés (tous par défaut). None si un flux n'a plus de route."""
    xs = {}
    for f in flows if flows is not None else range(len(I.flows)):
        ch = choice[f]
        alive = [(r, n) for r, n in ch if not I.is_down(r, s)]
        if not alive:
            return None
        if len(alive) < len(ch):
            xs[alive[0][0]] = I.flows[f]["n"]
        else:
            for r, n in ch:
                xs[r] = n
    return xs
def evaluate(I, choice, y):
    errors = []
    for f, ch in enumerate(choice):
        if len(ch) > 2 or sum(n for _, n in ch) != I.flows[f]["n"]:
            errors.append(f"flux {f}")
    out_, in_, site_ = defaultdict(int), defaultdict(int), defaultdict(int)
    xnom = {r: n for ch in choice for r, n in ch}
    for (r1, r2), n in y.items():
        R1, R2 = I.routes[r1], I.routes[r2]
        if R1["carrier"] != R2["carrier"] or I.flows[R1["flow"]]["t_arr"] != I.flows[R2["flow"]]["t_dep"]:
            errors.append(f"y {r1}->{r2} incompatible")
        out_[r1] += n
        in_[r2] += n
        site_[I.flows[R1["flow"]]["t_arr"]] += n
    for r, v in out_.items():
        if v > xnom.get(r, 0): errors.append(f"route {r} donne trop")
    for r, v in in_.items():
        if v > xnom.get(r, 0): errors.append(f"route {r} reçoit trop")
    for t, v in site_.items():
        if v > I.sites[t]["reutil"]: errors.append(f"site {t} reutil")
    costs = []
    for s in range(I.S):
        xs = scenario_x(I, choice, s)
        if xs is None:
            errors.append(f"scénario {s} : flux sans route")
            costs.append(float("inf"))
            continue
        port, load, e = defaultdict(int), defaultdict(int), set()
        transport = 0
        for r, n in xs.items():
            R = I.routes[r]
            f = I.flows[R["flow"]]
            transport += R["kappa"] * n
            port[R["p_dep"]] += n
            port[R["p_arr"]] += n
            load[R["carrier"]] += n
            e.add((R["carrier"], f["t_dep"]))
            e.add((R["carrier"], f["t_arr"]))
        for p, v in port.items():
            if v > I.ports[p]["manut"]: errors.append(f"s{s} port {p}")
        nsites = defaultdict(int)
        for m, _ in e:
            nsites[m] += 1
        for m, v in load.items():
            if v > I.carriers[m]["trans"]: errors.append(f"s{s} trans {m}")
            if 0 < v < I.thr[m]: errors.append(f"s{s} alpha {m}")
            if nsites[m] > I.carriers[m]["sites"]: errors.append(f"s{s} sites {m}")
        savings = sum(I.gain(a, b) * n for (a, b), n in y.items() if not I.is_down(a, s) and not I.is_down(b, s))
        fixed = sum(I.carriers[m]["fixed_cost"] for m, _ in e)
        costs.append(transport - savings + fixed)
    return errors, costs
class Model:
    def __init__(self):
        self.lb, self.ub, self.cost, self.integer, self.start = [], [], [], [], []
        self.row_lb, self.row_ub, self.row_idx, self.row_val = [], [], [], []
    def var(self, lb, ub, integer=False, start=0.0):
        self.lb.append(lb); self.ub.append(ub); self.cost.append(0.0)
        self.integer.append(integer); self.start.append(start)
        return len(self.lb) - 1
    def row(self, lb, ub, terms):  # terms : liste de (colonne, coefficient)
        merged = defaultdict(float)  # une même colonne peut apparaître deux fois (route SPOT : même port
        for c, v in terms:           # au départ et à l'arrivée) : on additionne les coefficients
            merged[c] += v
        self.row_lb.append(lb); self.row_ub.append(ub)
        self.row_idx.append(list(merged)); self.row_val.append(list(merged.values()))
    def solve(self, time_limit, threads=2):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("time_limit", time_limit)
        h.setOptionValue("threads", threads)
        h.setOptionValue("mip_rel_gap", 1e-6)
        n = len(self.lb)
        h.addVars(n, np.array(self.lb, float), np.array(self.ub, float))
        h.changeColsCost(n, np.arange(n, dtype=np.int32), np.array(self.cost))
        ints = [i for i in range(n) if self.integer[i]]
        h.changeColsIntegrality(len(ints), np.array(ints, dtype=np.int32),
                                np.full(len(ints), highspy.HighsVarType.kInteger))
        starts, idx, val = [0], [], []
        for ri, rv in zip(self.row_idx, self.row_val):
            idx += ri; val += rv; starts.append(len(idx))
        status = h.addRows(len(self.row_lb), np.array(self.row_lb, float), np.array(self.row_ub, float), len(idx),
                           np.array(starts[:-1], dtype=np.int32), np.array(idx, dtype=np.int32), np.array(val, float))
        if status != highspy.HighsStatus.kOk:
            raise RuntimeError("HiGHS a refusé les contraintes du modèle")
        sol = highspy.HighsSolution()
        sol.col_value = list(map(float, self.start))
        h.setSolution(sol)  # point de départ : la solution actuelle
        # garde-fou : HiGHS dépasse parfois sa limite de temps ; on l'interrompt nous-mêmes
        watchdog = threading.Timer(time_limit + 5, h.cancelSolve)
        watchdog.start()
        try:
            h.run()
        finally:
            watchdog.cancel()
        info = h.getInfo()
        self.status = h.modelStatusToString(h.getModelStatus())
        self.last_obj, self.last_bound = info.objective_function_value, info.mip_dual_bound  # pour le diagnostic
        if info.primal_solution_status != 2:  # 2 = solution réalisable disponible
            return None
        return h.getSolution().col_value
# Le sous-problème PLNE : seuls les flux de `free` peuvent changer
def solve_subproblem(I, choice, y, free, time_limit, lam=0.05, n_cheap=10, n_present=8, focus=None, extra=None):
    S = I.S
    free = sorted(free)
    free_set = set(free)
    fixed_flows = [f for f in range(len(I.flows)) if f not in free_set]
    # --- 1. Contribution CONSTANTE des flux fixés, scénario par scénario ---
    c_trans = [0] * S
    c_port = [defaultdict(int) for _ in range(S)]
    c_load = [defaultdict(int) for _ in range(S)]
    c_e = [set() for _ in range(S)]
    for s in range(S):
        for r, n in scenario_x(I, choice, s, fixed_flows).items():
            R = I.routes[r]
            f = I.flows[R["flow"]]
            c_trans[s] += R["kappa"] * n
            c_port[s][R["p_dep"]] += n
            c_port[s][R["p_arr"]] += n
            c_load[s][R["carrier"]] += n
            c_e[s].add((R["carrier"], f["t_dep"]))
            c_e[s].add((R["carrier"], f["t_arr"]))
    x_fixed = {r: n for f in fixed_flows for r, n in choice[f]}
    # --- 2. Routes candidates des flux libres ---
    cand = {}
    for f in free:
        F = I.flows[f]
        c = [r for r, _ in choice[f]]  # routes actuelles (pour que la solution actuelle reste possible)
        c += I.by_kappa[f][:n_cheap]   # les moins chères
        present = [r for r in I.by_kappa[f]  # compagnies déjà là aux deux bouts : pas de nouveau coût fixe
                   if (I.routes[r]["carrier"], F["t_dep"]) in c_e[0] and (I.routes[r]["carrier"], F["t_arr"]) in c_e[0]]
        c += present[:n_present]
        if focus is not None:  # voisinage ciblé : on propose aussi les routes de cette compagnie
            c += [r for r in I.by_kappa[f] if I.routes[r]["carrier"] == focus][:4]
        c += (extra or {}).get(f, [])  # routes imposées (croisement : celles des autres solutions)
        c.append(I.spot_route[f])
        cand[f] = list(dict.fromkeys(c))  # sans doublons, ordre conservé
    M = Model()
    cur = {r: n for f in free for r, n in choice[f]}
    # --- 3. Variables de décision : z_r (route utilisée), x_r (conteneurs en nominal) ---
    z, x = {}, {}
    for f in free:
        n = I.flows[f]["n"]
        for r in cand[f]:
            z[r] = M.var(0, 1, True, 1 if r in cur else 0)
            x[r] = M.var(0, n, True, cur.get(r, 0))
        M.row(n, n, [(x[r], 1) for r in cand[f]])          # tous les conteneurs : sum x = n_f
        M.row(-INF, 2, [(z[r], 1) for r in cand[f]])        # au plus 2 routes
        for r in cand[f]:
            M.row(0, INF, [(x[r], 1), (z[r], -1)])          # z = 1  =>  x >= 1
            M.row(-INF, 0, [(x[r], 1), (z[r], -n)])         # z = 0  =>  x = 0
    # --- 4. Reroutage : x^s_r pour chaque scénario ---
    # xs[(r, s)] = colonne qui porte x^s_r (absente si r tombe dans s)
    xs = {}
    for f in free:
        n = I.flows[f]["n"]
        cur_xs = [scenario_x(I, choice, s, [f]) for s in range(S)]
        for s in range(S):
            alive = [r for r in cand[f] if not I.is_down(r, s)]
            if len(alive) == len(cand[f]):  # aucune candidate ne tombe : x^s = x
                for r in alive:
                    xs[(r, s)] = x[r]
                continue
            if not alive:  # ne devrait pas arriver : SPOT ne tombe jamais
                raise RuntimeError("aucune route candidate ne survit")
            M.row(1, INF, [(z[r], 1) for r in alive])       # au moins une route utilisée survit
            for r in alive:
                xs[(r, s)] = M.var(0, n, False, cur_xs[s].get(r, 0))
                M.row(0, INF, [(xs[(r, s)], 1), (x[r], -1)])     # x^s >= x
                M.row(-INF, 0, [(xs[(r, s)], 1), (z[r], -n)])    # x^s = 0 si la route n'est pas utilisée
            M.row(n, n, [(xs[(r, s)], 1) for r in alive])        # le flux est entièrement acheminé
    # --- 5. Réutilisations y (variables continues, arrondies ensuite) ---
    used = set(x_fixed) | set(x)
    arcs = []
    for r1 in used:
        R1 = I.routes[r1]
        t = I.flows[R1["flow"]]["t_arr"]
        if I.sites[t]["reutil"] == 0:
            continue
        for r2 in I.dep_at[(t, R1["carrier"])]:
            if r2 in used and (r1 in x or r2 in x or (r1, r2) in y):
                arcs.append((r1, r2, t))
    # les arcs entre deux routes fixées sont gardés aussi : on réoptimise toutes les réutilisations
    for (r1, r2) in y:
        if r1 in x_fixed and r2 in x_fixed and (r1, r2, I.flows[I.routes[r1]["flow"]]["t_arr"]) not in arcs:
            arcs.append((r1, r2, I.flows[I.routes[r1]["flow"]]["t_arr"]))
    arcs = list(dict.fromkeys(arcs))
    yv = {}
    out_, in_, site_ = defaultdict(list), defaultdict(list), defaultdict(list)
    for r1, r2, t in arcs:
        yv[(r1, r2)] = M.var(0, INF, False, y.get((r1, r2), 0))
        out_[r1].append(yv[(r1, r2)]); in_[r2].append(yv[(r1, r2)]); site_[t].append(yv[(r1, r2)])
    for group in (out_, in_):
        for r, cols in group.items():
            if r in x:
                M.row(-INF, 0, [(c, 1) for c in cols] + [(x[r], -1)])
            else:
                M.row(-INF, x_fixed[r], [(c, 1) for c in cols])
    for t, cols in site_.items():
        M.row(-INF, I.sites[t]["reutil"], [(c, 1) for c in cols])
    # --- 6. Contraintes par scénario + coût du scénario ---
    eta = M.var(-INF, INF)
    cost_rows = []
    for s in range(S):
        cur_xs = scenario_x(I, choice, s)
        port_terms, load_terms, touch = defaultdict(list), defaultdict(list), defaultdict(list)
        cost_terms = []
        for f in free:
            F = I.flows[f]
            for r in cand[f]:
                if (r, s) not in xs:
                    continue
                R = I.routes[r]
                col = xs[(r, s)]
                port_terms[R["p_dep"]].append(col)
                port_terms[R["p_arr"]].append(col)
                load_terms[R["carrier"]].append(col)
                cost_terms.append((col, R["kappa"]))
                if R["carrier"] != I.spot:
                    touch[(R["carrier"], F["t_dep"])].append(z[r])
                    touch[(R["carrier"], F["t_arr"])].append(z[r])
        # ports
        for p, cols in port_terms.items():
            M.row(-INF, I.ports[p]["manut"] - c_port[s][p], [(c, 1) for c in cols])
        # compagnies : capacité et seuil alpha
        cur_load = defaultdict(int)
        for r, n in cur_xs.items():
            cur_load[I.routes[r]["carrier"]] += n
        for m, cols in load_terms.items():
            trans, const = I.carriers[m]["trans"], c_load[s][m]
            M.row(-INF, trans - const, [(c, 1) for c in cols])
            if m == I.spot or I.thr[m] == 0:
                continue
            if const > 0:  # déjà sollicitée par les flux fixés : il faut atteindre le seuil
                if I.thr[m] > const:
                    M.row(I.thr[m] - const, INF, [(c, 1) for c in cols])
            else:  # w = 1 si la compagnie est sollicitée
                w = M.var(0, 1, True, 1 if cur_load[m] > 0 else 0)
                M.row(0, INF, [(c, 1) for c in cols] + [(w, -I.thr[m])])
                M.row(-INF, 0, [(c, 1) for c in cols] + [(w, -trans)])
        # couples (compagnie, site) : coût fixe et nombre de sites
        e_cols = defaultdict(list)
        cur_e = {(I.routes[r]["carrier"], I.flows[I.routes[r]["flow"]][k]) for r in cur_xs for k in ("t_dep", "t_arr")}
        for (m, t), zs in touch.items():
            if (m, t) in c_e[s]:
                continue  # déjà payé par les flux fixés
            e = M.var(0, 1, True, 1 if (m, t) in cur_e else 0)
            for zc in set(zs):
                M.row(0, INF, [(e, 1), (zc, -1)])  # une route utilisée qui survit active le couple
            e_cols[m].append(e)
            cost_terms.append((e, I.carriers[m]["fixed_cost"]))
        for m, cols in e_cols.items():
            already = sum(1 for (mm, _) in c_e[s] if mm == m)
            M.row(-INF, I.carriers[m]["sites"] - already, [(c, 1) for c in cols])
        # réutilisations vivantes dans s
        for (r1, r2), col in yv.items():
            if not I.is_down(r1, s) and not I.is_down(r2, s):
                cost_terms.append((col, -I.gain(r1, r2)))
        const_cost = c_trans[s] + sum(I.carriers[m]["fixed_cost"] for m, _ in c_e[s])
        # eta >= C_s   <=>   eta - (termes variables) >= constante
        M.row(const_cost, INF, [(eta, 1)] + [(c, -v) for c, v in cost_terms])
        cost_rows.append(cost_terms)
    # objectif : pire scénario + un peu de la moyenne (pour départager)
    M.cost[eta] = 1.0
    for terms in cost_rows:
        for c, v in terms:
            M.cost[c] += lam * v / S
    _, costs = evaluate(I, choice, y)
    M.start[eta] = max(costs)
    vals = M.solve(time_limit)
    solve_subproblem.last = (M.start[eta], getattr(M, "last_obj", None), getattr(M, "last_bound", None))
    solve_subproblem.status = getattr(M, "status", "?")
    if vals is None:
        return None
    new_choice = [list(ch) for ch in choice]
    for f in free:
        new_choice[f] = [(r, int(round(vals[x[r]]))) for r in cand[f] if round(vals[x[r]]) > 0]
    new_y = {k: int(math.floor(vals[c] + 1e-6)) for k, c in yv.items() if vals[c] > 1 - 1e-6}
    for k, n in y.items():  # arcs non modélisés : conservés tels quels
        if k not in yv and k[0] in x_fixed and k[1] in x_fixed:
            new_y[k] = n
    return new_choice, new_y
def nominal_sites(I, choice):
    """Pour chaque compagnie, l'ensemble des sites avec lesquels elle échange en nominal."""
    e = defaultdict(set)
    for ch in choice:
        for r, _ in ch:
            R = I.routes[r]
            f = I.flows[R["flow"]]
            e[R["carrier"]] |= {f["t_dep"], f["t_arr"]}
    return e

def pick_neighborhood(I, choice, costs, size, rng):
    """Renvoie (nom du voisinage, flux libérés, compagnie ciblée ou None)."""
    kind = rng.choice(["site", "site", "compagnie", "pire", "hasard", "echange", "echange", "activation",
                       "port", "port", "port"])
    flows = list(range(len(I.flows)))
    if kind == "port":  # un port presque plein : qui mérite d'y passer ? (les autres vont ailleurs ou sur SPOT)
        load = defaultdict(int)
        for ch in choice:
            for r, n in ch:
                load[I.routes[r]["p_dep"]] += n
                load[I.routes[r]["p_arr"]] += n
        full = [p for p in load if I.ports[p]["code"] != "SPOT" and load[p] > 0.9 * I.ports[p]["manut"]]
        p = rng.choice(full)
        touches = lambda r: p in (I.routes[r]["p_dep"], I.routes[r]["p_arr"])
        pool = [f for f in flows if any(touches(r) for r, _ in choice[f])
                or any(touches(r) for r in I.by_kappa[f][:6])]
        if len(pool) > size:
            pool = rng.sample(pool, size)
        return kind, pool, None
    carriers = [c["id"] for c in I.carriers if c["id"] != I.spot]
    if kind in ("echange", "activation"):
        e = nominal_sites(I, choice)
        if kind == "activation":
            m = rng.choice(carriers)
            # flux qui ont une route chez m, les plus gros d'abord (il faut beaucoup de volume pour le seuil)
            pool = sorted((f for f in flows if any(I.routes[r]["carrier"] == m for r in I.flows[f]["routes"])),
                          key=lambda f: -I.flows[f]["n"])[: 2 * size]
            pool = rng.sample(pool, min(len(pool), size + 15))
            return kind, pool, m
        # échange : la compagnie m quitte un site t_out et s'installe sur un site t_in
        m = rng.choice([c for c in carriers if e[c]] or carriers)
        t_out = rng.choice(sorted(e[m])) if e[m] else None
        reachable = {I.flows[I.routes[r]["flow"]][k] for r in range(len(I.routes)) if I.routes[r]["carrier"] == m
                     for k in ("t_dep", "t_arr")}
        t_in = rng.choice(sorted(reachable - e[m])) if reachable - e[m] else None
        pool = [f for f in flows
                if (t_out in (I.flows[f]["t_dep"], I.flows[f]["t_arr"]) and any(I.routes[r]["carrier"] == m for r, _ in choice[f]))
                or (t_in in (I.flows[f]["t_dep"], I.flows[f]["t_arr"])
                    and any(I.routes[r]["carrier"] == m for r in I.flows[f]["routes"]))]
        if len(pool) > size + 15:
            pool = rng.sample(pool, size + 15)
        return kind, pool, m
    if kind == "site":
        t = rng.randrange(len(I.sites))
        pool = [f for f in flows if t in (I.flows[f]["t_dep"], I.flows[f]["t_arr"])]
    elif kind == "compagnie":
        m = rng.choice([c["id"] for c in I.carriers if c["id"] != I.spot])
        pool = [f for f in flows if any(I.routes[r]["carrier"] == m for r, _ in choice[f])]
    elif kind == "pire":  # les flux reroutés dans l'un des 3 pires scénarios
        s = int(rng.choice(np.argsort(costs)[-3:]))
        pool = [f for f in flows if any(I.is_down(r, s) for r, _ in choice[f])]
    else:
        pool = flows
    if len(pool) > size:
        pool = rng.sample(pool, size)
    if len(pool) < size // 2:  # compléter au hasard
        pool = list(set(pool) | set(rng.sample(flows, size // 2)))
    return kind, pool, None

def main():
    inst_path, start_path, out_path = sys.argv[1:4]
    budget = float(sys.argv[4]) if len(sys.argv) > 4 else 300
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    rng = random.Random(seed)
    I = Instance(inst_path)
    choice, y = load_solution(I, start_path)
    errors, costs = evaluate(I, choice, y)
    assert not errors, errors[:5]
    best = (max(costs), sum(costs))
    print(f"{I.name} : départ {best[0]:,}".replace(",", " "), flush=True)
    # taille du voisinage adaptative : on l'agrandit quand on ne trouve plus rien
    size = int(sys.argv[6]) if len(sys.argv) > 6 else 25  # taille de départ du voisinage
    fails, t0, it = 0, time.time(), 0
    while time.time() - t0 < budget:
        it += 1
        if fails >= 10:
            size, fails = min(size + 10, 90), 0
            print(f"  -> voisinage agrandi à {size} flux", flush=True)
        kind, free, focus = pick_neighborhood(I, choice, costs, size, rng)
        if not free:
            continue
        res = solve_subproblem(I, choice, y, free, time_limit=min(10 + size, budget - (time.time() - t0) + 1),
                               focus=focus)
        fails += 1
        if res is None:
            continue
        new_choice, new_y = res
        new_errors, new_costs = evaluate(I, new_choice, new_y)
        cand = (max(new_costs), sum(new_costs))
        if not new_errors and cand < best:
            gain = best[0] - cand[0]
            choice, y, costs, best = new_choice, new_y, new_costs, cand
            if gain > 0:
                fails = 0
            save_solution(I, choice, y, out_path)
            print(f"  it {it:3d} [{kind:9s} {len(free):2d} flux] pire = {best[0]:,}  (-{gain:,})  "
                  f"{time.time() - t0:5.0f} s".replace(",", " "), flush=True)
        elif new_errors:
            print(f"  it {it:3d} : solution rejetée ({new_errors[0]})", flush=True)
    save_solution(I, choice, y, out_path)
    print(f"{I.name} : final {best[0]:,} après {it} sous-problèmes".replace(",", " "))

if __name__ == "__main__":
    main()
