# Formalisation du problème

Reformulation du sujet du hackathon. La section 10 résume les trois instances, qui ne sont pas incluses dans ce dépôt.

## 0. En une phrase

Pour chaque instance, choisir **avant l'incident** la répartition des conteneurs sur une ou deux routes par flux, ainsi qu'un plan de réutilisation des vides, de façon à rester réalisable dans **tous** les scénarios et à minimiser le coût du **pire** scénario.

C'est un problème d'optimisation robuste min-max en nombres entiers, **sans recours** : après l'incident, rien n'est réoptimisé.

## 1. Données

### Ensembles

| Symbole | Contenu | JSON |
|---|---|---|
| P | ports, dont le port virtuel SPOT | `ports` |
| T | sites terrestres | `sites` |
| M | compagnies, dont SPOT | `carriers` |
| F | flux | `flows` |
| R | routes, partitionnées en R(f), f ∈ F | `routes` |
| S | scénarios, dont au moins un nominal | `scenarios` |

### Paramètres

| Symbole | Sens | JSON |
|---|---|---|
| manut(p) | capacité de manutention du port | `ports.manut` |
| reutil(t) | capacité de réutilisation du site | `sites.reutil` |
| c(t,p) | camion, par conteneur et par trajet, symétrique | `sites.ports.cost` |
| trans(m) | capacité de transport | `carriers.trans` |
| sites(m) | nombre maximal de sites servis | `carriers.sites` |
| c(m) | coût fixe par couple (compagnie, site) | `carriers.fixed_cost` |
| α ∈ [0,1] | taux de remplissage minimal d'une compagnie sollicitée | `meta.alpha` |
| n_f | conteneurs du flux f | `flows.n` |
| t⁺_f, t⁻_f | site de départ, site d'arrivée | `flows.t_dep`, `flows.t_arr` |
| f(r), m(r) | flux et compagnie de la route | `routes.flow`, `routes.carrier` |
| p⁺_r, p⁻_r | port de départ, port d'arrivée | `routes.p_dep`, `routes.p_arr` |
| c_r | coût maritime par conteneur | `routes.cost` |
| R(s) | routes indisponibles dans le scénario s | `scenarios.routes` |

SPOT s'identifie par `name = "SPOT"` (compagnie) et `code = "SPOT"` (port). Les identifiants commencent à 0.

### Grandeurs dérivées

- a_r = c(t⁺_{f(r)}, p⁺_r) : camion côté départ.
- b_r = c(p⁻_r, t⁻_{f(r)}) : camion côté arrivée.
- **κ_r = 2·a_r + c_r + 2·b_r** : coût complet d'un conteneur sur r, sans réutilisation.
- **A** = couples ordonnés (r, r') tels que t⁻_{f(r)} = t⁺_{f(r')} **et** m(r) = m(r').
- **g_{rr'} = b_r + a_{r'}** : gain d'une réutilisation de r vers r'.
- δ_r^s = 1 si r ∈ R(s), 0 sinon.

## 2. Décisions

- x_r ∈ ℕ, pour r ∈ R : conteneurs du flux f(r) placés sur r.
- y_{rr'} ∈ ℕ, pour (r,r') ∈ A : vides passant de l'arrivée de r au départ de r'.

Hors de A, y vaut zéro. Les deux variables sont fixées une seule fois, avant de connaître le scénario.

## 3. Reroutage (subi, non décidé)

Soit U_f = {r ∈ R(f) : x_r > 0}. Pour chaque scénario s et chaque flux f :

| Situation | Effet |
|---|---|
| aucune route de U_f ne tombe | x_r^s = x_r |
| U_f = {r₁, r₂} et seule r₁ tombe | x_{r₁}^s = 0 et x_{r₂}^s = n_f |
| toutes les routes de U_f tombent | **solution irréalisable** |

Réutilisations : y_{rr'}^s = y_{rr'} · (1 − δ_r^s) · (1 − δ_{r'}^s).

Échanges : e_{m,t}^s = 1 s'il existe r avec m(r) = m, x_r^s > 0 et t ∈ {t⁺_{f(r)}, t⁻_{f(r)}} ; sinon 0.

## 4. Objectif

Coût du scénario s :

> C_s = Σ_{r ∈ R} κ_r · x_r^s − Σ_{(r,r') ∈ A} g_{rr'} · y_{rr'}^s + Σ_{m ∈ M} Σ_{t ∈ T} c(m) · e_{m,t}^s

Objectif par instance : **min_{x,y} max_{s ∈ S} C_s**.

Score de l'équipe : somme de cette valeur sur toutes les instances (à minimiser).

## 5. Contraintes

Toutes doivent tenir pour **chaque** s ∈ S, nominal compris.

| n° | Contrainte | Énoncé |
|---|---|---|
| C1 | intégrité | x_r^s, y_{rr'}^s entiers ≥ 0 |
| C2 | demande | Σ_{r ∈ R(f)} x_r^s = n_f |
| C3 | deux routes au plus | nombre de r ∈ R(f) avec x_r^s > 0 ≤ 2 |
| C4 | vides fournis | Σ_{r'} y_{rr'}^s ≤ x_r^s |
| C5 | vides reçus | Σ_{r'} y_{r'r}^s ≤ x_r^s |
| C6 | compatibilité | y_{rr'}^s > 0 seulement si (r,r') ∈ A |
| C7 | capacité des sites | Σ_{(r,r') ∈ A : t⁻_{f(r)} = t} y_{rr'}^s ≤ reutil(t) |
| C8 | ports | Σ_{r : p⁺_r = p} x_r^s + Σ_{r : p⁻_r = p} x_r^s ≤ manut(p) |
| C9 | capacité compagnie | L_m^s ≤ trans(m), avec L_m^s = Σ_{r : m(r) = m} x_r^s |
| C10 | sites par compagnie | Σ_{t ∈ T} e_{m,t}^s ≤ sites(m) |
| C11 | minimum α (sauf SPOT) | L_m^s = 0 ou L_m^s ≥ α · trans(m) |

## 6. Levée des ambiguïtés

### 6.1 Tranché par le sujet (explicitement ou par déduction directe)

1. **Une route de secours doit porter au moins 1 conteneur en nominal.** Avec x_r = 0, la route n'est pas « empruntée » et ne reçoit rien en cas de panne.
2. **Ce conteneur de secours a un prix.** Il déclenche le coût fixe sur les deux sites, compte dans sites(m), dans les ports, et oblige la compagnie à atteindre α · trans(m).
3. **Une route unique n'est permise que si elle ne figure dans aucun R(s).** Une route SPOT remplit toujours cette condition.
4. **SPOT n'est pas un secours automatique.** Pour en bénéficier, il faut y placer au moins 1 conteneur dès le nominal.
5. **Un flux avec n_f = 1 ne peut pas être dédoublé.** Sa route doit ne jamais tomber.
6. **Le report est total et non choisi** : la route survivante reçoit n_f, même si une autre répartition serait meilleure.
7. **Les coûts fixes suivent le scénario**, pas le nominal. Une compagnie dont toutes les routes tombent n'est pas payée dans ce scénario.
8. **Les conteneurs perdus ne coûtent rien** : seul x^s est facturé.
9. **Un coût fixe est compté une fois par couple (m,t)**, même avec plusieurs flux, au départ comme à l'arrivée.
10. **Aucune nouvelle réutilisation après incident**, même si la route survivante porte davantage de conteneurs.
11. **La réutilisation exige même site et même compagnie, pas même port.**
12. **La réutilisation est facultative**, et les cycles entre flux sont permis.
13. **C4 et C5 sont indépendantes** : un même conteneur peut recevoir un vide au départ et en fournir un à l'arrivée.
14. **C7 compte chaque conteneur réutilisé une seule fois.**
15. **C8 additionne départs et arrivées.** Une route SPOT (même port aux deux bouts) compte donc double sur le port SPOT. Les vides ne comptent pas.
16. **C9 et C11 ne portent que sur les conteneurs transportés en mer (x)**, pas sur y.
17. **C11 s'applique scénario par scénario** : un report peut faire passer une compagnie sous le seuil, ou au-dessus de trans(m).
18. **SPOT** : jamais en panne, exemptée de C11, coût fixe nul, capacités suffisantes. Son camion n'est pas gratuit (l'exemple JSON donne un coût de 108 vers le port 9, qui est le port SPOT).
19. **La réutilisation sur SPOT est permise** : aucune exception n'est écrite à la règle « même compagnie ».
20. **Il n'y a ni temps ni délais dans le modèle.** « Le temps imparti » du contexte ne crée aucune contrainte.
21. **Il n'y a pas de probabilités** : seul le pire scénario compte. Les mécanismes qui génèrent S n'interviennent pas dans le modèle.
22. **`loc`, `name`, `code`** ne servent qu'à l'affichage, hormis l'identification de SPOT.

### 6.2 Points non tranchés par le sujet, réglés par les instances

| Point | Constat | Conclusion |
|---|---|---|
| Arrondi de α · trans(m) | 10 seuils non entiers ; le plafond est le même en calcul exact et flottant | exiger L_m^s ≥ plafond de α · trans(m) |
| Réutilisation d'une route vers elle-même | aucun flux avec t⁺_f = t⁻_f | sans objet |
| Capacité du port SPOT | manut = 2 · Σ n_f exactement, trans = Σ n_f | suffisante ; cohérent avec le double comptage de C8 |
| Flux à un seul conteneur | minimum n_f = 3 | sans objet |
| Nombre et tailles des instances | trois fichiers dans le dossier | voir section 10 |

## 7. Formulation linéaire équivalente

Elle remplace la règle de reroutage « si… alors » par des contraintes linéaires.

**Variables** : x, y, plus z_r ∈ {0,1} (route empruntée), x_r^s ≥ 0 entier, e_{m,t}^s et w_m^s ∈ {0,1} (compagnie sollicitée), η (pire coût).

**Objectif** : min η, avec η ≥ C_s pour tout s.

**Nominal**

- Σ_{r ∈ R(f)} x_r = n_f
- z_r ≤ x_r ≤ n_f · z_r
- Σ_{r ∈ R(f)} z_r ≤ 2
- C4 à C7 écrites sur x et y

**Reroutage, pour chaque s**

- x_r^s = 0 si r ∈ R(s)
- x_r ≤ x_r^s ≤ n_f · z_r si r ∉ R(s)
- Σ_{r ∈ R(f)} x_r^s = n_f

Avec au plus deux routes, ces trois lignes reproduisent exactement le tableau de la section 3, cas irréalisable compris.

**Compagnies et ports, pour chaque s**

- e_{m,t}^s ≥ z_r pour toute route r ∉ R(s) de la compagnie m touchant le site t
- C8 et C10
- plafond(α · trans(m)) · w_m^s ≤ L_m^s ≤ trans(m) · w_m^s (borne basse supprimée pour SPOT)

**Simplification** : C4 à C7 n'ont besoin d'être imposées qu'en nominal. En scénario, y ne peut que diminuer, et une route survivante porte au moins x_r.

## 8. Conséquences à garder en tête

- **Une solution réalisable existe toujours** : tout sur SPOT, avec y = 0.
- **Le nominal n'est pas forcément le scénario le moins cher ni le plus cher.**
- **Le meilleur y n'est pas forcément celui qui maximise le gain nominal** : chaque scénario détruit des réutilisations différentes.

## 9. Livrables et règles

- Un fichier JSON par instance : `x` (liste de `route`, `n`) et `y` (liste de `from`, `to`, `n`).
- Seules les valeurs non nulles ; chaque route ou couple apparaît au plus une fois.
- Un `.zip` du code source à chaque soumission ; 3000 lignes au maximum.
- Une seule contrainte violée sur une instance : **équipe non classée**.
- Temps de calcul de quelques minutes : recommandation, pas contrainte.
- Langages, bibliothèques et IA générative autorisés.

## 10. Ce que montrent les instances

### 10.1 Base commune

Les ports, sites, compagnies, flux et routes sont **identiques** dans les trois fichiers. Seuls α, les scénarios et la description changent.

| Grandeur | Valeur |
|---|---|
| ports / sites / compagnies | 55 / 48 / 11, SPOT compris |
| flux / routes | 213 / 4 407 |
| conteneurs Σ n_f | 76 783 (n_f de 3 à 10 201, médiane 104) |
| routes hors SPOT par flux | de 2 à 76, plus exactement une route SPOT |
| couples compatibles, taille de A | 120 880 |
| sites avec reutil(t) > 0 | 14 sur 48 ; tous les couples de A sont sur ces sites |
| conteneurs réutilisables au plus | 21 004 (Σ reutil) |
| sites(m), hors SPOT | de 6 à 15 |

Les identifiants, la cohérence entre flux et routes et l'accessibilité des ports en camion ont été vérifiés sans anomalie.

La route SPOT d'un flux a toujours un coût complet κ_r strictement supérieur à toutes ses autres routes (rapport médian à la moins chère : 2,3).

### 10.2 Différences entre instances

| | alliances | reliability | strikes |
|---|---|---|---|
| α | 0,15 | 0,05 | 0,15 |
| scénarios, nominal compris (le nominal est le n° 0) | 17 | 31 | 38 |
| routes indisponibles par incident, médiane / max (nominal compris) | 1 056 / 1 896 | 358 / 515 | 234 / 619 |
| routes hors SPOT qui ne tombent jamais | 0 | 1 841 sur 4 194 | 0 |
| flux ayant une route hors SPOT sûre à elle seule | 0 | 185 | 0 |
| flux devant garder SPOT parmi leurs routes | 0 | 6 (4 530 conteneurs, 5,9 %) | 52 (5 731 conteneurs, 7,5 %) |

- **alliances** : des compagnies entières tombent, jusqu'à trois à la fois. Les deux routes d'un flux doivent venir de compagnies jamais arrêtées ensemble.
- **reliability** : les offres les moins chères sont surtout touchées ; arbitrage entre prix et fiabilité.
- **strikes** : des pays sont bloqués pour certaines compagnies.

Dans `alliances` et `strikes`, un flux a donc soit exactement deux routes, soit une seule route SPOT.

### 10.3 Borne supérieure de référence

La solution « tout sur SPOT, y = 0 » coûte **515 357 081 USD** par instance, soit 1 546 071 243 USD au total.
