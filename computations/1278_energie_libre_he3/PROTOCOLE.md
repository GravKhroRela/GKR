# 1278 — PROTOCOLE : l'équation d'état de la GKR dérivée de l'énergie libre BCS de l'hélium 3

Écrit le 20 décembre 2026, avant tout calcul. V lit ce fichier et V/CONTEXTE.md ; jamais E/.

## Question

La v28 affirme [D, I] que l'énergie des couches de la GKR est l'énergie de condensation BCS de la phase polaire de l'hélium 3 fermée par une composante transverse (famille polaire → PdB). Le dossier 1267 l'a établi pour une famille d'essai et a trouvé la pente profonde 0,4965 avec une densité d'états polaire coupée à 3 Δ_P. Ce dossier part au contraire de l'énergie libre de couplage faible standard de l'hélium 3 (appariement triplet p, T = 0, coupure en ε à ω_c ≫ Δ), et demande ce qui de la loi de la GKR en sort sans hypothèse supplémentaire, ce qui demande une hypothèse, et ce que les données en disent. Règle : analytique d'abord, le numérique sert de contrôle.

## Questions

1. **Spectre et décomposition [D attendu]** : pour la famille PdB d(k) = Δ_∥ ẑ k_z + Δ_⊥ (x̂ k_x + ŷ k_y), montrer que E_k² = ε² + Δ_e² μ² + y² avec y = Δ_⊥, Δ_e² = Δ_∥² − Δ_⊥², μ = cos θ_k. En déduire que la partie de l'énergie de quasi-particules qui dépend de y à Δ_e fixé est −∫ N_pol(E)[√(E² + y²) − E] dE, avec N_pol la densité d'états de la phase polaire de gap Δ_e. Donner N_pol exactement ; montrer qu'elle est exactement linéaire sous Δ_e et donner la queue. Contrôle : retrouver Δ_P(0)/k_BT_c de la phase polaire en couplage faible.

2. **La criticité en langage hélium 3 [D attendu]** : avec des couplages λ_∥ (composante polaire) et λ_⊥ (composantes transverses, réduits par la brisure de paires), écrire le coefficient du terme en y² de l'énergie de la phase polaire à T = 0 et la condition qu'il s'annule. L'exprimer comme un rapport T_c⊥/T_c∥ des températures critiques de couplage faible des deux canaux. Montrer qu'il ne dépend pas de la variable tenue fixe (Δ_∥ ou Δ_e). Dire si la relaxation de Δ_e à y fixé change le terme en y³ ; sinon, à quel ordre elle agit.

3. **La GKR comme hélium 3 tronqué [D attendu]** : on coupe la densité polaire à une énergie de quasi-particule W Δ_e (W ≥ 1), on la normalise au couplage critique et on fixe l'unité par ρ(0) = 3 (même pente que la GKR). Montrer que W = 1 redonne exactement l'énergie des couches de la GKR. Pour W quelconque, donner en forme fermée : la normalisation, a_sat/a_prof = 2ρ(0)⟨Δ⟩, le coefficient C de l'approche du plateau (formule de la v28 : C = 1/2 − pf⟨Δ⁻²⟩/8ρ(0)²) et vérifier C(1) = 5/8. Comportement pour W ≫ 1.

4. **Le couplage faible standard [D attendu]** : avec la coupure en ε (ω_c ≫ Δ_e), donner en forme fermée le noyau K(y) de la loi au couplage critique, en fonction de L = ln(2ω_c/Δ_e). En déduire la loi q(g_b) dans les trois régimes (y ≪ Δ_e, Δ_e ≪ y ≪ ω_c, y ~ ω_c) et dire si la loi de la GKR en sort.

5. **Ce que disent les données [N, C]** : avec la sélection SPARC de la v28 (Q ≤ 2, i ≥ 30°, e_V/V < 0,1 ; 0,5 et 0,7 pour disque et bulbe), résidus par intervalle de g_b (moyenne des moyennes par galaxie, erreur = dispersion entre galaxies/√N), comparer la famille W à la loi de la GKR (W = 1), avec un facteur d'échelle global des masses baryoniques libre. Donner la borne sur W (Δχ² = 4) et la traduire en fraction des états au-delà de Δ_e et en L équivalent.

## Critères

- Q1–Q4 : chaque forme fermée est contrôlée par quadrature à 10⁻⁸ relatif au moins, en trois points.
- Q3 : C(1) = 5/8 et a_sat/a_prof(1) = 1 à 10⁻¹⁰ ; sinon le protocole ou la v28 est en défaut, à signaler.
- Q5 : la borne est donnée à 10 % près ; dire si elle dépend du facteur d'échelle des masses.

## Livrables

E : E/ (dérivations, scripts, sorties). V : V/V_1278.md, scripts V/v1278_*.py, sorties. Statuts [D], [C], [Ca], [N], [P], [I], [O]. Ne rien forcer ; signaler toute erreur du protocole ou du contexte.
