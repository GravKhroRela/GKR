# 1197 — PROTOCOLE : les seuils de phase dans la nouvelle architecture (condition 3)

Écrit le 17 décembre 2026, avant tout calcul. Rappel de l'auteur : la v26 contient déjà la sélection de phase (chaleur latente σ* = 248 km/s, statut A, pénalité d'expansion) ; « dans un halo hérité, la phase polarisable est préférée jusqu'à 1,9 R500 pour M500 = 5e12, jusqu'à 0,24 R500 pour 1,2e13, et nulle part au-delà de ~2,5e13 M☉ ». Ces seuils ont été calculés quand la charge portait tout le supplément ; il faut les refaire quand la charge tombe librement et que les rotors portent la loi (réduction de l'annexe I du brouillon v26.2.5). Seul juge : les observations. Statuts : [D], [C], [Ca], [P], [I], [O].

## Cadre
Unités a0 ; b = g_b/a0, h = G M_c(<r)/(a0 r²), p = p⋆(b) avec v′(p) = b, v′(x) = 2x[(1 − x)^(−1/2) − 1]. Réduction (énergie en a0²/4πG) : ε = −½(b + X)² + u₁(X) − u₁(h), u₁ = v + x²/2, X = max(h, p) en phase ouverte (X = h en phase fermée). Accélérations en phase ouverte : g_bar = b + max(h, p), g_mob = h + min(v′(h), b) ; en phase fermée : b + h pour les deux. Gain d'ouverture G_ouv = b(p − h) − [v(p) − v(h)] pour h < p, 0 sinon ; h ≥ 1 : ouverture impossible.
Sélection v26 transposée : ouverture si G_ouv a0²/4πG + (ρ_c − ρ_coex) σ*² > 0, avec ρ_coex = 12,6 ρ̄_c (seuil de coexistence aujourd'hui, horloge relâchée ; naissance 25,1 ρ̄_c), ρ̄_c = 0,26 ρ_crit, ρ_crit = 136 M☉/kpc³.

## Données et modèles
Halos M200 = 1e11 à 1e15 M☉ : charge NFW (Dutton & Macciò 2014), masse stellaire Moster 2013 (Hernquist, a = 0,015 R200), gaz chaud pour M500 > 3e12 : f_gas,500 = 0,125 (M500/1e15)^0,135 (β = 2/3, r_c = 0,1 R500) [P] ; charge = NFW × (1 − f_b,cos) avec f_b,cos = 0,157 (variante : NFW entier). Observations du dépôt : X-COP (astro/content/07_clusters_groups_xcop/xcop_eckert19.csv), groupes X (web/gastaldello07_table4.csv). Repères de la v26 : elliptiques X isolées de M500 = 2–5e12 suivent la loi jusqu'à ~15 R_e (Lelli et al. 2017) ; groupes au-dessus de ~1,7e13 demandent de la masse en plus de la loi ; X-COP : M_dyn = 1,05 ± 0,14 M_HSE à R500 (contre 0,67 sous la loi), 1,2 ± 0,2 fois la loi à R200.

## Questions
- **Q1 (D)** : montrer que là où h ≥ p, les deux phases donnent les mêmes accélérations (baryons et charge), si bien que la phase n'a d'effet observable que là où h < p. Confronter à l'énoncé B11 de l'annexe I (« un gain indépendant de p − h ouvrirait les régions p < h < 1, où g_mob/g_bar = (h + v′(h))/(b + h) romprait l'égalité des chutes ») et dire lequel est juste dans la réduction.
- **Q2 (Ca)** : pour chaque masse de halo, les rayons où h < p, h/p à 0,1 R500, R500 et R200, et le rayon où ρ_c = ρ_coex ; avec la sélection transposée, l'étendue de la région ouverte et la masse de bascule (où la région ouverte avec h < p disparaît à R500).
- **Q3 (Ca)** : rapport M_prédit/M_loi à R500 et R200 (prédit : b + p là où ouvert et h < p, b + h ailleurs) ; confronter aux repères : elliptiques de 2–5e12 (≈ 1), groupes au-delà de 1,7e13 (> 1), X-COP (≈ 1,5 à R500, 1,2 ± 0,2 à R200).
- **Q4 (N)** : avec la masse sombre observée comme charge (groupes de Gastaldello à r_D, X-COP à R500 et R200), h_obs/p : tous > 1 (cohérence automatique : l'excès sur la loi impose h > p) ?

## Critères (fixés maintenant)
- **C1** : OUI si la masse où h/p franchit 1 à R500 (charge héritée) tombe dans la bascule observée (M500 = 5e12–1,2e13, ± 0,3 dex) ; dire si σ* intervient.
- **C2** : OUI si les prédictions de Q3 sont compatibles avec les repères (elliptiques à la loi à ±10 %, groupes et X-COP au-dessus de la loi) ; dire lesquels échouent.
- **C3** : OUI si Q1 est démontré ; dire si B11 est à corriger.

## V
Agent indépendant, code propre ; ne lit jamais E/.
