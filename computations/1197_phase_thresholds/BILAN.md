# 1197 — BILAN : les seuils de phase dans la nouvelle architecture (condition 3)

17 décembre 2026. E : E/ANALYTIQUE.md, e1197.py, e1197_runs.py. V : V/V_1197.md (code indépendant, n'a pas lu E). Point de départ : la sélection v26 par la chaleur latente σ* = 248 km/s (masse critique ~1e13), à transposer quand la charge tombe librement et que les rotors portent la loi (réduction de l'annexe I).

## Résultats

| Critère | Retenu | Contenu |
|---|---|---|
| C3 (Q1) | **OUI [D]** | Là où h ≥ p, X = h dans la phase ouverte : mêmes énergie et accélérations dans les deux phases, gain d'ouverture nul (E = V ; règle a_i = −∂ε/∂(champ partiel), écart numérique ≤ 1,7e-6, V). **La phase n'a d'effet que là où h < p.** **B11 (annexe I) est à corriger** : ouvrir p < h < 1 ne change rien dans la réduction ; la formule de B11 ne vaut que sous une hypothèse hybride (baryons à b + max(h, p), charge à h + v′(h) sans le min) qu'aucune énergie unique ne donne (V). La rupture des chutes est là où h < p en phase ouverte : a_mob/a_bar = (h + v′(h))/(b + p), de 0,33 à 0,92 entre R500 et 3 R500 (V ; c'est la branche découplée de 1195). |
| C1 (Q2) | **PARTIEL, fragile** (E : NON ; V : OUI fragile) | **σ* ne joue plus aucun rôle dans R200** : ρ_coex = 3,3 ρ_crit, la densité de charge reste au-dessus jusqu'à 2,2–2,7 R200 à toutes les masses ; σ* de 0 à 496 km/s ne change rien (V). Les seuils v26 (1,9 R500, 0,24 R500, rien au-delà de 2,5e13) **ne se transposent pas** ; la région où la phase compte est au-delà du rayon où h = p, à toutes les masses (0,93 R500 à M500 = 5e12, 1,12 à 1,2e13, 2,28 à 1e15, V) — géométrie inverse de la v26. Le seul seuil restant est h = p : avec la charge héritée (NFW × 0,843), h/p = 1 à R500 pour M500 = 6,8e12, dans la bascule observée (V) ; mais non monotone (h > p aussi pour M500 = 9,7e11–3e12, marche du modèle de gaz à 3e12), 5,7e11 avec le NFW entier, 1,0e13 avec M* × 2 (V). E : h/p à R500 reste entre 0,8 et 1,8 sur quatre décades. |
| C2 (Q3) | **NON** | Groupes au-delà de 1,7e13 : 1,12–1,17 à R500, 1,15–2,20 à r_D groupe par groupe contre 0,82–2,70 observé : compatible. X-COP : 1,49–1,66 à R500, 1,13–1,27 à R200, observé 1,52 ± 0,10 et 1,25 ± 0,13 : compatible, **mais par construction** (halo hérité de type ΛCDM ; ne teste pas les rotors, V). **Elliptiques X de M500 = 2–5e12 : prédit 1,16–1,78 à 15 R_e (1,34–1,60 à R500 pour 2–3e12), observé ≈ 1 : échec** ; elles ne passent qu'avec M* = 2–3 fois Moster, au-delà de sa dispersion (V). |
| Q4 | **pas un test** | 15 groupes sur 16 ont h_obs/p > 1 (RGH 80 : 0,77–0,81, masse observée sous la loi) ; X-COP 12/12 à R500, A2319 à R200 tombe à 0,87–0,95 en masse hydrostatique (amas en fusion). **Correction (V) de E** : M/M_loi > 1 équivaut exactement à h > p ; la « cohérence automatique » est une identité comptable, pas une prédiction. |

## Verdict
- **La masse critique de la v26 ne survit pas** : dans la nouvelle architecture, σ* ne fixe que la taille des domaines (~2,2–2,7 R200).
- **La séparation galaxies / groupes / amas est portée par h/p, c'est-à-dire par l'inventaire de charge.** Avec une charge héritée de type ΛCDM, la bascule tombe au bon endroit dans le cas de référence, mais de façon fragile (gaz, masse stellaire, fraction de charge).
- **La condition 3 renvoie à la condition 2** : les elliptiques de 2–5e12 (et une partie de SPARC) sont au-dessus de la loi ; il faut diluer la charge en excès dans les galaxies et les petits groupes.

## Points pour l'article et le dépôt
- Corriger B11 de l'annexe I du brouillon v26.2.5.
- L'en-tête de data/web/gastaldello07_table4.csv dit « UNRELIABLE… to be checked » alors que SOURCES.md le déclare identique à l'article : à aligner (V).

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que la masse critique de la v26 subsiste, ou que σ* fixe la bascule.
2. Qu'un seuil net et robuste existe à R500 (fragile : gaz, M*, fraction de charge).
3. Que les elliptiques de 2–5e12 sont reproduites.
4. Que l'accord avec X-COP teste les rotors (halo hérité de type ΛCDM, par construction).
5. Que la cohérence des groupes et amas observés est une prédiction (identité h > p ⇔ M > M_loi).
6. Que B11 est faux dans toute écriture (seulement dans la réduction avec X = max(h, p)).
7. Que la phase ouverte où h < p respecte la chute libre (a_mob/a_bar = 0,33–0,92).
8. Que le modèle de gaz est mesuré (posé, avec une marche à M500 = 3e12).
