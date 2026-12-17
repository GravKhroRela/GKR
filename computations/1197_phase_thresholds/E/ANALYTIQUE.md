# 1197 — E : les seuils de phase dans la nouvelle architecture (condition 3)

17 décembre 2026. Code : e1197.py, cellules du noyau (sorties ci-dessous). Unités a0.

## Q1 — La phase n'a d'effet que là où h < p [D]
- Phase fermée (λ = 0) : pas de réponse des rotors, ε = −½(b + h)², g_bar = g_mob = b + h.
- Phase ouverte, h ≥ p : X = max(h, p) = h, ε = −½(b + h)² + u₁(h) − u₁(h) = −½(b + h)² : mêmes accélérations. En formule : min(v′(h), b) = b car v′ croît et v′(p) = b, donc g_mob = h + b = g_bar.
- Donc, là où la charge dépasse la loi, ouvrir ou fermer ne change rien d'observable. **La phase n'a d'effet que là où h < p** : ouverte, la loi (b + p) ; fermée, Newton (b + h, sous la loi).
- **B11 (annexe I) est à corriger dans la réduction** : avec X = max(h, p), une région ouverte où p < h < 1 a g_mob/g_bar = 1, pas (h + v′(h))/(b + h). La formule de B11 correspondrait à une charge qui sentirait v′(h) sans le min, c'est-à-dire à une autre écriture (par exemple un soutien lu sur le champ de la charge, comme dans l'Étage II de l'article). **C3 : OUI.**

## Q2 — Ce que deviennent les seuils [Ca]
Halos M200 = 1e11–1e15 (charge NFW × 0,843, étoiles Moster, gaz chaud au-delà de M500 = 3e12) :

| M200 | M500 | h/p à 0,1 R500 / R500 / R200 | M_prédit/M_loi à R500 / R200 | région ouverte sous R500 |
|---|---|---|---|---|
| 1e11 | 8,0e10 | 1,47 / 1,17 / 0,99 | 1,17 / 1,00 | 41 % |
| 3,2e11 | 2,5e11 | 0,97 / 0,80 / 0,68 | 1,00 / 1,00 | 81 % |
| 1e12 | 7,8e11 | 1,05 / 0,93 / 0,80 | 1,00 / 1,00 | 69 % |
| 3,2e12 | 2,4e12 | 1,50 / 1,48 / 1,28 | 1,46 / 1,27 | 46 % |
| 1e13 | 7,6e12 | 2,08 / 1,02 / 0,74 | 1,02 / 1,00 | 0 % |
| 3,2e13 | 2,3e13 | 2,90 / 1,20 / 0,87 | 1,18 / 1,00 | 0 % |
| 1e14 | 7,3e13 | 3,77 / 1,39 / 1,00 | 1,34 / 1,00 | 0 % |
| 1e15 | 7,0e14 | 5,21 / 1,83 / 1,33 | 1,66 / 1,27 | 0 % |

- **σ* ne fixe plus la masse critique.** Le rayon où la densité de charge tombe au seuil de coexistence (ρ_c = 12,6 ρ̄_c) vaut 2,2 à 2,6 R200 pour toutes les masses : pour des halos auto-semblables, chaleur latente contre pénalité d'expansion ne dépend pas de la masse. Dans la v26, la dépendance en masse venait du coût de polarisation de la charge (R ≃ V_c²/2nσ*²) ; dans la nouvelle architecture, ce coût est remplacé par le gain d'ouverture G_ouv ≥ 0, nul dès que h ≥ p. **Les nombres 5e12, 1,2e13 et 2,5e13 de la v26 ne se transposent pas.**
- **Ce qui sépare les systèmes est h/p, c'est-à-dire l'inventaire de charge.** Au cœur (0,1 R500), h/p croît régulièrement avec la masse (1 → 5) : fermé au-delà de M200 ≈ 1,8e12. À R500, h/p reste entre 0,8 et 1,8 sur quatre décades : une charge de type ΛCDM est proche de la loi à R500, sans bascule nette. Les croisements h/p = 1 à R500 (M500 ≈ 10^11,1, 10^12,0, 10^12,6, 10^12,8) dépendent du modèle de gaz (marche artificielle à M500 = 3e12 ; avec gaz ×1,3, croisements jusqu'à 10^13,15 ; avec la charge NFW entière, aucun au-delà de 10^11,7). **C1 : NON** (pas de seuil net ; σ* n'intervient pas).

## Q3 — Confrontation [Ca]
- **Galaxies (≤ 1e12)** : à la loi à R500 et R200 (régions ouvertes) — conforme.
- **X-COP (M500 = 3–10e14)** : prédit 1,50–1,66 à R500 et 1,13–1,27 à R200 ; observé 1,52 ± 0,10 (h/p 1,69) et 1,25 ± 0,13 (Q4) — **conforme**.
- **Groupes (M500 = 1,3–4e13)** : prédit 1,10–1,26 à R500 ; au-dessus de la loi, comme observé (Q4 donne 1,2–2,7 aux rayons intérieurs r_D).
- **Elliptiques X de M500 = 2–5e12** : prédit 1,15–1,46 à R500 (charge au-dessus de la loi), **observé ≈ 1** (Lelli et al. 2017, jusqu'à ~15 R_e) : **échec**, le même que l'excès de SPARC (condition 2).
**C2 : PARTIEL** (amas et groupes conformes ; elliptiques non).

## Q4 — Avec la masse sombre observée comme charge [N]
- Groupes de Gastaldello à r_D (étoiles M/L_K = 0,8 [P]) : M_obs/M_loi = 0,82–2,70 ; h_obs/p > 1 pour 15 groupes sur 16 (RGH 80 : 0,79).
- X-COP : M_obs/M_loi = 1,52 ± 0,10 à R500 (h/p 1,53–1,98), 1,25 ± 0,13 à R200 (h/p 1,17–1,68) : tous > 1.
Partout où les observations dépassent la loi, la charge observée dépasse le supplément : ces régions sont newtoniennes quelle que soit la phase. **La cohérence est automatique** ; les groupes et amas ne contraignent pas la sélection de phase.

## Verdict E
- La phase ne compte que là où la charge est sous la loi [D] ; B11 est à corriger.
- Dans la nouvelle architecture, σ* ne crée plus de masse critique ; la séparation galaxies / groupes / amas est entièrement portée par h/p, donc par l'inventaire de charge.
- Avec une charge héritée de type ΛCDM, amas et groupes sont conformes ; les elliptiques de 2–5e12 et une partie de SPARC sont au-dessus de la loi : la condition 3 renvoie à la condition 2 (diluer la charge en excès dans les galaxies et les petits groupes).
- Rôle restant de σ* : fixer la taille des domaines (~2,2–2,6 R200), là où la charge est sous la loi.

## Ce que ce dossier ne doit pas affirmer
1. Que la masse critique de la v26 subsiste.
2. Qu'un seuil net existe à R500 (h/p ≈ 1 sur quatre décades, dépendant du gaz).
3. Que les elliptiques de 2–5e12 sont reproduites.
4. Que B11 est faux dans toute écriture (seulement dans la réduction avec X = max(h, p)).
5. Que le modèle de gaz est mesuré (posé, avec une marche artificielle à M500 = 3e12).
