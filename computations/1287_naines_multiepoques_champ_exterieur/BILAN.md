# 1287 — BILAN : naines à époques multiples et effet du champ extérieur

24 décembre 2026. Deux tests d'observation pour la V29. Les données ne sont pas dans le dépôt.

## (a) Naines : dispersions à époques multiples (Walker et al. 2023, ApJS 268, 19)

- Source : vitesses individuelles par époque (VizieR J/ApJS/268/19, tables m2fshi, m2fsmed, hectocat ; 49 367 spectres).
- Membres : écart à la vitesse systémique de la LVDB, mouvement propre à moins de 1 mas/an, rayon elliptique < 5 r_h, log g < 4, parallaxe non significative, puis écrêtage à 3σ.
- Binaires : étoile à plusieurs époques dont la vitesse varie avec p(χ²) < 0,01. Dispersion par maximum de vraisemblance.
- 18 naines de la liste des 85 sont couvertes. Boötes III est écartée (dispersion non résolue), Segue 1 et Pisces II aussi (moins de 5 membres après sélection). 17 sont gardées.
- Effet des binaires sur les dispersions : faible. Sculptor 10,58 → 10,44 km/s ; Sextans 8,29 → 8,22 ; Draco 8,61 → 8,64 ; Carina 6,67 → 6,69.
- Ajustement σ²_obs/σ²_loi = 1 + (V*/V_loi)^n, avec σ_loi = (4/81)^{1/4} V_loi :

| Échantillon | N | V* (km/s) | n | 2ΔlnL (n = 2) |
|---|---|---|---|---|
| 85 naines, littérature (reproduit l'article) | 85 | 9,9 | 1,59 | 4,05 |
| 85 naines, Walker 2023 substitué | 85 | 9,5 | 1,61 | 3,63 |
| 17 communes, littérature | 17 | 9,6 | 1,73 | 0,28 |
| 17 communes, Walker 2023 nettoyé | 17 | 8,5 | 1,75 | 0,22 |
| 17 communes, Walker 2023 une époque | 17 | 9,9 | 1,54 | 0,87 |

Conclusion : l'excès des naines faibles n'est pas un effet des binaires [N]. Réserve [O] : Reticulum II, Hydrus I, UMa I et UMa II n'ont qu'une époque par étoile dans ce catalogue.

## (b) Effet du champ extérieur : SPARC × Kourkchi & Tully 2017 (ApJ 843, 16)

- 97 galaxies SPARC sont appariées par nom. 87 sont gardées après Q ≤ 2 et i ≥ 30°.
- Champ newtonien des voisins : galaxies à moins de 5 Mpc, masse 0,8 L_K, somme vectorielle. Il est converti en champ de la loi par e = e_N/2 + √(e_N²/4 + e_N). Résultat : e = 0,0006 à 0,098, médiane 0,006.
- Modèle : formule algébrique de Chae et al. 2020 avec e → λe. Rapport masse–lumière libre par galaxie, a priori 0,1 dex autour de 0,5.
- Sans M/L libre (M/L fixé) : λ = 1,2, 2ΔlnL = 20. Mais la permutation des e entre galaxies donne p = 0,075, et e constant n'apporte rien.
- Avec M/L libre, 2ΔlnL contre λ = 0, pour λ = 0 ; 0,25 ; 0,5 ; 1 ; 1,5 ; 2 ; 3 :
  - toutes : 0 ; 19,0 ; 27,2 ; 19,7 ; −4,4 ; −39,9 ; −134,9
  - sans les trois plus exposées : 0 ; −5,5 ; −13,1 ; −33,9 ; −61,7 ; −95,8 ; −180,7
- IC 2574 porte à elle seule 38 (λ = 0,5) à 51 (λ = 1) de ce gain.
- Résidu externe moyen par galaxie (g_bar < 0,1 a0) contre e : Spearman ρ = −0,05, p = 0,70 (N = 59).

Conclusion : hors IC 2574 (mouvements non circulaires connus), aucun effet du champ extérieur à l'amplitude de MOND. C'est ce que prévoit la GKR par mode [N]. Limite [O] : l'estimateur du champ (lumière K seule, catalogue limité à 3 500 km/s, 78 galaxies SPARC non appariées) est grossier.

## Scripts

- `E/e1287_naines_walker.py DOSSIER_VIZIER selection.csv`
- `E/e1287_champ_exterieur.py SPARC_Lelli2016c.mrt Rotmod_LTG.zip J_ApJ_843_16_table3.tsv`
