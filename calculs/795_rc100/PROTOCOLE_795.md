# Protocole 795 — Recalcul indépendant de RC100 (écrit avant tout calcul, 1er déc. 2026)

But : faire passer de Ca à C le résultat de l'article (§ Confrontations, « Galaxies à grand décalage ») :
fraction médiane de masse manquante au rayon effectif, 0,32 prédite par la loi en phase souple, 0,29 observée.

## Données (non fiables par principe)
`donnees/donnees_astro/contenu/09_rc100/rc100_table3_transcrit.csv`
Il s'agit de la table 3 de Nestor Shachar et al. 2023 (ApJ 944, 78), transcrite à la main.
Colonnes utilisées : Re (kpc), Vc (km/s), fDM, efDM.
Contrôle 0 : 100 lignes ; 0 < fDM < 1 ou fDM ≤ 0 signalé ; Re > 0 ; Vc > 0 ; efDM > 0. Toute anomalie est déclarée, et aucune ligne n'est retirée.

## Méthode (fixée)
- g_obs = Vc² / Re (géométrie sphérique). Unités SI : kpc = 3,0857×10¹⁹ m.
- Loi : g_N = 2B(y − D(y)), g = B(2y − D(y)), D(y) = y(√(1+9y²) − 3y), B = 6 a0, a0 = 1,132×10⁻¹⁰ m s⁻².
- Pour chaque galaxie, on résout g(y) = g_obs (g est croissante en y), puis g_N = g_N(y) et f_S = 1 − g_N/g_obs.
- Résidu normalisé : r = (fDM − f_S)/efDM.
- χ²_ν = Σ r² / 100.

## Grandeurs à produire
1. Médiane de f_S. 2. Médiane de fDM. 3. Médiane de r. 4. χ²_ν. 5. Nombres de galaxies avec r > 2 et r < −2.

## Critères (fixés avant calcul)
- **R1 (reproduction de l'article)** : médiane f_S = 0,32 ± 0,01 et médiane fDM = 0,29 ± 0,01.
- **R2 (reproduction du dossier 763)** : médiane r = −0,05 ± 0,03 ; χ²_ν = 2,37 ± 0,05 ; 13 au-dessus et 16 en dessous, à ±1 près.
- **R3 (accord E/V)** : écart E–V < 10⁻³ sur chaque grandeur 1 à 4, et égalité stricte sur la grandeur 5.

Si R1 et R3 sont satisfaits, l'article repasse en C. Si R1 échoue, le chiffre de l'article est corrigé d'après E = V.
Les écarts à R2 sont déclarés sans changer les critères. Toute analyse supplémentaire est déclarée « hors protocole ».
